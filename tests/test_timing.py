"""Checks the timing of the sequence: that pypulseq's own `check_timing` passes, that every
block duration is a whole number of block raster steps, that every TR lasts exactly the
requested TR, that a TR too short for the echo train fails with a message that names TR, and
that `write_segments` refuses a sequence with a timing error before any file lands on disk.

`test_timing_check_passes` and `test_block_durations_on_raster` call `built(variant)`, so
they check the sequence still in memory, before it is written to a `.seq` file.
`test_tr_duration` calls `acquisition(variant)`, so it checks the TR durations of the written
and read-back files. All three run on the `default`, `small`, `even_echoes`, `matrix8` and
`bw70` variants. Each fixture function is called inside the test body, not from a fixture
used only for setup, so a strict xfail mark would apply even when the fixture itself raises.

The `matrix8` case of all three passed for the first time when `tr_timing` in `sequence.py`
began to round the TE shift delay to the block raster. Its readout gradient lasts 12530 us,
and half of that, 6265 us, is not a whole number of the 10 us block raster, so the delay
block was off the raster and pypulseq's `Sequence.write` refused the file.

`test_short_tr_raises` and `test_write_refuses_timing_errors` passed for the first time when
`tr_timing` began to check TR itself and `write_segments` began to run the timing check
before it writes.
"""

import collections

import pypulseq as pp
import pytest

from ex_vivo_gre_pulseq.sequence import GreParams, build_segments, write_segments

_TIMING_VARIANTS = [
    "default",
    "small",
    "even_echoes",
    "matrix8",
    "bw70",
]

_MAX_REPORTED = 5


@pytest.mark.parametrize("variant", _TIMING_VARIANTS)
def test_timing_check_passes(built, variant: str) -> None:
    """pypulseq's own `check_timing` reports no error for every in-memory sequence that
    `built(variant)` returns.

    On failure, reports the number of files with an error, the number of errors in each,
    and a count of those errors by `error_type`, instead of the full error listing, which
    can run to thousands of lines.
    """
    sequences = built(variant)

    bad_files = []
    for file_index, seq in enumerate(sequences):
        ok, error_report = seq.check_timing()
        if not ok:
            counts = collections.Counter(e.error_type for e in error_report)
            bad_files.append((file_index, len(error_report), dict(counts)))

    if bad_files:
        lines = [f"{len(bad_files)} of {len(sequences)} files have timing errors:"]
        for file_index, num_errors, counts in bad_files:
            lines.append(f"  file {file_index}: {num_errors} errors, by type: {counts}")
        pytest.fail("\n".join(lines))


# Tolerance, in raster steps, for a block duration to count as a whole number of them.
# Matches the tolerance pypulseq's own `check_timing` uses for the same comparison
# (`div_check` in `pypulseq/check_timing.py` treats `abs(steps - round(steps)) < 1e-6` as
# on-raster), so this test finds exactly the blocks that pypulseq's own check would flag.
_RASTER_STEP_TOLERANCE = 1e-6


@pytest.mark.parametrize("variant", _TIMING_VARIANTS)
def test_block_durations_on_raster(built, variant: str) -> None:
    """Every block duration of every in-memory sequence from `built(variant)` is a whole
    number of `seq.system.block_duration_raster` (10 us) steps, within
    `_RASTER_STEP_TOLERANCE` of a step.

    On failure, reports how many blocks are off the raster, out of the total, and up to
    `_MAX_REPORTED` examples with their duration in us.
    """
    sequences = built(variant)

    bad = []
    total = 0
    raster = sequences[0].system.block_duration_raster
    for file_index, seq in enumerate(sequences):
        for block_index, duration in seq.block_durations.items():
            total += 1
            steps = duration / raster
            if abs(steps - round(steps)) > _RASTER_STEP_TOLERANCE:
                bad.append((file_index, block_index, duration))

    if bad:
        lines = [f"{len(bad)} of {total} blocks are off the {raster * 1e6:.0f} us raster:"]
        for file_index, block_index, duration in bad[:_MAX_REPORTED]:
            lines.append(f"  file {file_index}, block {block_index}: {duration * 1e6:.3f} us")
        if len(bad) > _MAX_REPORTED:
            lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
        pytest.fail("\n".join(lines))


# Absolute tolerance (s) for a TR's duration to match params.tr_s. build_segments computes
# the TR delay so that the block durations of one TR add up to tr_s, and write_segments
# stores every block duration as a whole number of the 10 us block raster (see
# test_block_durations_on_raster above), so a correctly built TR matches tr_s to within a
# fraction of that 10 us step, far better than this tolerance.
_TR_TOLERANCE_S = 1e-7


@pytest.mark.parametrize("variant", _TIMING_VARIANTS)
def test_tr_duration(acquisition, variant: str) -> None:
    """Every TR in `acquisition(variant).analysis.trs` lasts `params.tr_s`, within
    `_TR_TOLERANCE_S`.

    On failure, reports how many TRs disagree, out of the total, and the worst absolute
    error found, in us.
    """
    run = acquisition(variant)
    expected_s = run.params.tr_s

    bad = 0
    worst_error_s = 0.0
    for tr in run.analysis.trs:
        error_s = abs(tr.duration_s - expected_s)
        worst_error_s = max(worst_error_s, error_s)
        if error_s > _TR_TOLERANCE_S:
            bad += 1

    if bad:
        total = len(run.analysis.trs)
        pytest.fail(
            f"{bad} of {total} TRs do not last {expected_s * 1e3:.3f} ms: worst error "
            f"{worst_error_s * 1e6:.3f} us (tolerance {_TR_TOLERANCE_S * 1e6:.3f} us)"
        )


def test_short_tr_raises() -> None:
    """`build_segments(GreParams(tr_s=0.02))` raises `ValueError`, with a message that
    contains "TR", so that a user who hits this can tell that TR is the problem.

    A TR of 20 ms is too short for the default echo train: the blocks before the TR delay
    already take longer than that. Before `tr_timing` checked TR itself, the negative delay
    reached `pypulseq.make_delay`, which raised `ValueError("Delay -22.64 ms is invalid")`,
    a message that does not mention TR.
    """
    with pytest.raises(ValueError) as exc_info:
        build_segments(GreParams(tr_s=0.02))
    assert "TR" in str(exc_info.value)


def test_write_refuses_timing_errors(tmp_path) -> None:
    """`write_segments` raises `ValueError`, and writes no `.seq` file, for a sequence that
    pypulseq's own `check_timing` reports an error for, even when every block duration is
    already a whole number of the block raster, so pypulseq's own `Sequence.write` does not
    refuse the file on its own.

    Builds a single block with an ADC event whose `delay` is set to 0.0, below the system's
    10 us ADC dead time, before the block is added. pypulseq's block library always stores
    an ADC delay of at least the dead time (`register_adc_event` in
    `pypulseq/Sequence/block.py` stores `max(delay, dead_time)`), so the delay used to size
    the block when it was added (0.0, before the clamp) and the delay `check_timing` reads
    back from the library afterwards (10 us, the clamped value) disagree. `check_timing`
    reports this as a BLOCK_DURATION_MISMATCH error and a POST_ADC_DEAD_TIME error, not the
    ADC_DEAD_TIME error the too-short delay might suggest, but it is still a real timing
    error, and the block's own stored duration is still exactly 2 block raster steps (10 us
    of ADC data plus 10 us of dead time), so plain `seq.write` accepts the file, with only a
    warning printed.

    Confirms first that `check_timing` reports an error for this sequence, that the block's
    stored duration is on the raster, and that plain `seq.write` accepts the file without
    raising. Then checks that `write_segments` raises `ValueError`, and that no `.seq` file
    exists in `tmp_path` afterwards. Before `write_segments` ran the timing check itself, it
    accepted the file too.
    """
    system = pp.Opts(adc_dead_time=10e-6)
    adc = pp.make_adc(
        num_samples=100, dwell=system.adc_raster_time, delay=system.adc_dead_time, system=system
    )
    adc.delay = 0.0  # below adc_dead_time, set before the block is added

    seq = pp.Sequence(system=system)
    seq.add_block(adc)

    ok, _error_report = seq.check_timing()
    assert not ok, "expected check_timing to report an error for this hand-made sequence"

    raster = system.block_duration_raster
    duration = seq.block_durations[1]
    steps = duration / raster
    assert abs(steps - round(steps)) < _RASTER_STEP_TOLERANCE, (
        "expected the block's stored duration to be on the raster"
    )

    plain_path = tmp_path / "plain.seq"
    seq.write(str(plain_path))
    assert plain_path.exists(), "expected pypulseq's own write to accept this file"

    out_dir = tmp_path / "out"
    with pytest.raises(ValueError):
        write_segments([seq], out_dir)

    assert not list(out_dir.glob("*.seq"))
