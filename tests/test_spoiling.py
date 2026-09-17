"""Checks that the sequence is RF-spoiled: every TR ends at the same gradient moment on
the readout axis, the phase- and partition-encode gradients are fully rewound, and the
RF phase follows the quadratic spoiling schedule that the ADC phase tracks.

The builder (`build_segments` in `sequence.py`) increases an increment by
`rf_spoiling_inc_deg` (117 degrees) after every TR and adds it to a running RF phase, so
TR n, counting from 0 across every file of a variant, gets RF phase
`117 * n * (n + 1) / 2` degrees, modulo 360. It sets the same phase on the excitation RF,
the readout ADC and the phase-correction ADC.

All four tests run on the `default`, `small` and `even_echoes` variants, through the
`acquisition` fixture, so they check the files the scanner actually loads, not the
sequence still in memory. `acquisition(variant)` is called in each test body, not from a
fixture, so a `pytest.mark.xfail(strict=True)` on a test is reported as xfailed rather
than as an error.

`test_readout_moment_same_every_tr` is marked `pytest.mark.xfail(strict=True)`. An
independent measurement of the read-back `default` sequence found the end moment on x
takes exactly two values, about 849.048 and 850.953 1/m, a difference of about 0.2%,
for every variant this module checks. `spoiler_events` in `sequence.py` sizes the two
readout spoilers (one for each readout polarity) as multiples of the readout gradient's
flat-top area, but the k-space position at the end of the echo train is half of the full
readout area including its ramps, so the spoiler that follows a positive-polarity
readout and the one that follows a negative-polarity readout do not land on the same
moment.
"""

import math

import pytest
from protocols import ProtocolRun

_VARIANTS = ["default", "small", "even_echoes"]
_MAX_REPORTED = 5

# Tolerance (1/m) for the end-of-TR gradient moment on each axis. An earlier measurement
# found that writing a sequence to a `.seq` file and reading it back (what `acquisition`
# does) changes a TR's end moment by up to 8.7e-4 1/m, because pypulseq writes trapezoid
# amplitudes with 6 significant digits (the same effect `test_kspace_encoding.py`
# describes for k-space position). This tolerance is more than 10 times that round-trip
# error. The known spoiler inconsistency below moves the readout-axis moment by about
# 1.9 1/m, over 100 times this tolerance, so it does not hide behind it.
_MOMENT_TOL = 1e-2

# Tolerance (rad) for an RF or ADC phase, compared modulo 2*pi. An earlier measurement
# found that the same `.seq` round trip changes a TR's RF phase by up to 4.9e-6 rad,
# because pypulseq also writes RF and ADC phase with 6 significant digits. This
# tolerance is about twice that round-trip error.
_PHASE_TOL = 1e-5


def _wrap_rad(angle: float) -> float:
    """Wrap an angle (rad) into (-pi, pi], so that angles equal modulo 2*pi compare
    equal within a small tolerance regardless of which side of the wraparound they
    fall on."""
    return (angle + math.pi) % (2 * math.pi) - math.pi


def _expected_rf_phase_rad(tr_index: int, inc_deg: float) -> float:
    """Return the RF phase (rad) that the quadratic spoiling schedule assigns to TR
    `tr_index` (0-based, global across files), from the same `inc_deg` the builder
    uses (`params.rf_spoiling_inc_deg`)."""
    degrees = inc_deg * tr_index * (tr_index + 1) / 2 % 360.0
    return math.radians(degrees)


@pytest.mark.parametrize("variant", _VARIANTS)
@pytest.mark.xfail(strict=True, reason="Phase 12: spoiler moment")
def test_readout_moment_same_every_tr(acquisition, variant: str) -> None:
    """Every TR of the variant ends at the same gradient moment on the readout (x)
    axis, within `_MOMENT_TOL`.

    Compares every TR's `end_moment[0]` to the first TR's, and fails with the number
    of TRs that disagree, out of the total, and the range of values found, if any
    exceed the tolerance.

    Known to fail: the two readout spoilers (one per readout polarity) are sized as
    multiples of the readout gradient's flat-top area, but the k-space position at the
    end of the echo train includes the ramps, so the moments after the two spoilers
    differ by about 0.2% (about 849.05 and 850.95 1/m for `default`).
    """
    run = acquisition(variant)
    trs = run.analysis.trs
    reference = trs[0].end_moment[0]

    bad = [tr for tr in trs if abs(tr.end_moment[0] - reference) > _MOMENT_TOL]
    if not bad:
        return

    values = [tr.end_moment[0] for tr in trs]
    lo, hi = min(values), max(values)
    pytest.fail(
        f"{len(bad)} of {len(trs)} TRs have a different readout end moment: "
        f"range {lo:.6f} .. {hi:.6f} 1/m (tolerance {_MOMENT_TOL} 1/m)"
    )


def _check_rewound(run: ProtocolRun, axis: int, axis_name: str) -> None:
    """Fail with a TR-count summary if any TR's `end_moment[axis]` is not 0, within
    `_MOMENT_TOL`."""
    bad = []
    for tr in run.analysis.trs:
        value = tr.end_moment[axis]
        if abs(value) > _MOMENT_TOL:
            bad.append((tr.tr_index, tr.file_index, value))

    if not bad:
        return

    total = len(run.analysis.trs)
    lines = [f"{len(bad)} of {total} TRs have a non-zero {axis_name} end moment:"]
    for tr_index, file_index, value in bad[:_MAX_REPORTED]:
        lines.append(f"  TR {tr_index} (file {file_index}): {value:.6f} 1/m")
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_phase_and_partition_rewound(acquisition, variant: str) -> None:
    """Every TR's phase-encode (y) and partition-encode (z) gradient moment is 0 at
    the end of the TR, within `_MOMENT_TOL`, for every TR of the variant.

    Checks `end_moment[1]` and `end_moment[2]` of every TR against 0, and fails with
    the number of TRs that disagree, out of the total, and the first few, if any
    exceed the tolerance.
    """
    run = acquisition(variant)
    _check_rewound(run, axis=1, axis_name="phase-encode (y)")
    _check_rewound(run, axis=2, axis_name="partition-encode (z)")


@pytest.mark.parametrize("variant", _VARIANTS)
def test_rf_phase_quadratic(acquisition, variant: str) -> None:
    """Every TR's `rf_phase_rad` equals the quadratic spoiling schedule
    `117 * n * (n + 1) / 2` degrees (mod 360), where n is the TR's `tr_index`, within
    `_PHASE_TOL` rad, compared modulo 2*pi.

    Takes 117 degrees from `run.params.rf_spoiling_inc_deg`, not as a literal, and
    fails with the number of TRs that disagree, out of the total, and the first few,
    if any exceed the tolerance.
    """
    run = acquisition(variant)
    inc_deg = run.params.rf_spoiling_inc_deg

    bad = []
    for tr in run.analysis.trs:
        expected = _expected_rf_phase_rad(tr.tr_index, inc_deg)
        diff = _wrap_rad(tr.rf_phase_rad - expected)
        if abs(diff) > _PHASE_TOL:
            bad.append((tr.tr_index, expected, tr.rf_phase_rad, diff))

    if not bad:
        return

    total = len(run.analysis.trs)
    lines = [f"{len(bad)} of {total} TRs have the wrong RF phase:"]
    for tr_index, expected, actual, diff in bad[:_MAX_REPORTED]:
        lines.append(
            f"  TR {tr_index}: expected={expected:.6f} actual={actual:.6f} diff={diff:.2e}"
        )
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_adc_phase_follows_rf(acquisition, variant: str) -> None:
    """Every readout's `adc_phase_rad` equals its own TR's `rf_phase_rad`, within
    `_PHASE_TOL` rad, compared modulo 2*pi.

    Fails with the number of readouts that disagree, out of the total, and the first
    few, if any exceed the tolerance.
    """
    run = acquisition(variant)
    trs_by_index = {tr.tr_index: tr for tr in run.analysis.trs}

    bad = []
    for readout in run.analysis.readouts:
        tr_phase = trs_by_index[readout.tr_index].rf_phase_rad
        diff = _wrap_rad(readout.adc_phase_rad - tr_phase)
        if abs(diff) > _PHASE_TOL:
            bad.append((readout.tr_index, readout.block_index, tr_phase, readout.adc_phase_rad))

    if not bad:
        return

    total = len(run.analysis.readouts)
    lines = [f"{len(bad)} of {total} readouts have an ADC phase that disagrees with their TR:"]
    for tr_index, block_index, tr_phase, adc_phase in bad[:_MAX_REPORTED]:
        lines.append(
            f"  TR {tr_index} (block {block_index}): rf={tr_phase:.6f} adc={adc_phase:.6f}"
        )
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))
