"""Checks that the segment files of an acquisition together cover k-space exactly once, and
that every readout's labels stay within the expected range.

A full acquisition's grid is LIN 0..Ny-1, PAR 0..Nz-1, ECO 0..2*echoes_per_tr-1, and REV in
{0, 1}, where Ny and Nz are the phase and partition matrix sizes that `encoding` in
`sequence.py` computes: `2 * ceil(fov_m / min_resolution_m / 2)`. These tests check, from the
labels of the readouts in the written and read-back files (`acquisition()` in `conftest.py`),
that every grid point is covered by exactly one readout, that each file's phase-encode lines
(LIN) form one contiguous block of the full range with no gap or overlap between files, and
that no readout's labels fall outside the expected range.

The tests run on `default`, `small` and `even_echoes`, which pass, and on `segments6`, which
is expected to fail: `build_segments` raises `IndexError` for that variant, because the
segment split (`segment_line_ranges` in `sequence.py`) computes a per-segment line count with
`ceil`, which makes a middle segment's line range run past the end of the phase line list. The
`segments6` cases are marked `pytest.mark.xfail(strict=True)` until a later pull request fixes
the split.

Labels are integers and round-trip through a `.seq` file exactly, so these tests need no
tolerance.
"""

import math
from itertools import pairwise

import pytest
from protocols import ProtocolRun

_MAX_REPORTED = 5

_VARIANTS = [
    "default",
    "small",
    "even_echoes",
    pytest.param(
        "segments6",
        marks=pytest.mark.xfail(strict=True, reason="Phase 6: segment split"),
    ),
]


def _num_voxels(fov_m: float, min_resolution_m: float) -> int:
    """Return N = 2 * ceil(fov_m / min_resolution_m / 2), as `encoding` computes it."""
    return 2 * math.ceil(fov_m / min_resolution_m / 2)


def _matrix_sizes(run: ProtocolRun) -> tuple[int, int, int]:
    """Return (Ny, Nz, num_eco) for `run`: the phase and partition matrix sizes, and the
    number of ECO values (2 * echoes_per_tr)."""
    ny = _num_voxels(run.params.phase_fov_m, run.params.min_resolution_m)
    nz = _num_voxels(run.params.partition_fov_m, run.params.min_resolution_m)
    num_eco = 2 * run.params.echoes_per_tr
    return ny, nz, num_eco


@pytest.mark.parametrize("variant", _VARIANTS)
def test_each_readout_key_once(acquisition, variant: str) -> None:
    run = acquisition(variant)
    ny, nz, num_eco = _matrix_sizes(run)
    expected_keys = {
        (lin, par, eco, rev)
        for lin in range(ny)
        for par in range(nz)
        for eco in range(num_eco)
        for rev in range(2)
    }

    counts: dict[tuple[int, int, int, int], int] = {}
    for readout in run.analysis.readouts:
        labels = readout.labels
        key = (labels["LIN"], labels["PAR"], labels["ECO"], labels["REV"])
        counts[key] = counts.get(key, 0) + 1

    duplicates = sorted(key for key, count in counts.items() if count > 1)
    missing = sorted(expected_keys - counts.keys())
    extra = sorted(counts.keys() - expected_keys)

    if not duplicates and not missing and not extra:
        return

    lines = [
        (
            f"{len(duplicates)} duplicate keys, {len(missing)} missing, {len(extra)} extra, "
            f"of {len(expected_keys)} expected (LIN, PAR, ECO, REV) keys:"
        )
    ]
    for key in duplicates[:_MAX_REPORTED]:
        lines.append(f"  duplicate {key}: seen {counts[key]} times")
    for key in missing[:_MAX_REPORTED]:
        lines.append(f"  missing {key}")
    for key in extra[:_MAX_REPORTED]:
        lines.append(f"  extra {key}: seen {counts[key]} times")
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_files_hold_contiguous_lines(acquisition, variant: str) -> None:
    run = acquisition(variant)
    ny, _nz, _num_eco = _matrix_sizes(run)
    num_files = len(run.paths)

    lines_by_file: dict[int, set[int]] = {i: set() for i in range(num_files)}
    files_by_lin: dict[int, set[int]] = {}
    for readout in run.analysis.readouts:
        file_index = readout.file_index
        lin = readout.labels["LIN"]
        lines_by_file[file_index].add(lin)
        files_by_lin.setdefault(lin, set()).add(file_index)

    problems = []

    for lin, files in sorted(files_by_lin.items()):
        if len(files) > 1:
            problems.append(f"LIN={lin} appears in files {sorted(files)}")

    ranges = []
    for file_index in range(num_files):
        lines = lines_by_file[file_index]
        if not lines:
            problems.append(f"file {file_index} has no LIN values")
            continue
        lo, hi = min(lines), max(lines)
        if len(lines) != hi - lo + 1:
            problems.append(
                f"file {file_index}: {len(lines)} LIN values span {lo}..{hi}, not contiguous"
            )
        ranges.append((file_index, lo, hi))

    for (file_index, _lo, hi), (next_index, next_lo, _next_hi) in pairwise(ranges):
        if next_lo != hi + 1:
            problems.append(
                f"file {file_index} ends at LIN={hi}, file {next_index} starts at LIN={next_lo}"
            )

    if ranges and (ranges[0][1] != 0 or ranges[-1][2] != ny - 1):
        problems.append(f"files cover LIN {ranges[0][1]}..{ranges[-1][2]}, expected 0..{ny - 1}")

    if not problems:
        return

    lines_out = [f"{len(problems)} problems with LIN coverage across {num_files} files:"]
    lines_out += [f"  {p}" for p in problems[:_MAX_REPORTED]]
    if len(problems) > _MAX_REPORTED:
        lines_out.append(f"  ... and {len(problems) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines_out))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_label_ranges(acquisition, variant: str) -> None:
    run = acquisition(variant)
    ny, nz, num_eco = _matrix_sizes(run)

    bad = []
    for index, readout in enumerate(run.analysis.readouts):
        labels = readout.labels
        lin, par, eco = labels["LIN"], labels["PAR"], labels["ECO"]
        rev, nav = labels["REV"], labels["NAV"]
        in_range = 0 <= lin < ny and 0 <= par < nz and 0 <= eco < num_eco
        in_range = in_range and rev in (0, 1) and nav == 0
        if not in_range:
            bad.append((index, lin, par, eco, rev, nav))

    if not bad:
        return

    total = len(run.analysis.readouts)
    lines = [f"{len(bad)} of {total} readouts have a label out of range:"]
    for index, lin, par, eco, rev, nav in bad[:_MAX_REPORTED]:
        lines.append(f"  readout {index}: LIN={lin} PAR={par} ECO={eco} REV={rev} NAV={nav}")
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))
