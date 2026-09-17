"""Checks that every readout is encoded at the k-space position its LIN and PAR labels
claim.

For a GRE readout, the label LIN (phase-encode line index) and PAR (partition-encode
index) determine the intended ky and kz at the ADC, from the same formula the sequence
builder uses for its phase- and partition-encode gradient areas (`encoding` in
`sequence.py`): index i maps to (i - N / 2) / fov_m, where N is
2 * ceil(fov_m / min_resolution_m / 2). This module checks that `k_first` and `k_last`
of every readout equal that value, on ky for LIN and on kz for PAR.

The tolerance on each axis is one thousandth of that axis's k-space step (the spacing
between neighbouring phase- or partition-encode lines, `1 / fov_m`): `1e-3 / phase_fov_m`
for ky, `1e-3 / partition_fov_m` for kz. `acquisition()` writes the sequence to a `.seq`
file and reads it back, and pypulseq writes trapezoid amplitudes with 6 significant
digits, which shifts a round-tripped k value by up to about 3.3e-4 1/m at the edge of
k-space. One thousandth of a k-space step is more than 10 times that round-trip error on
a correctly encoded line, and far below the smallest error the known sign bug below
produces (a flipped line differs from the correct one by at least two k-space steps), so
the tolerance tells the two apart.

The sequence has a known sign bug: for a LIN or PAR index above the middle of its
axis, most of that index's readouts get the negative of the intended ky or kz instead
of the correct value. Both checks below are `pytest.mark.xfail(strict=True)` for the
`default`, `small` and `even_echoes` variants until that bug is fixed.
"""

import math

import pytest
from protocols import ProtocolRun

_MAX_REPORTED = 5

_XFAIL_SIGN_BUG = pytest.mark.xfail(strict=True, reason="Phase 4: phase and partition sign error")

_VARIANTS = [
    pytest.param("default", marks=_XFAIL_SIGN_BUG),
    pytest.param("small", marks=_XFAIL_SIGN_BUG),
    pytest.param("even_echoes", marks=_XFAIL_SIGN_BUG),
]


def _num_voxels(fov_m: float, min_resolution_m: float) -> float:
    """Return N = 2 * ceil(fov_m / min_resolution_m / 2), as `encoding` computes it."""
    return 2 * math.ceil(fov_m / min_resolution_m / 2)


def _check_axis(run: ProtocolRun, label_name: str, fov_m: float, axis: int) -> None:
    """Fail with a readout-count summary if any readout's k_first or k_last on `axis`
    (1 for ky, 2 for kz) does not match the position that its `label_name` label claims,
    within one thousandth of a k-space step (1 / fov_m) on that axis."""
    num_voxels = _num_voxels(fov_m, run.params.min_resolution_m)
    tolerance = 1e-3 / fov_m
    bad = []
    for index, readout in enumerate(run.analysis.readouts):
        label_value = readout.labels[label_name]
        expected = (label_value - num_voxels / 2) / fov_m
        k_first = readout.k_first[axis]
        k_last = readout.k_last[axis]
        if abs(k_first - expected) > tolerance or abs(k_last - expected) > tolerance:
            bad.append((index, label_value, readout.labels["ECO"], expected, k_first, k_last))

    if not bad:
        return

    total = len(run.analysis.readouts)
    lines = [f"{len(bad)} of {total} readouts have the wrong k at their {label_name} label:"]
    for index, label_value, eco, expected, k_first, k_last in bad[:_MAX_REPORTED]:
        lines.append(
            f"  readout {index}: {label_name}={label_value} ECO={eco} "
            f"expected={expected:.6f} k_first={k_first:.6f} k_last={k_last:.6f}"
        )
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_ky_matches_lin(acquisition, variant: str) -> None:
    run = acquisition(variant)
    _check_axis(run, "LIN", run.params.phase_fov_m, axis=1)


@pytest.mark.parametrize("variant", _VARIANTS)
def test_kz_matches_par(acquisition, variant: str) -> None:
    run = acquisition(variant)
    _check_axis(run, "PAR", run.params.partition_fov_m, axis=2)
