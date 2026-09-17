"""Checks the geometry of the readout gradient and its ADC: that the ADC samples only the
flat top of the readout gradient, that the k-space step between neighbouring ADC samples
gives the intended field of view, and that a negative readout's samples land at the mirror
image of a positive readout's.

These checks run on the `default`, `small` and `matrix8` variants, through the
`acquisition` fixture, so they check the files the scanner actually loads, not the
sequence still in memory.

Several cases are known to fail. The dwell time that the ADC actually uses is rounded up
to the ADC raster time, but the readout gradient's flat top is sized from the unrounded
dwell time on the coarser gradient raster, so the two roundings disagree: the ADC ends up
about 12 us longer than the flat top, and starts about 6 us before it. The same unrounded
bandwidth, rather than the real (rounded) dwell time, sets the readout gradient's
amplitude, which makes the field of view about 0.1% off. Both problems affect `default`
and `small`. For `matrix8`, the readout is short enough that the ADC plus its dead time no
longer fits in its block at all, and `write_segments` raises inside pypulseq's
`Sequence.write` before there is a sequence to check, so every test in this file fails for
that variant. `pytest.mark.xfail(strict=True)` marks each of these cases; the pull request
that corrects the sizing removes the marks.
"""

import pytest
from protocols import ProtocolRun

_VARIANTS = ["default", "small", "matrix8"]

_XFAIL_REASON = "Phase 10: readout sizing"

# Variants expected to fail because the ADC overruns the flat top of the readout gradient,
# or (matrix8) because the sequence does not build at all.
_ADC_OVERRUN_XFAIL = {"default", "small", "matrix8"}

# Variants expected to fail because the gradient amplitude comes from the nominal
# bandwidth rather than the real dwell time, so the k-space step is off from the field of
# view by more than the tolerance, or (matrix8) because the sequence does not build at all.
_K_STEP_XFAIL = {"default", "small", "matrix8"}

# Variants expected to fail only because the sequence does not build at all (matrix8);
# default and small are symmetric already.
_SYMMETRY_XFAIL = {"matrix8"}


def _variant_params(xfail_variants: set[str]) -> list:
    """Return `_VARIANTS` as `pytest.param`s, with a strict xfail mark on each variant in
    `xfail_variants`."""
    return [
        pytest.param(variant, marks=pytest.mark.xfail(strict=True, reason=_XFAIL_REASON))
        if variant in xfail_variants
        else variant
        for variant in _VARIANTS
    ]


# Absolute tolerance (s) for the ADC to be inside the readout gradient's flat top.
# `acquisition()` writes the sequence to a `.seq` file and reads it back, and pypulseq
# stores block times as whole microseconds, so a correctly sized ADC lines up with the
# flat top to within a fraction of a microsecond. 1 ns is far below that and far below the
# ~12 us / ~6 us overruns that the known sizing bug produces.
_FLAT_TOP_TOLERANCE_S = 1e-9


@pytest.mark.parametrize("variant", _variant_params(_ADC_OVERRUN_XFAIL))
def test_adc_inside_flat_top(acquisition, variant: str) -> None:
    """Checks that every readout's ADC samples only the flat top of its readout gradient:
    `adc_start_s >= gx_flat_start_s` and `adc_end_s <= gx_flat_end_s`, for every readout,
    within `_FLAT_TOP_TOLERANCE_S`.

    On failure, reports how many readouts overrun the flat top, and by how much the worst
    readout overruns each end.
    """
    run: ProtocolRun = acquisition(variant)

    worst_start_overrun_s = 0.0  # largest amount any ADC starts before the flat top
    worst_end_overrun_s = 0.0  # largest amount any ADC ends after the flat top
    num_bad = 0
    for readout in run.analysis.readouts:
        start_overrun_s = readout.gx_flat_start_s - readout.adc_start_s
        end_overrun_s = readout.adc_end_s - readout.gx_flat_end_s
        if start_overrun_s > _FLAT_TOP_TOLERANCE_S or end_overrun_s > _FLAT_TOP_TOLERANCE_S:
            num_bad += 1
        worst_start_overrun_s = max(worst_start_overrun_s, start_overrun_s)
        worst_end_overrun_s = max(worst_end_overrun_s, end_overrun_s)

    if num_bad:
        total = len(run.analysis.readouts)
        pytest.fail(
            f"{num_bad} of {total} readouts sample outside the readout gradient's flat "
            f"top: worst start overrun {worst_start_overrun_s * 1e6:.3f} us, worst end "
            f"overrun {worst_end_overrun_s * 1e6:.3f} us"
        )


# Relative tolerance for the k-space step per sample against the field of view. pypulseq
# writes trapezoid amplitudes with 6 significant digits, which limits a correctly sized
# amplitude's round-trip precision to a relative error of at most about 5e-7. 1e-5 is about
# 20 times that, so it comfortably passes a correctly sized readout while still catching
# the ~0.1% (1e-3) field-of-view error that the known amplitude bug produces.
_K_STEP_RELATIVE_TOLERANCE = 1e-5


@pytest.mark.parametrize("variant", _variant_params(_K_STEP_XFAIL))
def test_k_step_matches_fov(acquisition, variant: str) -> None:
    """Checks that every readout's k-space step per sample, `(k_last[0] - k_first[0]) /
    (num_samples - 1)`, has magnitude `1 / (2 * readout_fov_m)`, the step that gives the
    intended field of view, within `_K_STEP_RELATIVE_TOLERANCE`.

    On failure, reports how many readouts disagree, out of the total, and the worst
    relative error found.
    """
    run: ProtocolRun = acquisition(variant)
    expected_step = 1.0 / (2.0 * run.params.readout_fov_m)

    worst_relative_error = 0.0
    num_bad = 0
    for readout in run.analysis.readouts:
        step = (readout.k_last[0] - readout.k_first[0]) / (readout.num_samples - 1)
        relative_error = abs(abs(step) - expected_step) / expected_step
        worst_relative_error = max(worst_relative_error, relative_error)
        if relative_error > _K_STEP_RELATIVE_TOLERANCE:
            num_bad += 1

    if num_bad:
        total = len(run.analysis.readouts)
        pytest.fail(
            f"{num_bad} of {total} readouts have a k-space step that does not match the "
            f"intended field of view (expected magnitude {expected_step:.6f} 1/m): worst "
            f"relative error {worst_relative_error:.2e}"
        )


# Tolerance, in samples, for the fractional sample index where kx = 0 to line up between a
# positive readout and a mirrored negative readout. An earlier measurement found that
# writing a sequence to a `.seq` file and reading it back moves `kx_zero_sample` by at most
# about 1.3e-4 of a sample, so 1e-3 is about 8 times that round-trip error.
_SYMMETRY_TOLERANCE_SAMPLES = 1e-3


@pytest.mark.parametrize("variant", _variant_params(_SYMMETRY_XFAIL))
def test_kx_zero_sample_symmetric(acquisition, variant: str) -> None:
    """Checks that positive and negative readouts are symmetric about k = 0: for every
    readout with a `kx_zero_sample` (the fractional sample index where kx crosses zero),
    `kx_zero_sample` on a positive readout and `num_samples - 1 - kx_zero_sample` on a
    negative readout must all be equal, within `_SYMMETRY_TOLERANCE_SAMPLES`.

    On failure, reports the common value taken from the first readout, how many readouts
    were compared, and the worst deviation from that value.
    """
    run: ProtocolRun = acquisition(variant)

    values = []
    for readout in run.analysis.readouts:
        if readout.kx_zero_sample is None:
            continue
        if readout.gx_amplitude > 0:
            values.append(readout.kx_zero_sample)
        else:
            values.append(readout.num_samples - 1 - readout.kx_zero_sample)

    assert values, "no readout in this variant has a kx_zero_sample to compare"

    reference = values[0]
    worst_deviation = max(abs(value - reference) for value in values)
    if worst_deviation > _SYMMETRY_TOLERANCE_SAMPLES:
        pytest.fail(
            f"kx_zero_sample is not symmetric about k = 0: common value {reference:.6f} "
            f"samples from the first of {len(values)} readouts compared, worst deviation "
            f"{worst_deviation:.6f} samples"
        )
