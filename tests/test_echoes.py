"""Checks that echo times and readout polarity/set labels are correct and consistent,
for the sequence written to `.seq` files and read back (the files the scanner loads),
through the `acquisition` fixture.

Background: each TR acquires `echoes_per_tr` readouts with alternating gradient
polarity, starting from the TR's own starting polarity. Each (phase, partition) line
is acquired in four TRs: two TE shifts (`alt_te` 0 or 1, the second shifted later by
half a readout duration, `sequence.tr_timing`'s `alt_te_delay`) times two starting
polarities. The ECO label is `2 * echo + alt_te` (`readout_labels` in `sequence.py`),
so ECO counts the interleaved echo times in order: incrementing ECO by one shifts the
echo time by half a readout gradient duration, and incrementing it by two shifts it by
one full readout gradient duration, regardless of which starting polarity or which
(phase, partition) line produced the readout. REV is 1 for a negative readout gradient
(`readout_labels`, from the same `readout_amplitude` that is written to that block's
own gx trapezoid), so it should always agree with the sign of that trapezoid's
amplitude as `analyze` reports it.

Tests 1-3 use an absolute tolerance of 1e-7 s on `te_s` and on differences of `te_s`.
This sits between two unrelated things. `acquisition()` writes the sequence to a
`.seq` file and reads it back, and an earlier measurement of that round trip on this
sequence found that it changes `te_s` by at most 1.2e-8 s, because pypulseq writes
gradient amplitudes with 6 significant digits and times as whole microseconds.
1e-7 s is still small enough to catch a genuine mismatch: the echoes in
a TR are spaced by half a readout gradient duration, which is milliseconds for every
variant tested here (about 6.3 ms for `default`), almost five orders of magnitude
above the tolerance. So 1e-7 s is comfortably above the round-trip noise and far below
any real difference in echo time.

Test 4 checks that no file still sets the SET label. The sequence currently sets SET
to the TR's starting polarity, which carries no information that ECO and REV do not
already give between them, so a later pull request removes it; until then, this check
is an expected failure.
"""

import itertools

import pytest
from protocols import ProtocolRun

_VARIANTS = ["default", "small", "even_echoes"]
_MAX_REPORTED = 5

# See the module docstring for why 1e-7 s sits between the round-trip precision loss
# (at most 1.2e-8 s) and the millisecond-scale echo spacing.
_TE_TOLERANCE_S = 1e-7


def _te_s_str(te_s: float | None) -> str:
    return "None" if te_s is None else f"{te_s:.9f}"


@pytest.mark.parametrize("variant", _VARIANTS)
def test_one_te_per_echo(acquisition, variant: str) -> None:
    """All readouts that share an ECO value have the same te_s, within _TE_TOLERANCE_S,
    for the default, small and even_echoes variants."""
    run: ProtocolRun = acquisition(variant)

    by_eco: dict[int, list[tuple[int, float | None]]] = {}
    for index, readout in enumerate(run.analysis.readouts):
        by_eco.setdefault(readout.labels["ECO"], []).append((index, readout.te_s))

    bad = []
    for eco, entries in sorted(by_eco.items()):
        reference = entries[0][1]
        for index, te_s in entries:
            if reference is None or te_s is None or abs(te_s - reference) > _TE_TOLERANCE_S:
                bad.append((eco, index, te_s, reference))

    if not bad:
        return

    total = len(run.analysis.readouts)
    lines = [f"{len(bad)} of {total} readouts have a te_s that disagrees with their ECO group:"]
    for eco, index, te_s, reference in bad[:_MAX_REPORTED]:
        lines.append(
            f"  readout {index}: ECO={eco} te_s={_te_s_str(te_s)} group te_s={_te_s_str(reference)}"
        )
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_te_order(acquisition, variant: str) -> None:
    """te_s increases with ECO, and for every ECO value e where e + 2 also exists, the
    difference between the two te_s values equals the readout gradient duration
    (gx_duration_s) of those readouts, within _TE_TOLERANCE_S, for the default, small
    and even_echoes variants."""
    run: ProtocolRun = acquisition(variant)

    te_by_eco: dict[int, float | None] = {}
    duration_by_eco: dict[int, float] = {}
    for readout in run.analysis.readouts:
        eco = readout.labels["ECO"]
        te_by_eco.setdefault(eco, readout.te_s)
        duration_by_eco.setdefault(eco, readout.gx_duration_s)

    ecos = sorted(te_by_eco)

    order_failures = []
    for previous, current in itertools.pairwise(ecos):
        te_previous, te_current = te_by_eco[previous], te_by_eco[current]
        if te_previous is None or te_current is None or te_current <= te_previous:
            order_failures.append(
                f"ECO {previous}->{current}: te_s {_te_s_str(te_previous)}"
                f"->{_te_s_str(te_current)} does not increase"
            )

    spacing_failures = []
    for eco in ecos:
        if eco + 2 not in te_by_eco:
            continue
        te_low, te_high = te_by_eco[eco], te_by_eco[eco + 2]
        if te_low is None or te_high is None:
            continue
        expected = duration_by_eco[eco]
        actual = te_high - te_low
        if abs(actual - expected) > _TE_TOLERANCE_S:
            spacing_failures.append(
                f"ECO {eco}->{eco + 2}: te_s difference {actual:.9f} != "
                f"gx_duration_s {expected:.9f}"
            )

    if not order_failures and not spacing_failures:
        return

    lines = [f"TE order or spacing is wrong for {len(ecos)} ECO values:"]
    lines.extend(order_failures[:_MAX_REPORTED])
    lines.extend(spacing_failures[:_MAX_REPORTED])
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
def test_rev_matches_gradient_sign(acquisition, variant: str) -> None:
    """REV is 1 exactly when gx_amplitude is negative, and 0 exactly when it is
    positive, for every readout, for the default, small and even_echoes variants."""
    run: ProtocolRun = acquisition(variant)

    bad = []
    for index, readout in enumerate(run.analysis.readouts):
        rev = readout.labels["REV"]
        expected = 1 if readout.gx_amplitude < 0 else 0
        if rev != expected:
            bad.append((index, rev, readout.gx_amplitude))

    if not bad:
        return

    total = len(run.analysis.readouts)
    lines = [f"{len(bad)} of {total} readouts have REV disagreeing with gx_amplitude's sign:"]
    for index, rev, gx_amplitude in bad[:_MAX_REPORTED]:
        lines.append(f"  readout {index}: REV={rev} gx_amplitude={gx_amplitude:.6f}")
    if len(bad) > _MAX_REPORTED:
        lines.append(f"  ... and {len(bad) - _MAX_REPORTED} more")
    pytest.fail("\n".join(lines))


@pytest.mark.parametrize("variant", _VARIANTS)
@pytest.mark.xfail(strict=True, reason="Phase 8: remove the SET label")
def test_no_set_label(acquisition, variant: str) -> None:
    """No file uses the SET label, for the default, small and even_echoes variants.

    Expected failure: the sequence still sets SET to the TR's starting polarity. SET
    carries no information that ECO and REV do not already give, and a later pull
    request removes it.
    """
    run: ProtocolRun = acquisition(variant)

    bad = [index for index, names in enumerate(run.analysis.label_names) if "SET" in names]

    if not bad:
        return

    total = len(run.analysis.label_names)
    pytest.fail(f"{len(bad)} of {total} files use the SET label: files {bad}")
