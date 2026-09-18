"""Checks the review report: that its data function returns numbers that agree with
`analyze`, that `main` writes a self-contained HTML file with those numbers in it, and
that a command-line parameter override reaches the report.

These tests build their own small variant, `GreParams(phase_fov_m=0.024,
partition_fov_m=0.024, num_segments=2)`, directly with `report.build_report_data`
(which runs the same build/write/read-back/analyze pipeline as `tests/conftest.py`),
rather than through the `acquisition` fixture, since `report.py` builds its own
sequence and does not take an already-analysed one. Where a test needs an independent
`analyze` result to compare against, it uses the `acquisition` fixture's `"small"`
variant, which is defined with the same parameters
(`tests/protocols.py`).
"""

import itertools
import math

import pytest
from protocols import ProtocolRun

from ex_vivo_gre_pulseq import report
from ex_vivo_gre_pulseq.sequence import GreParams

_SMALL_PARAMS = GreParams(phase_fov_m=0.024, partition_fov_m=0.024, num_segments=2)

# Formatting precision the report uses for TE values (ms), see report._fmt in
# _echoes_html. Tests that look for a TE value in the rendered page must format it
# the same way.
_TE_DIGITS = 3

# Absolute tolerance (1/m) for comparing the echo/polarity chart's kx values to
# `analyze`'s `Readout.k_first` / `k_last`. Both are the same closed-form trapezoid
# integral evaluated at the same time, so in practice they agree to within float
# round-off (about 1e-13 1/m); this is far looser, to allow for the two independent
# builds (report.build_report_data's own pipeline and the `acquisition` fixture's)
# to differ by more than bit-for-bit noise without failing the test.
_KX_TOLERANCE_PER_M = 1e-6

# Absolute tolerance (s) for comparing the readout-edge zoom's margins to a
# by-hand computation from an independent `analyze` result. Same reasoning as
# `_KX_TOLERANCE_PER_M`: both are exact, so this is far looser than the float
# round-off actually seen, to allow for the two independent builds.
_MARGIN_TOLERANCE_S = 1e-9


def test_report_data_matches_analysis(acquisition) -> None:
    """`build_report_data` on the small variant returns a TE list of the right
    length, the right number of files, a measured TR range that matches `analyze`,
    and an ADC-inside-flat-top flag that matches an independent computation from
    `analyze`'s output.
    """
    run: ProtocolRun = acquisition("small")
    data = report.build_report_data(run.params)

    expected_num_tes = 2 * run.params.echoes_per_tr
    assert len(data.echoes.te_ms) == expected_num_tes
    assert len(data.echoes.eco_values) == expected_num_tes

    assert data.protocol.num_files == len(run.paths)

    durations = [tr.duration_s for tr in run.analysis.trs]
    assert data.timing.tr_measured_min_s == min(durations)
    assert data.timing.tr_measured_max_s == max(durations)

    # Independently compute whether every ADC is inside its flat top, the same way
    # tests/test_readout.py's test_adc_inside_flat_top does, and compare to the
    # report's own check.
    tolerance_s = 1e-9
    expected_inside = all(
        readout.gx_flat_start_s - readout.adc_start_s <= tolerance_s
        and readout.adc_end_s - readout.gx_flat_end_s <= tolerance_s
        for readout in run.analysis.readouts
    )
    assert data.checks.adc_inside_flat_top_all == expected_inside


def test_main_writes_self_contained_html(tmp_path) -> None:
    """`main` writes an HTML file that starts with the doctype, names the sequence,
    lists its TE values, and has no external ("http://" or "https://") reference.
    """
    out_path = tmp_path / "report.html"
    exit_code = report.main(
        [
            str(out_path),
            "--phase-fov-m",
            str(_SMALL_PARAMS.phase_fov_m),
            "--partition-fov-m",
            str(_SMALL_PARAMS.partition_fov_m),
            "--num-segments",
            str(_SMALL_PARAMS.num_segments),
        ]
    )
    assert exit_code == 0

    text = out_path.read_text(encoding="utf-8")
    assert text.startswith("<!DOCTYPE html>")
    assert report.SEQUENCE_NAME in text

    data = report.build_report_data(_SMALL_PARAMS)
    for te_ms in data.echoes.te_ms:
        assert f"{te_ms:,.{_TE_DIGITS}f}" in text

    assert "http://" not in text
    assert "https://" not in text


def test_cli_override_changes_echo_count(tmp_path) -> None:
    """A `--echoes-per-tr` override on the command line reaches the report: the
    number of TE values written to the page changes accordingly.
    """
    out_path = tmp_path / "report.html"
    report.main(
        [
            str(out_path),
            "--phase-fov-m",
            str(_SMALL_PARAMS.phase_fov_m),
            "--partition-fov-m",
            str(_SMALL_PARAMS.partition_fov_m),
            "--num-segments",
            str(_SMALL_PARAMS.num_segments),
            "--echoes-per-tr",
            "2",
        ]
    )
    text = out_path.read_text(encoding="utf-8")

    overridden_params = GreParams(
        phase_fov_m=_SMALL_PARAMS.phase_fov_m,
        partition_fov_m=_SMALL_PARAMS.partition_fov_m,
        num_segments=_SMALL_PARAMS.num_segments,
        echoes_per_tr=2,
    )
    data = report.build_report_data(overridden_params)
    default_data = report.build_report_data(_SMALL_PARAMS)

    assert len(data.echoes.te_ms) != len(default_data.echoes.te_ms)
    for te_ms in data.echoes.te_ms:
        assert f"{te_ms:,.{_TE_DIGITS}f}" in text


def test_echo_polarity_traces_cover_four_tr_types(acquisition) -> None:
    """The echo/polarity chart has one trace per TR type: the four TR types that
    acquire the first (LIN, PAR) line (two TE shifts, each starting with the readout
    gradient positive or negative). Each trace has `echoes_per_tr` echo markers and
    `echoes_per_tr` readouts, one per lobe of that TR.
    """
    run: ProtocolRun = acquisition("small")
    data = report.build_report_data(run.params)
    traces = data.echo_polarity.traces

    assert len(traces) == 4
    for trace in traces:
        assert len(trace.echo_t_ms) == run.params.echoes_per_tr
        assert len(trace.readout_indices) == run.params.echoes_per_tr


def test_echo_polarity_trace_kx_matches_analysis(acquisition) -> None:
    """The chart's kx value at each readout's first and last ADC sample time matches
    `Readout.k_first[0]` / `k_last[0]` from an independent `analyze` call (the
    `acquisition` fixture's `"small"` variant): both are the same closed-form
    trapezoid integral evaluated at the same sample times, so they must agree.
    """
    run: ProtocolRun = acquisition("small")
    data = report.build_report_data(run.params)

    checked = 0
    for trace in data.echo_polarity.traces:
        for readout_index, (kx_first, kx_last) in zip(
            trace.readout_indices, trace.sample_kx_per_m, strict=True
        ):
            readout = run.analysis.readouts[readout_index]
            assert kx_first == pytest.approx(readout.k_first[0], abs=_KX_TOLERANCE_PER_M)
            assert kx_last == pytest.approx(readout.k_last[0], abs=_KX_TOLERANCE_PER_M)
            checked += 1
    assert checked == 4 * run.params.echoes_per_tr


def test_echo_polarity_rows_increase_and_have_opposite_polarity(acquisition) -> None:
    """The ECO table has `2 * echoes_per_tr` rows, one per ECO value, in increasing
    order of echo time, and for every row the readout gradient polarity and REV
    label for the TR type that starts positive are the opposite of the TR type that
    starts negative.
    """
    run: ProtocolRun = acquisition("small")
    data = report.build_report_data(run.params)
    rows = data.echo_polarity.rows

    assert len(rows) == 2 * run.params.echoes_per_tr
    te_values = [row.te_ms for row in rows]
    assert all(a < b for a, b in itertools.pairwise(te_values))
    for row in rows:
        assert row.pos_start_polarity == -row.neg_start_polarity
        assert row.pos_start_rev != row.neg_start_rev


def test_main_writes_echo_polarity_card(tmp_path) -> None:
    """`main` writes a second card with the "Echo and polarity map" heading and an
    inline `<svg` chart, and the page is still self-contained (no `http://` or
    `https://` reference).
    """
    out_path = tmp_path / "report.html"
    exit_code = report.main(
        [
            str(out_path),
            "--phase-fov-m",
            str(_SMALL_PARAMS.phase_fov_m),
            "--partition-fov-m",
            str(_SMALL_PARAMS.partition_fov_m),
            "--num-segments",
            str(_SMALL_PARAMS.num_segments),
        ]
    )
    assert exit_code == 0

    text = out_path.read_text(encoding="utf-8")
    assert "Echo and polarity map" in text
    assert "<svg" in text
    assert "http://" not in text
    assert "https://" not in text


def test_echo_polarity_y_axis_ticks_are_round_and_include_zero(acquisition) -> None:
    """The kx-vs-time chart's y-axis ticks are round values (a 1, 2 or 5 times a
    power of ten step) and always include kx = 0, since every echo marker sits on
    it.
    """
    run: ProtocolRun = acquisition("small")
    data = report.build_report_data(run.params)
    all_kx = [k for trace in data.echo_polarity.traces for k in trace.curve_kx_per_m]

    ticks = report._nice_ticks(min(all_kx), max(all_kx), report._N_Y_TICKS, include_zero=True)

    assert 0.0 in ticks
    assert len(ticks) >= 2
    step = ticks[1] - ticks[0]
    assert all(b - a == pytest.approx(step) for a, b in itertools.pairwise(ticks))
    leading_digit = step / (10.0 ** math.floor(math.log10(step)))
    assert any(abs(leading_digit - nice) < 1e-9 for nice in (1.0, 2.0, 5.0))


def test_readout_edge_zoom_matches_analysis(acquisition) -> None:
    """The readout-edge zoom's flat-top/ADC margins, for the first readout of the
    first TR type, equal `adc_start_s - gx_flat_start_s` and `gx_flat_end_s -
    adc_end_s` computed by hand from an independent `analyze` result, and its
    gradient amplitude and flat-top edges match that same readout too.
    """
    run: ProtocolRun = acquisition("small")
    data = report.build_report_data(run.params)
    zoom = data.echo_polarity.edge_zoom

    first_tr = run.analysis.trs[0]
    first_readout = run.analysis.readouts[first_tr.readout_indices[0]]

    expected_start_margin = first_readout.adc_start_s - first_readout.gx_flat_start_s
    expected_end_margin = first_readout.gx_flat_end_s - first_readout.adc_end_s

    assert zoom.start_margin_s == pytest.approx(expected_start_margin, abs=_MARGIN_TOLERANCE_S)
    assert zoom.end_margin_s == pytest.approx(expected_end_margin, abs=_MARGIN_TOLERANCE_S)
    assert zoom.gx_amplitude_hz_per_m == pytest.approx(first_readout.gx_amplitude)
    assert zoom.gx_flat_start_s == pytest.approx(first_readout.gx_flat_start_s)
    assert zoom.gx_flat_end_s == pytest.approx(first_readout.gx_flat_end_s)
    assert zoom.adc_start_s == pytest.approx(first_readout.adc_start_s)
    assert zoom.adc_end_s == pytest.approx(first_readout.adc_end_s)


def test_main_writes_readout_edge_zoom_panel(tmp_path) -> None:
    """`main` writes the "Readout edge (zoom)" heading and two `<svg` charts (the
    main kx-vs-time chart and the zoom chart), and the page is still
    self-contained.
    """
    out_path = tmp_path / "report.html"
    report.main(
        [
            str(out_path),
            "--phase-fov-m",
            str(_SMALL_PARAMS.phase_fov_m),
            "--partition-fov-m",
            str(_SMALL_PARAMS.partition_fov_m),
            "--num-segments",
            str(_SMALL_PARAMS.num_segments),
        ]
    )
    text = out_path.read_text(encoding="utf-8")

    assert "Readout edge (zoom)" in text
    assert text.count("<svg") == 2
    assert "http://" not in text
    assert "https://" not in text
