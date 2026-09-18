"""Build and write an HTML review report for the ex-vivo GRE sequence.

`main` builds the sequence with `build_segments`, writes it to `.seq` files with
`write_segments`, reads the files back with pypulseq, and analyses the read-back
sequences with `ex_vivo_gre_pulseq.seq_analysis.analyze` -- the same pipeline
`tests/conftest.py` uses, so the report describes the files a scanner would load, not
the sequence still in memory. It writes one self-contained HTML file with a single
"Acquisition summary" card.

The point of the report is comparison: generate it on two git branches (for example
before and after a change to `sequence.py`) and compare the numbers to see what the
change did to the protocol. A command-line option is available for each `GreParams`
field that a reader might want to vary when comparing (see `_OVERRIDE_FIELDS`).

This module keeps the numbers (`build_report_data`, returning a `ReportData`) separate
from the markup (`render_html`), so a later change can add more cards without
touching how the numbers are computed.
"""

import argparse
import dataclasses
import datetime
import html
import itertools
import math
import tempfile
from collections.abc import Iterable
from importlib.metadata import version
from pathlib import Path

import pypulseq as pp

# _Trap, _summarize_block and _trap_moment are analyze()'s own block parsing and
# trapezoid-moment math. The echo/polarity chart (_echo_traces) reuses them rather
# than re-implementing the same formulas, so its kx values agree with analyze()'s by
# construction.
from ex_vivo_gre_pulseq.seq_analysis import (
    Acquisition,
    Readout,
    _summarize_block,
    _Trap,
    _trap_moment,
    analyze,
)
from ex_vivo_gre_pulseq.sequence import (
    DEFAULT_PARAMS,
    Encoding,
    GreParams,
    build_segments,
    encoding,
    make_system,
    write_segments,
)

SEQUENCE_NAME = "ex-vivo-gre"

# Tolerance for the ky/kz-vs-label check, as a fraction of the k-space step on that
# axis (1 / fov_m). Matches tests/test_kspace_encoding.py.
_K_STEP_TOLERANCE_FACTOR = 1e-3

# Absolute tolerance (s) for the ADC to be considered inside the readout gradient's
# flat top. Matches tests/test_readout.py's test_adc_inside_flat_top.
_FLAT_TOP_TOLERANCE_S = 1e-9

# Tolerance (1/m) used to cluster end-of-TR gradient moments into "distinct values"
# for the spoiling table. Matches tests/test_spoiling.py's _MOMENT_TOL: far above the
# round-trip noise from writing and reading back a .seq file, far below a real
# difference between TRs.
_MOMENT_CLUSTER_TOL_PER_M = 1e-2

# The GreParams fields that main() exposes as `--<name>` command-line options, and
# their argparse type. Order matches the order they are listed in sequence.py.
_OVERRIDE_TYPES: dict[str, type] = {
    "min_resolution_m": float,
    "readout_fov_m": float,
    "phase_fov_m": float,
    "partition_fov_m": float,
    "readout_bw_hzperpix": float,
    "echoes_per_tr": int,
    "num_segments": int,
    "tr_s": float,
    "flip_angle_deg": float,
}


@dataclasses.dataclass(frozen=True)
class HeaderInfo:
    """The sequence name, the parameters that differ from the defaults, the
    pypulseq version, and the time the report was generated."""

    sequence_name: str
    changed_params: tuple[tuple[str, object, object], ...]  # (name, value, default)
    pypulseq_version: str
    generated_at: str


@dataclasses.dataclass(frozen=True)
class ProtocolInfo:
    """Matrix size, field of view, voxel size, flip angle, TR, echo count and file
    count."""

    readout_voxels: int
    phase_voxels: int
    partition_voxels: int
    readout_fov_m: float
    phase_fov_m: float
    partition_fov_m: float
    readout_voxel_m: float
    phase_voxel_m: float
    partition_voxel_m: float
    flip_angle_deg: float
    tr_s: float
    echoes_per_tr: int
    num_tes: int
    num_files: int


@dataclasses.dataclass(frozen=True)
class ReadoutInfo:
    """Readout timing and k-space geometry, from a representative readout (the ADC
    and readout gradient are the same event, reused for every TR, so these fields do
    not vary across the acquisition except for the sign of the gradient amplitude and
    the exact position of a kx zero crossing)."""

    nominal_hz_per_pixel: float
    dwell_s: float
    real_hz_per_pixel: float
    num_samples: int
    oversampling_factor: float
    gradient_amplitude_hz_per_m: float
    flat_top_duration_s: float
    adc_duration_s: float
    adc_start_margin_s: float  # adc_start_s - gx_flat_start_s; >= 0 means inside
    adc_end_margin_s: float  # gx_flat_end_s - adc_end_s; >= 0 means inside
    adc_inside_flat_top: bool
    k_step_times_two_fov: float  # 1.0 when the field of view is exact
    kx_zero_sample: float | None


@dataclasses.dataclass(frozen=True)
class EchoInfo:
    """Echo times in ECO order, and the spacing between neighbouring ECO values."""

    eco_values: tuple[int, ...]
    te_ms: tuple[float, ...]
    spacing_ms: tuple[float, ...]  # len(te_ms) - 1 entries


@dataclasses.dataclass(frozen=True)
class TimingInfo:
    """TR from the parameters and as measured, file and total durations, and TR and
    readout counts."""

    tr_nominal_s: float
    tr_measured_min_s: float
    tr_measured_max_s: float
    file_durations_s: tuple[float, ...]
    total_duration_s: float
    num_trs: int
    num_readouts: int


@dataclasses.dataclass(frozen=True)
class SpoilingInfo:
    """The distinct end-of-TR gradient moments on each axis, and the RF spoiling
    increment."""

    readout_end_moments_per_m: tuple[float, ...]
    phase_end_moments_per_m: tuple[float, ...]
    partition_end_moments_per_m: tuple[float, ...]
    rf_spoiling_inc_deg: float


@dataclasses.dataclass(frozen=True)
class ChecksInfo:
    """pypulseq's own timing check for each file, and three quick checks computed by
    this report."""

    file_timing_ok: tuple[bool, ...]
    file_timing_num_errors: tuple[int, ...]
    ky_matches_lin: bool
    kz_matches_par: bool
    keys_unique: bool
    adc_inside_flat_top_all: bool


@dataclasses.dataclass(frozen=True)
class EchoTrace:
    """One TR type's kx-vs-time trace: kx (1/m) on the readout axis against time (ms)
    since the excitation centre, from the excitation to the end of the spoiler (the
    rest of the TR is a flat delay and is not plotted).

    `readout_indices` holds the global index into `Acquisition.readouts` of each of
    this TR's `echoes_per_tr` readouts, in play order (its "lobe"). The other
    per-echo tuples (`echo_t_ms`, `flat_windows_ms`, `adc_segments`, `polarities`,
    `revs`, `sample_kx_per_m`) are indexed the same way.
    """

    label: str
    te_shift: int
    start_polarity: int  # +1: the TR's first readout gradient is positive; -1: negative
    curve_t_ms: tuple[float, ...]
    curve_kx_per_m: tuple[float, ...]
    readout_indices: tuple[int, ...]
    echo_t_ms: tuple[float, ...]  # kx == 0 at each of these times
    flat_windows_ms: tuple[tuple[float, float], ...]  # (start, end) of the flat top
    adc_segments: tuple[tuple[tuple[float, float], ...], ...]  # (t_ms, kx) along the ADC window
    polarities: tuple[int, ...]  # sign of the readout gradient amplitude, one per lobe
    revs: tuple[int, ...]  # the REV label value, one per lobe
    sample_kx_per_m: tuple[tuple[float, float], ...]  # (kx at first sample, kx at last sample)


@dataclasses.dataclass(frozen=True)
class EchoPolarityRow:
    """One ECO value: its echo time, which TE shift and readout lobe it comes from,
    and the readout gradient polarity and REV label for the TR type that starts with
    a positive readout gradient and for the one that starts negative."""

    eco: int
    te_ms: float
    te_shift: int
    lobe: int
    pos_start_polarity: int  # +1 or -1
    pos_start_rev: int
    neg_start_polarity: int  # +1 or -1
    neg_start_rev: int


@dataclasses.dataclass(frozen=True)
class ReadoutEdgeZoom:
    """The first readout of the first TR type, in enough detail to draw its gradient
    ramps near the flat-top edges: the readout gradient's own trapezoid timing
    (`gx_delay_s`, `gx_rise_s`, `gx_flat_s`, `gx_fall_s`, all relative to the block
    start) and amplitude, and the ADC window (`adc_start_s`, `adc_end_s`, also
    relative to the block start)."""

    gx_amplitude_hz_per_m: float
    gx_delay_s: float
    gx_rise_s: float
    gx_flat_s: float
    gx_fall_s: float
    adc_start_s: float
    adc_end_s: float

    @property
    def gx_flat_start_s(self) -> float:
        return self.gx_delay_s + self.gx_rise_s

    @property
    def gx_flat_end_s(self) -> float:
        return self.gx_flat_start_s + self.gx_flat_s

    @property
    def start_margin_s(self) -> float:
        """adc_start_s - gx_flat_start_s; >= 0 means the ADC starts inside the flat top."""
        return self.adc_start_s - self.gx_flat_start_s

    @property
    def end_margin_s(self) -> float:
        """gx_flat_end_s - adc_end_s; >= 0 means the ADC ends inside the flat top."""
        return self.gx_flat_end_s - self.adc_end_s


@dataclasses.dataclass(frozen=True)
class EchoPolarityChart:
    """The kx-vs-time traces of the four TR types that acquire the first (LIN, PAR)
    line, the table of ECO values, TE shifts, lobes and polarities they build, and a
    zoomed view of the first readout's two flat-top edges."""

    traces: tuple[EchoTrace, ...]
    rows: tuple[EchoPolarityRow, ...]
    edge_zoom: ReadoutEdgeZoom


@dataclasses.dataclass(frozen=True)
class ReportData:
    """Every number the report shows, computed once from a built and analysed
    acquisition."""

    header: HeaderInfo
    protocol: ProtocolInfo
    readout: ReadoutInfo
    echoes: EchoInfo
    echo_polarity: EchoPolarityChart
    timing: TimingInfo
    spoiling: SpoilingInfo
    checks: ChecksInfo


def _distinct_values(values: Iterable[float], tol: float) -> tuple[float, ...]:
    """Return the distinct values among `values`, in increasing order.

    Values within `tol` of their neighbour in sorted order are treated as the same
    value (to absorb floating-point and .seq round-trip noise) and reported as the
    mean of that cluster.
    """
    ordered = sorted(values)
    if not ordered:
        return ()
    clusters: list[list[float]] = [[ordered[0]]]
    for value in ordered[1:]:
        if value - clusters[-1][-1] <= tol:
            clusters[-1].append(value)
        else:
            clusters.append([value])
    return tuple(sum(cluster) / len(cluster) for cluster in clusters)


def _header_info(params: GreParams) -> HeaderInfo:
    changed = []
    for field in dataclasses.fields(GreParams):
        default_value = getattr(DEFAULT_PARAMS, field.name)
        value = getattr(params, field.name)
        if value != default_value:
            changed.append((field.name, value, default_value))
    return HeaderInfo(
        sequence_name=SEQUENCE_NAME,
        changed_params=tuple(changed),
        pypulseq_version=version("pypulseq"),
        generated_at=datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    )


def _protocol_info(params: GreParams, enc: Encoding, num_files: int, num_tes: int) -> ProtocolInfo:
    readout_voxels = int(enc.readout_num_voxels)
    phase_voxels = int(enc.phase_num_voxels)
    partition_voxels = int(enc.partition_num_voxels)
    return ProtocolInfo(
        readout_voxels=readout_voxels,
        phase_voxels=phase_voxels,
        partition_voxels=partition_voxels,
        readout_fov_m=params.readout_fov_m,
        phase_fov_m=params.phase_fov_m,
        partition_fov_m=params.partition_fov_m,
        readout_voxel_m=params.readout_fov_m / readout_voxels,
        phase_voxel_m=params.phase_fov_m / phase_voxels,
        partition_voxel_m=params.partition_fov_m / partition_voxels,
        flip_angle_deg=params.flip_angle_deg,
        tr_s=params.tr_s,
        echoes_per_tr=params.echoes_per_tr,
        num_tes=num_tes,
        num_files=num_files,
    )


def _readout_info(params: GreParams, enc: Encoding, acquisition: Acquisition) -> ReadoutInfo:
    readouts = acquisition.readouts
    first = readouts[0]
    readout_voxels = int(enc.readout_num_voxels)

    dwell_s = first.dwell_s
    num_samples = first.num_samples
    real_hz_per_pixel = 1.0 / (2.0 * dwell_s * readout_voxels)
    flat_top_duration_s = first.gx_flat_end_s - first.gx_flat_start_s
    adc_duration_s = first.adc_end_s - first.adc_start_s
    adc_start_margin_s = first.adc_start_s - first.gx_flat_start_s
    adc_end_margin_s = first.gx_flat_end_s - first.adc_end_s
    adc_inside_flat_top = (
        adc_start_margin_s >= -_FLAT_TOP_TOLERANCE_S and adc_end_margin_s >= -_FLAT_TOP_TOLERANCE_S
    )

    step = (first.k_last[0] - first.k_first[0]) / (num_samples - 1)
    k_step_times_two_fov = abs(step) * 2.0 * params.readout_fov_m

    kx_zero_sample = next(
        (r.kx_zero_sample for r in readouts if r.kx_zero_sample is not None), None
    )

    return ReadoutInfo(
        nominal_hz_per_pixel=params.readout_bw_hzperpix,
        dwell_s=dwell_s,
        real_hz_per_pixel=real_hz_per_pixel,
        num_samples=num_samples,
        oversampling_factor=num_samples / readout_voxels,
        gradient_amplitude_hz_per_m=abs(first.gx_amplitude),
        flat_top_duration_s=flat_top_duration_s,
        adc_duration_s=adc_duration_s,
        adc_start_margin_s=adc_start_margin_s,
        adc_end_margin_s=adc_end_margin_s,
        adc_inside_flat_top=adc_inside_flat_top,
        k_step_times_two_fov=k_step_times_two_fov,
        kx_zero_sample=kx_zero_sample,
    )


def _echo_info(acquisition: Acquisition) -> EchoInfo:
    te_by_eco: dict[int, float | None] = {}
    for readout in acquisition.readouts:
        te_by_eco.setdefault(readout.labels["ECO"], readout.te_s)

    ecos = tuple(sorted(te_by_eco))
    te_ms = tuple(
        te_by_eco[eco] * 1e3 if te_by_eco[eco] is not None else float("nan") for eco in ecos
    )
    spacing_ms = tuple(b - a for a, b in itertools.pairwise(te_ms))
    return EchoInfo(eco_values=ecos, te_ms=te_ms, spacing_ms=spacing_ms)


def _timing_info(
    params: GreParams, acquisition: Acquisition, file_durations_s: tuple[float, ...]
) -> TimingInfo:
    durations = [tr.duration_s for tr in acquisition.trs]
    return TimingInfo(
        tr_nominal_s=params.tr_s,
        tr_measured_min_s=min(durations),
        tr_measured_max_s=max(durations),
        file_durations_s=file_durations_s,
        total_duration_s=sum(file_durations_s),
        num_trs=len(acquisition.trs),
        num_readouts=len(acquisition.readouts),
    )


def _spoiling_info(params: GreParams, acquisition: Acquisition) -> SpoilingInfo:
    trs = acquisition.trs
    return SpoilingInfo(
        readout_end_moments_per_m=_distinct_values(
            (tr.end_moment[0] for tr in trs), _MOMENT_CLUSTER_TOL_PER_M
        ),
        phase_end_moments_per_m=_distinct_values(
            (tr.end_moment[1] for tr in trs), _MOMENT_CLUSTER_TOL_PER_M
        ),
        partition_end_moments_per_m=_distinct_values(
            (tr.end_moment[2] for tr in trs), _MOMENT_CLUSTER_TOL_PER_M
        ),
        rf_spoiling_inc_deg=params.rf_spoiling_inc_deg,
    )


def _checks_info(
    params: GreParams,
    enc: Encoding,
    acquisition: Acquisition,
    timing_checks: list[tuple[bool, list]],
) -> ChecksInfo:
    phase_voxels = int(enc.phase_num_voxels)
    partition_voxels = int(enc.partition_num_voxels)
    ky_tolerance = _K_STEP_TOLERANCE_FACTOR / params.phase_fov_m
    kz_tolerance = _K_STEP_TOLERANCE_FACTOR / params.partition_fov_m

    ky_matches_lin = True
    kz_matches_par = True
    keys_unique = True
    adc_inside_flat_top_all = True
    seen_keys: set[tuple[int, int, int, int]] = set()

    for readout in acquisition.readouts:
        labels = readout.labels

        expected_ky = (labels["LIN"] - phase_voxels / 2) / params.phase_fov_m
        if (
            abs(readout.k_first[1] - expected_ky) > ky_tolerance
            or abs(readout.k_last[1] - expected_ky) > ky_tolerance
        ):
            ky_matches_lin = False

        expected_kz = (labels["PAR"] - partition_voxels / 2) / params.partition_fov_m
        if (
            abs(readout.k_first[2] - expected_kz) > kz_tolerance
            or abs(readout.k_last[2] - expected_kz) > kz_tolerance
        ):
            kz_matches_par = False

        key = (labels["LIN"], labels["PAR"], labels["ECO"], labels["REV"])
        if key in seen_keys:
            keys_unique = False
        seen_keys.add(key)

        start_margin = readout.adc_start_s - readout.gx_flat_start_s
        end_margin = readout.gx_flat_end_s - readout.adc_end_s
        if start_margin < -_FLAT_TOP_TOLERANCE_S or end_margin < -_FLAT_TOP_TOLERANCE_S:
            adc_inside_flat_top_all = False

    return ChecksInfo(
        file_timing_ok=tuple(ok for ok, _errors in timing_checks),
        file_timing_num_errors=tuple(len(errors) for _ok, errors in timing_checks),
        ky_matches_lin=ky_matches_lin,
        kz_matches_par=kz_matches_par,
        keys_unique=keys_unique,
        adc_inside_flat_top_all=adc_inside_flat_top_all,
    )


# --- Echo and polarity map --------------------------------------------------------

# The number of readouts read out at the start of the first file, all for the same
# (LIN, PAR) line: TE shift 0 starting positive, TE shift 0 starting negative, TE
# shift 1 starting positive, TE shift 1 starting negative (see sequence.py's
# build_segments: the alt_te, polarity loop). This module does not assume that
# order; it reads te_shift and start_polarity back out of each TR's own readouts.
_NUM_TR_TYPES = 4

# Points used to sample each ramp (rise or fall) of a readout trapezoid when drawing
# the kx-vs-time curve, so the curve looks smooth through the quadratic ramp instead
# of a straight line between its endpoints. Flat or zero regions need only their two
# endpoints, since kx is exactly linear or constant there.
_TRACE_RAMP_POINTS = 6


def _trap_breakpoints(trap: _Trap | None, lo: float, hi: float) -> list[float]:
    """The trapezoid's rise/flat/fall breakpoints strictly inside (lo, hi), all in
    seconds relative to the block start."""
    if trap is None:
        return []
    candidates = (trap.delay, trap.delay + trap.rise, trap.delay + trap.rise + trap.flat, trap.end)
    return [c for c in candidates if lo < c < hi]


def _is_ramp_region(trap: _Trap | None, a: float, b: float) -> bool:
    """Whether the whole interval [a, b] (s, relative to block start) lies within one
    ramp (rise or fall) of `trap`, where kx is quadratic in time rather than constant
    or linear."""
    if trap is None:
        return False
    tol = 1e-15
    rise_a, rise_b = trap.delay, trap.delay + trap.rise
    fall_a, fall_b = trap.delay + trap.rise + trap.flat, trap.end
    in_rise = trap.rise > 0.0 and a >= rise_a - tol and b <= rise_b + tol
    in_fall = trap.fall > 0.0 and a >= fall_a - tol and b <= fall_b + tol
    return in_rise or in_fall


def _sample_u(trap: _Trap | None, lo: float, hi: float, n_ramp: int) -> list[float]:
    """Return sample times (s, relative to block start) from `lo` to `hi` inclusive,
    subdividing each ramp of `trap` into `n_ramp` steps and leaving flat or zero
    regions as a single straight segment."""
    if hi <= lo:
        return [lo]
    edges = sorted({lo, hi, *_trap_breakpoints(trap, lo, hi)})
    samples = [edges[0]]
    for a, b in itertools.pairwise(edges):
        steps = n_ramp if _is_ramp_region(trap, a, b) else 1
        for k in range(1, steps + 1):
            samples.append(a + (b - a) * k / steps)
    return samples


def _tr_type_label(te_shift: int, start_polarity: int) -> str:
    sign = "positive" if start_polarity > 0 else "negative"
    return f"TE shift {te_shift}, starts {sign}"


def _echo_traces(
    seq0: pp.Sequence, acquisition: Acquisition, echoes_per_tr: int
) -> tuple[EchoTrace, ...]:
    """Return the kx-vs-time traces of the first `_NUM_TR_TYPES` TRs of `seq0` (the
    first read-back sequence), which `analyze` reports as
    `acquisition.trs[0:_NUM_TR_TYPES]`.

    Walks `seq0`'s blocks the same way `seq_analysis.analyze` does, reusing its block
    summary (`_summarize_block`) and trapezoid-moment function (`_trap_moment`), so
    the kx values agree with `analyze`'s own `Readout.k_first` / `k_last` by
    construction (`tests/test_report.py` checks this at each readout's first and last
    sample). Each trace stops one block after its TR's last readout (the spoiler),
    since the rest of the TR is a flat delay with nothing to plot.
    """
    readouts_by_block: dict[int, tuple[int, Readout]] = {
        r.block_index: (i, r) for i, r in enumerate(acquisition.readouts) if r.file_index == 0
    }

    curves: list[list[tuple[float, float]]] = []
    echo_ts: list[list[float]] = []
    flats: list[list[tuple[float, float]]] = []
    adc_segments: list[list[tuple[tuple[float, float], ...]]] = []
    sample_kxs: list[list[tuple[float, float]]] = []
    readout_idxs: list[list[int]] = []
    polarities: list[list[int]] = []
    revs: list[list[int]] = []
    start_polarity: list[int | None] = []
    te_shift: list[int | None] = []
    echo_count: list[int] = []
    finishing: list[bool] = []
    done: list[bool] = []

    tr_ordinal = -1
    elapsed = 0.0
    tr_centre = 0.0
    kx_acc = 0.0

    for block_index in seq0.block_events:
        info = _summarize_block(seq0, block_index)
        duration = float(seq0.block_durations[block_index])

        if info.rf_centre is not None:
            if tr_ordinal + 1 >= _NUM_TR_TYPES:
                break
            tr_ordinal += 1
            elapsed = 0.0
            tr_centre = info.rf_centre
            kx_acc = -_trap_moment(info.traps[0], tr_centre)
            curves.append([])
            echo_ts.append([])
            flats.append([])
            adc_segments.append([])
            sample_kxs.append([])
            readout_idxs.append([])
            polarities.append([])
            revs.append([])
            start_polarity.append(None)
            te_shift.append(None)
            echo_count.append(0)
            finishing.append(False)
            done.append(False)

        if tr_ordinal < 0 or done[tr_ordinal]:
            continue

        trap = info.traps[0]
        t_block_start = elapsed - tr_centre

        for u in _sample_u(trap, 0.0, duration, _TRACE_RAMP_POINTS):
            curves[tr_ordinal].append(((t_block_start + u) * 1e3, kx_acc + _trap_moment(trap, u)))

        if info.adc is not None:
            global_index, readout = readouts_by_block[block_index]
            if start_polarity[tr_ordinal] is None:
                start_polarity[tr_ordinal] = 1 if trap.amplitude > 0.0 else -1
                te_shift[tr_ordinal] = readout.labels["ECO"] % 2

            if readout.te_s is not None:
                echo_ts[tr_ordinal].append(readout.te_s * 1e3)
            flats[tr_ordinal].append(
                (
                    (t_block_start + readout.gx_flat_start_s) * 1e3,
                    (t_block_start + readout.gx_flat_end_s) * 1e3,
                )
            )
            adc_segments[tr_ordinal].append(
                tuple(
                    ((t_block_start + u) * 1e3, kx_acc + _trap_moment(trap, u))
                    for u in _sample_u(
                        trap, readout.adc_start_s, readout.adc_end_s, _TRACE_RAMP_POINTS
                    )
                )
            )
            t_first = readout.adc_start_s + 0.5 * readout.dwell_s
            t_last = readout.adc_end_s - 0.5 * readout.dwell_s
            sample_kxs[tr_ordinal].append(
                (kx_acc + _trap_moment(trap, t_first), kx_acc + _trap_moment(trap, t_last))
            )
            readout_idxs[tr_ordinal].append(global_index)
            polarities[tr_ordinal].append(1 if trap.amplitude > 0.0 else -1)
            revs[tr_ordinal].append(readout.labels["REV"])
            echo_count[tr_ordinal] += 1

        kx_acc += _trap_moment(trap, duration)
        elapsed += duration

        if finishing[tr_ordinal]:
            done[tr_ordinal] = True
        elif echo_count[tr_ordinal] >= echoes_per_tr:
            finishing[tr_ordinal] = True

    return tuple(
        EchoTrace(
            label=_tr_type_label(te_shift[i], start_polarity[i]),
            te_shift=te_shift[i],
            start_polarity=start_polarity[i],
            curve_t_ms=tuple(t for t, _k in curves[i]),
            curve_kx_per_m=tuple(k for _t, k in curves[i]),
            readout_indices=tuple(readout_idxs[i]),
            echo_t_ms=tuple(echo_ts[i]),
            flat_windows_ms=tuple(flats[i]),
            adc_segments=tuple(adc_segments[i]),
            polarities=tuple(polarities[i]),
            revs=tuple(revs[i]),
            sample_kx_per_m=tuple(sample_kxs[i]),
        )
        for i in range(len(curves))
    )


def _echo_polarity_rows(
    traces: tuple[EchoTrace, ...], readouts: tuple[Readout, ...]
) -> tuple[EchoPolarityRow, ...]:
    """Return one row per ECO value, pairing up the trace that starts with a positive
    readout gradient and the one that starts negative, for each TE shift."""
    pos_by_shift = {t.te_shift: t for t in traces if t.start_polarity > 0}
    neg_by_shift = {t.te_shift: t for t in traces if t.start_polarity < 0}

    rows = []
    for shift in sorted(pos_by_shift):
        pos_trace = pos_by_shift[shift]
        neg_trace = neg_by_shift[shift]
        for lobe in range(len(pos_trace.readout_indices)):
            pos_readout = readouts[pos_trace.readout_indices[lobe]]
            rows.append(
                EchoPolarityRow(
                    eco=pos_readout.labels["ECO"],
                    te_ms=pos_readout.te_s * 1e3,
                    te_shift=shift,
                    lobe=lobe,
                    pos_start_polarity=pos_trace.polarities[lobe],
                    pos_start_rev=pos_trace.revs[lobe],
                    neg_start_polarity=neg_trace.polarities[lobe],
                    neg_start_rev=neg_trace.revs[lobe],
                )
            )
    rows.sort(key=lambda r: r.eco)
    return tuple(rows)


def _readout_edge_zoom(
    seq0: pp.Sequence, acquisition: Acquisition, first_trace: EchoTrace
) -> ReadoutEdgeZoom:
    """Return the first readout of `first_trace` (the first readout of the first TR
    type) in enough detail to draw its gradient ramps near the two flat-top edges.

    Re-parses that one block with `_summarize_block` to get the readout gradient's
    own delay/rise/flat/fall timing, which `Readout` does not carry (it only has the
    derived `gx_flat_start_s` / `gx_flat_end_s`).
    """
    readout = acquisition.readouts[first_trace.readout_indices[0]]
    trap = _summarize_block(seq0, readout.block_index).traps[0]
    return ReadoutEdgeZoom(
        gx_amplitude_hz_per_m=trap.amplitude,
        gx_delay_s=trap.delay,
        gx_rise_s=trap.rise,
        gx_flat_s=trap.flat,
        gx_fall_s=trap.fall,
        adc_start_s=readout.adc_start_s,
        adc_end_s=readout.adc_end_s,
    )


def _echo_polarity_info(
    seq0: pp.Sequence, acquisition: Acquisition, echoes_per_tr: int
) -> EchoPolarityChart:
    """Return the chart data for the "Echo and polarity map" card: the four TR
    types' kx-vs-time traces for the first (LIN, PAR) line, the ECO/polarity table
    built from them, and a zoomed view of the first readout's flat-top edges."""
    traces = _echo_traces(seq0, acquisition, echoes_per_tr)
    rows = _echo_polarity_rows(traces, acquisition.readouts)
    edge_zoom = _readout_edge_zoom(seq0, acquisition, traces[0])
    return EchoPolarityChart(traces=traces, rows=rows, edge_zoom=edge_zoom)


def build_report_data(params: GreParams) -> ReportData:
    """Build, write, read back and analyse the sequence for `params`, and return the
    numbers the report shows.

    Writes the segments to a temporary directory and deletes it before returning, so
    that the numbers describe the files a scanner would load (round-tripped through
    the .seq format) without leaving any file behind.
    """
    system = make_system(params)
    enc = encoding(params, system)
    sequences = build_segments(params)

    with tempfile.TemporaryDirectory(prefix="ex-vivo-gre-report-") as tmp_dir:
        paths = write_segments(sequences, tmp_dir)
        read_back = []
        for path in paths:
            seq = pp.Sequence()
            seq.read(str(path))
            read_back.append(seq)
        timing_checks = [seq.check_timing() for seq in read_back]
        file_durations_s = tuple(float(seq.duration()[0]) for seq in read_back)

    acquisition = analyze(read_back)
    echoes = _echo_info(acquisition)

    return ReportData(
        header=_header_info(params),
        protocol=_protocol_info(params, enc, len(sequences), len(echoes.eco_values)),
        readout=_readout_info(params, enc, acquisition),
        echoes=echoes,
        echo_polarity=_echo_polarity_info(read_back[0], acquisition, params.echoes_per_tr),
        timing=_timing_info(params, acquisition, file_durations_s),
        spoiling=_spoiling_info(params, acquisition),
        checks=_checks_info(params, enc, acquisition, timing_checks),
    )


# --- Markup ---------------------------------------------------------------------

_CSS = """
body {
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
  margin: 2rem auto;
  max-width: 900px;
  padding: 0 1rem;
  line-height: 1.4;
  color: #1a1a1a;
  background: #fff;
}
h1 {
  font-size: 1.3rem;
  margin-bottom: 0.2rem;
}
.meta {
  color: #555;
  margin-bottom: 1.5rem;
  font-size: 0.9rem;
}
.meta ul {
  margin: 0.3rem 0 0 0;
  padding-left: 1.2rem;
}
.card {
  border: 1px solid #ccc;
  border-radius: 6px;
  padding: 0.25rem 1.25rem 1.25rem 1.25rem;
}
.card > h2 {
  margin-top: 1rem;
}
.card > h3 {
  margin-bottom: 0.3rem;
}
table {
  border-collapse: collapse;
  width: 100%;
  margin-bottom: 1.4rem;
  font-variant-numeric: tabular-nums;
  font-size: 0.95rem;
}
th, td {
  border-bottom: 1px solid #ddd;
  padding: 0.3rem 0.6rem;
  text-align: left;
  vertical-align: top;
}
td.num, th.num {
  text-align: right;
}
p.note {
  color: #555;
  font-size: 0.9rem;
}
.card svg {
  max-width: 100%;
  height: auto;
  display: block;
  margin: 0.4rem 0 1rem 0;
}
"""


def _table(headers: list[str], rows: list[list[object]], numeric_cols: frozenset[int]) -> str:
    """One HTML table, with every cell escaped. `numeric_cols` are the 0-based column
    indices to right-align."""
    head = "".join(
        f'<th class="num">{html.escape(h)}</th>'
        if i in numeric_cols
        else f"<th>{html.escape(h)}</th>"
        for i, h in enumerate(headers)
    )
    body_rows = []
    for row in rows:
        cells = []
        for i, cell in enumerate(row):
            cls = ' class="num"' if i in numeric_cols else ""
            cells.append(f"<td{cls}>{html.escape(str(cell))}</td>")
        body_rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>"


def _kv_table(rows: list[tuple[str, object]]) -> str:
    """A two-column "Field" / "Value" table, value right-aligned."""
    return _table(["Field", "Value"], [[label, value] for label, value in rows], frozenset({1}))


def _fmt(value: float, digits: int) -> str:
    return f"{value:,.{digits}f}"


def _fmt_us(value_s: float, digits: int = 3) -> str:
    return _fmt(value_s * 1e6, digits)


def _fmt_signed_us(value_s: float, digits: int = 3) -> str:
    return f"{value_s * 1e6:+,.{digits}f}"


def _fmt_ms(value_s: float, digits: int = 3) -> str:
    return _fmt(value_s * 1e3, digits)


def _fmt_mm(value_m: float, digits: int = 3) -> str:
    return _fmt(value_m * 1e3, digits)


def _yes_no(value: bool) -> str:
    return "yes" if value else "no"


def _fmt_param_value(value: object) -> str:
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


def _header_html(header: HeaderInfo) -> str:
    if header.changed_params:
        items = "".join(
            f"<li><code>{html.escape(name)}</code> = {html.escape(_fmt_param_value(value))} "
            f"(default {html.escape(_fmt_param_value(default))})</li>"
            for name, value, default in header.changed_params
        )
        changed_html = f"<p>Parameters that differ from the defaults:</p><ul>{items}</ul>"
    else:
        changed_html = "<p>All parameters are at their default values.</p>"

    return (
        f"<h1>{html.escape(header.sequence_name)} &mdash; review report</h1>"
        f'<div class="meta">'
        f"<p>Generated {html.escape(header.generated_at)} with pypulseq "
        f"{html.escape(header.pypulseq_version)}.</p>"
        f"{changed_html}"
        f"</div>"
    )


def _protocol_html(protocol: ProtocolInfo) -> str:
    rows = [
        (
            "Matrix (readout x phase x partition)",
            f"{protocol.readout_voxels} x {protocol.phase_voxels} x {protocol.partition_voxels}",
        ),
        ("Readout field of view (mm)", _fmt_mm(protocol.readout_fov_m, 2)),
        ("Phase field of view (mm)", _fmt_mm(protocol.phase_fov_m, 2)),
        ("Partition field of view (mm)", _fmt_mm(protocol.partition_fov_m, 2)),
        ("Readout voxel size (mm)", _fmt_mm(protocol.readout_voxel_m)),
        ("Phase voxel size (mm)", _fmt_mm(protocol.phase_voxel_m)),
        ("Partition voxel size (mm)", _fmt_mm(protocol.partition_voxel_m)),
        ("Flip angle (deg)", _fmt(protocol.flip_angle_deg, 1)),
        ("TR (ms)", _fmt_ms(protocol.tr_s)),
        ("Echoes per TR", protocol.echoes_per_tr),
        ("Total echo times", protocol.num_tes),
        ("Number of files", protocol.num_files),
    ]
    return f"<h3>Protocol</h3>{_kv_table(rows)}"


def _readout_html(readout: ReadoutInfo) -> str:
    kx_zero = (
        "n/a (no readout has a zero crossing)"
        if readout.kx_zero_sample is None
        else _fmt(readout.kx_zero_sample, 3)
    )
    rows = [
        ("Nominal bandwidth (Hz/pixel)", _fmt(readout.nominal_hz_per_pixel, 2)),
        ("Real dwell time (us)", _fmt_us(readout.dwell_s)),
        ("Real bandwidth (Hz/pixel)", _fmt(readout.real_hz_per_pixel, 3)),
        ("ADC samples", readout.num_samples),
        ("Oversampling factor", _fmt(readout.oversampling_factor, 3)),
        ("Readout gradient amplitude (Hz/m)", _fmt(readout.gradient_amplitude_hz_per_m, 1)),
        ("Readout gradient flat-top duration (us)", _fmt_us(readout.flat_top_duration_s)),
        ("ADC duration (us)", _fmt_us(readout.adc_duration_s)),
        (
            "ADC start margin into flat top (us, + = inside)",
            _fmt_signed_us(readout.adc_start_margin_s),
        ),
        (
            "ADC end margin into flat top (us, + = inside)",
            _fmt_signed_us(readout.adc_end_margin_s),
        ),
        ("ADC inside the readout flat top", _yes_no(readout.adc_inside_flat_top)),
        ("k-space step x 2 x readout FOV (1 when exact)", _fmt(readout.k_step_times_two_fov, 6)),
        ("Sample where kx crosses zero (first such readout)", kx_zero),
    ]
    return f"<h3>Readout</h3>{_kv_table(rows)}"


def _echoes_html(echoes: EchoInfo) -> str:
    rows = []
    for i, (eco, te_ms) in enumerate(zip(echoes.eco_values, echoes.te_ms, strict=True)):
        spacing = _fmt(echoes.spacing_ms[i], 3) if i < len(echoes.spacing_ms) else "—"
        rows.append([eco, _fmt(te_ms, 3), spacing])
    table = _table(["ECO", "TE (ms)", "Spacing to next ECO (ms)"], rows, frozenset({0, 1, 2}))
    return f"<h3>Echo times</h3>{table}"


def _timing_html(timing: TimingInfo) -> str:
    summary_rows = [
        ("TR from the parameters (ms)", _fmt_ms(timing.tr_nominal_s)),
        (
            "Measured TR, min .. max (ms)",
            f"{_fmt_ms(timing.tr_measured_min_s)} .. {_fmt_ms(timing.tr_measured_max_s)}",
        ),
        ("Total duration (s)", _fmt(timing.total_duration_s, 3)),
        ("Number of TRs", f"{timing.num_trs:,}"),
        ("Number of readouts", f"{timing.num_readouts:,}"),
    ]
    file_rows = [[i, _fmt(duration_s, 3)] for i, duration_s in enumerate(timing.file_durations_s)]
    file_table = _table(["File", "Duration (s)"], file_rows, frozenset({0, 1}))
    return f"<h3>Timing</h3>{_kv_table(summary_rows)}{file_table}"


def _fmt_moments(values: tuple[float, ...]) -> str:
    return ", ".join(_fmt(v, 3) for v in values)


def _spoiling_html(spoiling: SpoilingInfo) -> str:
    rows = [
        ("Readout (x) end-of-TR moment (1/m)", _fmt_moments(spoiling.readout_end_moments_per_m)),
        ("Phase (y) end-of-TR moment (1/m)", _fmt_moments(spoiling.phase_end_moments_per_m)),
        (
            "Partition (z) end-of-TR moment (1/m)",
            _fmt_moments(spoiling.partition_end_moments_per_m),
        ),
        ("RF spoiling increment (deg)", _fmt(spoiling.rf_spoiling_inc_deg, 1)),
    ]
    note = (
        '<p class="note">Values on one axis that differ by more than '
        f"{_MOMENT_CLUSTER_TOL_PER_M:g} 1/m are listed separately: a TR type can end at a "
        "different moment than another.</p>"
    )
    return f"<h3>Spoiling</h3>{_kv_table(rows)}{note}"


def _checks_html(checks: ChecksInfo) -> str:
    timing_rows = []
    for i, (ok, num_errors) in enumerate(
        zip(checks.file_timing_ok, checks.file_timing_num_errors, strict=True)
    ):
        result = "pass" if ok else f"{num_errors} error(s)"
        timing_rows.append([i, result])
    timing_table = _table(["File", "check_timing()"], timing_rows, frozenset({0}))

    quick_rows = [
        [
            "Every readout's ky, kz match its LIN, PAR labels",
            _yes_no(checks.ky_matches_lin and checks.kz_matches_par),
        ],
        ["Every (LIN, PAR, ECO, REV) key is unique", _yes_no(checks.keys_unique)],
        ["Every ADC is inside its readout's flat top", _yes_no(checks.adc_inside_flat_top_all)],
    ]
    quick_table = _table(["Check", "Result"], quick_rows, frozenset())

    note = (
        '<p class="note">Tolerances: one thousandth of a k-space step '
        "(<code>1e-3 / phase_fov_m</code> for ky, <code>1e-3 / partition_fov_m</code> for kz) "
        "for the LIN/PAR check, and 1e-9 s for the flat-top check &mdash; the same "
        "tolerances the test suite uses.</p>"
    )
    return f"<h3>Checks</h3>{timing_table}{quick_table}{note}"


# --- Echo and polarity map (SVG chart) ---------------------------------------------

# viewBox and plot-area geometry (SVG user units). The plot area leaves room on the
# left and bottom for axis ticks and labels, and below the plot for a two-column,
# two-row legend (one entry per TR type).
_CHART_W = 860.0
_CHART_H = 400.0
_PLOT_L = 64.0
_PLOT_R = 840.0
_PLOT_T = 16.0
_PLOT_B = 250.0
_LEGEND_TOP = _PLOT_B + 60.0
_LEGEND_ROW_H = 26.0
_LEGEND_COL_W = 400.0

_N_X_TICKS = 6
_N_Y_TICKS = 5

# One color per TE shift; the starting polarity is shown by dash pattern (solid for
# positive, dashed for negative) and by marker fill (filled for positive, open for
# negative), so the two TR types of a TE shift are still distinguishable in black
# and white.
_TE_SHIFT_COLORS = {0: "#2b6cb0", 1: "#c1440e"}
_DEFAULT_TRACE_COLOR = "#666666"


def _lerp(value: float, lo: float, hi: float, out_lo: float, out_hi: float) -> float:
    if hi == lo:
        return (out_lo + out_hi) / 2.0
    return out_lo + (value - lo) / (hi - lo) * (out_hi - out_lo)


def _padded_range(lo: float, hi: float, pad_frac: float = 0.08) -> tuple[float, float]:
    """Return (lo, hi) padded by `pad_frac` of the span, so nothing is drawn exactly
    on the plot border."""
    if hi <= lo:
        span = max(abs(lo), abs(hi), 1.0)
        return lo - span * pad_frac, hi + span * pad_frac
    pad = (hi - lo) * pad_frac
    return lo - pad, hi + pad


def _tick_values(lo: float, hi: float, n: int) -> list[float]:
    if n <= 1 or hi <= lo:
        return [lo]
    return [lo + (hi - lo) * i / (n - 1) for i in range(n)]


def _nice_step(span: float, target_ticks: int) -> float:
    """A round step (1, 2 or 5 times a power of ten) that divides `span` into about
    `target_ticks` steps."""
    if span <= 0.0:
        return 1.0
    raw_step = span / max(target_ticks - 1, 1)
    magnitude = 10.0 ** math.floor(math.log10(raw_step))
    residual = raw_step / magnitude
    if residual <= 1.0:
        nice = 1.0
    elif residual <= 2.0:
        nice = 2.0
    elif residual <= 5.0:
        nice = 5.0
    else:
        nice = 10.0
    return nice * magnitude


def _nice_ticks(
    lo: float, hi: float, target_ticks: int, *, include_zero: bool = False
) -> list[float]:
    """Round tick values (a 1, 2 or 5 times a power of ten step) that cover at least
    [lo, hi], and 0 if `include_zero` (0 is a multiple of any step, so once the
    covered range is widened to include it, one of the ticks lands exactly on it)."""
    if hi <= lo:
        return [lo]
    step = _nice_step(hi - lo, target_ticks)
    start = math.floor(lo / step) * step
    end = math.ceil(hi / step) * step
    if include_zero:
        start = min(start, 0.0)
        end = max(end, 0.0)
    count = max(round((end - start) / step), 1)
    return [start + i * step for i in range(count + 1)]


def _tick_label_digits(step: float) -> int:
    """Decimal digits to format a tick label with, given the tick step: 0 once the
    step is 1 or more, otherwise enough digits to show the step itself."""
    if step <= 0.0 or step >= 1.0:
        return 0
    return max(0, -math.floor(math.log10(step)))


def _svg_num(x: float) -> str:
    return f"{x:.2f}"


def _polarity_symbol(value: int) -> str:
    return "+" if value > 0 else "-"


def _echo_polarity_svg(chart: EchoPolarityChart) -> str:
    """Render the kx-vs-time chart: one trace per TR type, with echo markers, ADC
    windows drawn as a thicker part of the trace, and the readout flat top drawn as
    a light band behind the traces."""
    traces = chart.traces
    all_t = [t for trace in traces for t in trace.curve_t_ms]
    all_kx = [k for trace in traces for k in trace.curve_kx_per_m]
    t_lo, t_hi = _padded_range(min(all_t), max(all_t))
    # Round ticks (a 1, 2 or 5 times a power of ten step), always including kx = 0
    # since every echo marker sits on it; the axis domain widens to cover them.
    kx_ticks = _nice_ticks(min(all_kx), max(all_kx), _N_Y_TICKS, include_zero=True)
    kx_lo, kx_hi = kx_ticks[0], kx_ticks[-1]

    def x_of(t_ms: float) -> float:
        return _lerp(t_ms, t_lo, t_hi, _PLOT_L, _PLOT_R)

    def y_of(kx: float) -> float:
        return _lerp(kx, kx_lo, kx_hi, _PLOT_B, _PLOT_T)

    parts: list[str] = []

    # Flat-top bands, one per (TE shift, lobe). The two TR types of one TE shift play
    # their readout gradient at the same time regardless of polarity, so their flat
    # tops coincide; draw each distinct band only once.
    seen_bands: set[tuple[int, float, float]] = set()
    for trace in traces:
        color = _TE_SHIFT_COLORS.get(trace.te_shift, _DEFAULT_TRACE_COLOR)
        for start_ms, end_ms in trace.flat_windows_ms:
            key = (trace.te_shift, round(start_ms, 4), round(end_ms, 4))
            if key in seen_bands:
                continue
            seen_bands.add(key)
            x0, x1 = x_of(start_ms), x_of(end_ms)
            parts.append(
                f'<rect x="{_svg_num(x0)}" y="{_svg_num(_PLOT_T)}" '
                f'width="{_svg_num(x1 - x0)}" height="{_svg_num(_PLOT_B - _PLOT_T)}" '
                f'fill="{color}" fill-opacity="0.10" stroke="none"/>'
            )

    # Zero-kx reference line, since every echo marker sits on it.
    if kx_lo < 0.0 < kx_hi:
        y0 = y_of(0.0)
        parts.append(
            f'<line x1="{_svg_num(_PLOT_L)}" y1="{_svg_num(y0)}" '
            f'x2="{_svg_num(_PLOT_R)}" y2="{_svg_num(y0)}" '
            'stroke="#999999" stroke-width="1" stroke-dasharray="3,3"/>'
        )

    # Axis lines.
    parts.append(
        f'<line x1="{_svg_num(_PLOT_L)}" y1="{_svg_num(_PLOT_T)}" '
        f'x2="{_svg_num(_PLOT_L)}" y2="{_svg_num(_PLOT_B)}" stroke="#333333" stroke-width="1"/>'
    )
    parts.append(
        f'<line x1="{_svg_num(_PLOT_L)}" y1="{_svg_num(_PLOT_B)}" '
        f'x2="{_svg_num(_PLOT_R)}" y2="{_svg_num(_PLOT_B)}" stroke="#333333" stroke-width="1"/>'
    )

    # X (time) axis ticks and label.
    for t in _tick_values(t_lo, t_hi, _N_X_TICKS):
        x = x_of(t)
        parts.append(
            f'<line x1="{_svg_num(x)}" y1="{_svg_num(_PLOT_B)}" '
            f'x2="{_svg_num(x)}" y2="{_svg_num(_PLOT_B + 5)}" stroke="#333333" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{_svg_num(x)}" y="{_svg_num(_PLOT_B + 18)}" '
            'font-size="11" text-anchor="middle" fill="#333333">'
            f"{html.escape(f'{t:.2f}')}</text>"
        )
    parts.append(
        f'<text x="{_svg_num((_PLOT_L + _PLOT_R) / 2)}" y="{_svg_num(_PLOT_B + 36)}" '
        'font-size="12" text-anchor="middle" fill="#333333">'
        "Time since excitation centre (ms)</text>"
    )

    # Y (kx) axis ticks and label.
    kx_digits = _tick_label_digits(kx_ticks[1] - kx_ticks[0]) if len(kx_ticks) > 1 else 0
    for kx in kx_ticks:
        y = y_of(kx)
        parts.append(
            f'<line x1="{_svg_num(_PLOT_L - 5)}" y1="{_svg_num(y)}" '
            f'x2="{_svg_num(_PLOT_L)}" y2="{_svg_num(y)}" stroke="#333333" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{_svg_num(_PLOT_L - 8)}" y="{_svg_num(y + 3)}" '
            'font-size="11" text-anchor="end" fill="#333333">'
            f"{html.escape(f'{kx:.{kx_digits}f}')}</text>"
        )
    y_mid = (_PLOT_T + _PLOT_B) / 2
    parts.append(
        f'<text x="14" y="{_svg_num(y_mid)}" font-size="12" fill="#333333" text-anchor="middle" '
        f'transform="rotate(-90 14 {_svg_num(y_mid)})">kx (1/m)</text>'
    )

    # Traces: the full curve, the ADC windows drawn thicker on top of it, and a
    # marker at each echo (kx == 0), filled for a TR that starts positive and open
    # for one that starts negative.
    for trace in traces:
        color = _TE_SHIFT_COLORS.get(trace.te_shift, _DEFAULT_TRACE_COLOR)
        dash = "" if trace.start_polarity > 0 else ' stroke-dasharray="7,4"'
        points = " ".join(
            f"{_svg_num(x_of(t))},{_svg_num(y_of(k))}"
            for t, k in zip(trace.curve_t_ms, trace.curve_kx_per_m, strict=True)
        )
        parts.append(
            f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="1.6"{dash}/>'
        )
        for segment in trace.adc_segments:
            seg_points = " ".join(f"{_svg_num(x_of(t))},{_svg_num(y_of(k))}" for t, k in segment)
            parts.append(
                f'<polyline points="{seg_points}" fill="none" stroke="{color}" '
                'stroke-width="4.5" stroke-linecap="round"/>'
            )
        marker_fill = color if trace.start_polarity > 0 else "#ffffff"
        for t_ms in trace.echo_t_ms:
            parts.append(
                f'<circle cx="{_svg_num(x_of(t_ms))}" cy="{_svg_num(y_of(0.0))}" r="4" '
                f'fill="{marker_fill}" stroke="{color}" stroke-width="1.5"/>'
            )

    # Legend: a two-column, two-row grid below the axis label, one entry per trace.
    for i, trace in enumerate(traces):
        col, row = i % 2, i // 2
        lx = _PLOT_L + col * _LEGEND_COL_W
        ly = _LEGEND_TOP + row * _LEGEND_ROW_H
        color = _TE_SHIFT_COLORS.get(trace.te_shift, _DEFAULT_TRACE_COLOR)
        dash = "" if trace.start_polarity > 0 else ' stroke-dasharray="7,4"'
        parts.append(
            f'<line x1="{_svg_num(lx)}" y1="{_svg_num(ly)}" x2="{_svg_num(lx + 30)}" '
            f'y2="{_svg_num(ly)}" stroke="{color}" stroke-width="2.2"{dash}/>'
        )
        parts.append(
            f'<text x="{_svg_num(lx + 38)}" y="{_svg_num(ly + 4)}" font-size="12" fill="#333333">'
            f"{html.escape(trace.label)}</text>"
        )

    body = "".join(parts)
    # No xmlns: this <svg> is inline in an HTML5 document, where it needs none, and
    # the HTML5 SVG namespace URI would otherwise be the only "http://" in the page.
    return (
        f'<svg viewBox="0 0 {_svg_num(_CHART_W)} {_svg_num(_CHART_H)}" role="img" '
        'aria-label="k-space position on the readout axis against time since the '
        "excitation centre, for the four TR types that acquire the first phase and "
        'partition line">' + body + "</svg>"
    )


# --- Readout edge zoom (SVG chart) -------------------------------------------------

# Two panels side by side, each about 430 px wide (per spec), with a gap between them
# for the right panel's own y-axis labels.
_ZOOM_W = 900.0
_ZOOM_H = 250.0
_ZOOM_PANEL_W = 430.0
_ZOOM_PANEL_GAP = _ZOOM_W - 2.0 * _ZOOM_PANEL_W
_ZOOM_HALF_WINDOW_US = 100.0
_ZOOM_X_TICKS_US = (-100.0, -50.0, 0.0, 50.0, 100.0)
_ZOOM_N_Y_TICKS = 4

_ZOOM_PLOT_L_OFFSET = 52.0
_ZOOM_PLOT_R_OFFSET = 12.0
_ZOOM_TITLE_Y = 12.0
_ZOOM_GAP_LABEL_Y = 27.0
_ZOOM_ADC_STRIP_TOP = 34.0
_ZOOM_ADC_STRIP_H = 13.0
_ZOOM_PLOT_T = 56.0
_ZOOM_PLOT_B = 194.0
_ZOOM_TICK_LABEL_Y = _ZOOM_PLOT_B + 15.0
_ZOOM_AXIS_TITLE_Y = _ZOOM_PLOT_B + 32.0


def _trap_amplitude_at(
    amplitude: float, delay: float, rise: float, flat: float, fall: float, t: float
) -> float:
    """The trapezoid's own amplitude at time t (s, relative to block start): a linear
    ramp up over `rise`, `amplitude` over `flat`, a linear ramp down over `fall`, and
    0 outside [delay, delay + rise + flat + fall]."""
    u = t - delay
    if u <= 0.0 or u >= rise + flat + fall:
        return 0.0
    if u < rise:
        return amplitude * (u / rise) if rise > 0.0 else amplitude
    u -= rise
    if u < flat:
        return amplitude
    u -= flat
    return amplitude * (1.0 - u / fall) if fall > 0.0 else amplitude


def _zoom_panel_svg(
    panel_x0: float,
    title: str,
    gap_label: str,
    center_s: float,
    zoom: ReadoutEdgeZoom,
    x_axis_title: str,
    color: str,
) -> str:
    """Render one zoom panel: the readout gradient amplitude near `center_s` (s,
    relative to the readout block start -- one of the two flat-top edges), the flat
    top as a light band, and the ADC window as a strip at the top with its edges
    marked, over a window of +-`_ZOOM_HALF_WINDOW_US` us around `center_s`."""
    half_s = _ZOOM_HALF_WINDOW_US * 1e-6
    lo_s, hi_s = center_s - half_s, center_s + half_s

    plot_l = panel_x0 + _ZOOM_PLOT_L_OFFSET
    plot_r = panel_x0 + _ZOOM_PANEL_W - _ZOOM_PLOT_R_OFFSET

    def x_of(t_s: float) -> float:
        return _lerp(
            (t_s - center_s) * 1e6, -_ZOOM_HALF_WINDOW_US, _ZOOM_HALF_WINDOW_US, plot_l, plot_r
        )

    trap = _Trap(
        amplitude=zoom.gx_amplitude_hz_per_m,
        delay=zoom.gx_delay_s,
        rise=zoom.gx_rise_s,
        flat=zoom.gx_flat_s,
        fall=zoom.gx_fall_s,
        end=zoom.gx_delay_s + zoom.gx_rise_s + zoom.gx_flat_s + zoom.gx_fall_s,
        area=0.0,  # unused by _trap_amplitude_at / _trap_breakpoints
    )
    edges = sorted({lo_s, hi_s, *_trap_breakpoints(trap, lo_s, hi_s)})
    curve = [
        (e, _trap_amplitude_at(trap.amplitude, trap.delay, trap.rise, trap.flat, trap.fall, e))
        for e in edges
    ]
    amp_ticks = _nice_ticks(
        min(a for _t, a in curve) - 1e-9,
        max(a for _t, a in curve) + 1e-9,
        _ZOOM_N_Y_TICKS,
        include_zero=True,
    )
    amp_lo, amp_hi = amp_ticks[0], amp_ticks[-1]

    def y_of(amp: float) -> float:
        return _lerp(amp, amp_lo, amp_hi, _ZOOM_PLOT_B, _ZOOM_PLOT_T)

    parts: list[str] = []

    parts.append(
        f'<text x="{_svg_num(panel_x0 + _ZOOM_PANEL_W / 2)}" y="{_svg_num(_ZOOM_TITLE_Y)}" '
        'font-size="12" text-anchor="middle" fill="#333333">'
        f"{html.escape(title)}</text>"
    )
    parts.append(
        f'<text x="{_svg_num(panel_x0 + _ZOOM_PANEL_W / 2)}" y="{_svg_num(_ZOOM_GAP_LABEL_Y)}" '
        'font-size="11" text-anchor="middle" fill="#333333">'
        f"{html.escape(gap_label)}</text>"
    )

    # Flat-top band: the same light shading the main chart uses, clipped to the window.
    flat_lo_s = max(zoom.gx_flat_start_s, lo_s)
    flat_hi_s = min(zoom.gx_flat_end_s, hi_s)
    if flat_hi_s > flat_lo_s:
        bx0, bx1 = x_of(flat_lo_s), x_of(flat_hi_s)
        parts.append(
            f'<rect x="{_svg_num(bx0)}" y="{_svg_num(_ZOOM_PLOT_T)}" '
            f'width="{_svg_num(bx1 - bx0)}" height="{_svg_num(_ZOOM_PLOT_B - _ZOOM_PLOT_T)}" '
            f'fill="{color}" fill-opacity="0.10" stroke="none"/>'
        )

    # ADC window: an outlined strip across the panel, filled in where the ADC is on,
    # with a dashed tick at each ADC edge that falls inside this window.
    parts.append(
        f'<rect x="{_svg_num(plot_l)}" y="{_svg_num(_ZOOM_ADC_STRIP_TOP)}" '
        f'width="{_svg_num(plot_r - plot_l)}" height="{_svg_num(_ZOOM_ADC_STRIP_H)}" '
        'fill="none" stroke="#cccccc" stroke-width="1"/>'
    )
    adc_lo_s = max(zoom.adc_start_s, lo_s)
    adc_hi_s = min(zoom.adc_end_s, hi_s)
    if adc_hi_s > adc_lo_s:
        ax0, ax1 = x_of(adc_lo_s), x_of(adc_hi_s)
        parts.append(
            f'<rect x="{_svg_num(ax0)}" y="{_svg_num(_ZOOM_ADC_STRIP_TOP)}" '
            f'width="{_svg_num(ax1 - ax0)}" height="{_svg_num(_ZOOM_ADC_STRIP_H)}" '
            f'fill="{color}" fill-opacity="0.6" stroke="none"/>'
        )
    for edge_s in (zoom.adc_start_s, zoom.adc_end_s):
        if lo_s <= edge_s <= hi_s:
            ex = x_of(edge_s)
            parts.append(
                f'<line x1="{_svg_num(ex)}" y1="{_svg_num(_ZOOM_ADC_STRIP_TOP)}" '
                f'x2="{_svg_num(ex)}" y2="{_svg_num(_ZOOM_PLOT_B)}" '
                f'stroke="{color}" stroke-width="1.2" stroke-dasharray="2,2"/>'
            )

    # The flat-top edge itself: t = 0 on this panel's local axis.
    x_zero = x_of(center_s)
    parts.append(
        f'<line x1="{_svg_num(x_zero)}" y1="{_svg_num(_ZOOM_PLOT_T)}" '
        f'x2="{_svg_num(x_zero)}" y2="{_svg_num(_ZOOM_PLOT_B)}" '
        'stroke="#999999" stroke-width="1" stroke-dasharray="3,3"/>'
    )

    # Axis lines.
    parts.append(
        f'<line x1="{_svg_num(plot_l)}" y1="{_svg_num(_ZOOM_PLOT_T)}" '
        f'x2="{_svg_num(plot_l)}" y2="{_svg_num(_ZOOM_PLOT_B)}" stroke="#333333" stroke-width="1"/>'
    )
    parts.append(
        f'<line x1="{_svg_num(plot_l)}" y1="{_svg_num(_ZOOM_PLOT_B)}" '
        f'x2="{_svg_num(plot_r)}" y2="{_svg_num(_ZOOM_PLOT_B)}" stroke="#333333" stroke-width="1"/>'
    )

    for t_us in _ZOOM_X_TICKS_US:
        x = _lerp(t_us, -_ZOOM_HALF_WINDOW_US, _ZOOM_HALF_WINDOW_US, plot_l, plot_r)
        parts.append(
            f'<line x1="{_svg_num(x)}" y1="{_svg_num(_ZOOM_PLOT_B)}" '
            f'x2="{_svg_num(x)}" y2="{_svg_num(_ZOOM_PLOT_B + 4)}" stroke="#333333" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{_svg_num(x)}" y="{_svg_num(_ZOOM_TICK_LABEL_Y)}" '
            'font-size="10" text-anchor="middle" fill="#333333">'
            f"{html.escape(f'{t_us:.0f}')}</text>"
        )
    parts.append(
        f'<text x="{_svg_num((plot_l + plot_r) / 2)}" y="{_svg_num(_ZOOM_AXIS_TITLE_Y)}" '
        'font-size="10" text-anchor="middle" fill="#333333">'
        f"{html.escape(x_axis_title)}</text>"
    )

    amp_digits = _tick_label_digits(amp_ticks[1] - amp_ticks[0]) if len(amp_ticks) > 1 else 0
    for amp in amp_ticks:
        y = y_of(amp)
        parts.append(
            f'<line x1="{_svg_num(plot_l - 4)}" y1="{_svg_num(y)}" '
            f'x2="{_svg_num(plot_l)}" y2="{_svg_num(y)}" stroke="#333333" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{_svg_num(plot_l - 6)}" y="{_svg_num(y + 3)}" '
            'font-size="9" text-anchor="end" fill="#333333">'
            f"{html.escape(f'{amp:,.{amp_digits}f}')}</text>"
        )
    y_mid = (_ZOOM_PLOT_T + _ZOOM_PLOT_B) / 2
    parts.append(
        f'<text x="{_svg_num(panel_x0 + 12)}" y="{_svg_num(y_mid)}" font-size="10" '
        'fill="#333333" text-anchor="middle" '
        f'transform="rotate(-90 {_svg_num(panel_x0 + 12)} {_svg_num(y_mid)})">'
        "Readout gradient (Hz/m)</text>"
    )

    # The amplitude curve, on top of everything else.
    points = " ".join(f"{_svg_num(x_of(t))},{_svg_num(y_of(a))}" for t, a in curve)
    parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="1.8"/>')

    return "".join(parts)


def _echo_polarity_edge_zoom_svg(zoom: ReadoutEdgeZoom) -> str:
    """Render the "Readout edge (zoom)" chart: two +-100 us panels around the start
    and the end of the first readout's flat top (the first readout of the first TR
    type), where the ADC window and the flat top are close enough in duration that
    the main chart cannot show the difference between them."""
    color = _TE_SHIFT_COLORS.get(0, _DEFAULT_TRACE_COLOR)
    panel2_x0 = _ZOOM_PANEL_W + _ZOOM_PANEL_GAP

    start_gap_label = f"ADC start {_fmt_signed_us(zoom.start_margin_s)} us (+ = inside)"
    end_gap_label = f"ADC end {_fmt_signed_us(zoom.end_margin_s)} us (+ = inside)"

    body = _zoom_panel_svg(
        0.0,
        "First readout, flat top start",
        start_gap_label,
        zoom.gx_flat_start_s,
        zoom,
        "Time from flat-top start (us)",
        color,
    ) + _zoom_panel_svg(
        panel2_x0,
        "First readout, flat top end",
        end_gap_label,
        zoom.gx_flat_end_s,
        zoom,
        "Time from flat-top end (us)",
        color,
    )
    # No xmlns: see _echo_polarity_svg.
    return (
        f'<svg viewBox="0 0 {_svg_num(_ZOOM_W)} {_svg_num(_ZOOM_H)}" role="img" '
        'aria-label="A zoomed view of the first readout gradient near the start and '
        "end of its flat top, with the ADC window and the gap between its edges and "
        'the flat top">' + body + "</svg>"
    )


def _echo_polarity_table_html(chart: EchoPolarityChart) -> str:
    headers = [
        "ECO",
        "TE (ms)",
        "TE shift",
        "Readout lobe",
        "Polarity (starts +)",
        "REV (starts +)",
        "Polarity (starts -)",
        "REV (starts -)",
    ]
    rows = [
        [
            row.eco,
            _fmt(row.te_ms, 3),
            row.te_shift,
            row.lobe,
            _polarity_symbol(row.pos_start_polarity),
            row.pos_start_rev,
            _polarity_symbol(row.neg_start_polarity),
            row.neg_start_rev,
        ]
        for row in chart.rows
    ]
    return _table(headers, rows, frozenset(range(len(headers))))


def _echo_polarity_html(chart: EchoPolarityChart) -> str:
    note = (
        '<p class="note">Each trace is one of the four TR types that acquire the '
        "first phase and partition line: two TE shifts, each played with the "
        "readout gradient starting positive or starting negative. A dot marks each "
        "echo (kx = 0); the thick part of a trace is its ADC window; the shaded band "
        "behind the traces is the readout gradient's flat top, one band per TE shift. "
        "Compare the thick segment to the band behind it to see whether the ADC "
        "window sits inside the flat top or runs past its ends.</p>"
    )
    zoom_note = (
        '<p class="note">At the scale of the chart above, the ADC window and the '
        "readout flat top differ by only a few microseconds out of tens of "
        "milliseconds, too little to see. These two panels zoom in on the first "
        "readout of the first TR type, +/-100 us around where its flat top starts "
        "and ends: the line is the readout gradient itself, the shaded band is the "
        "flat top, and the strip at the top is the ADC window, with its edge marked "
        "where it falls in view. The labelled gap is the ADC edge minus the flat-top "
        "edge (start) or the flat-top edge minus the ADC edge (end), in microseconds; "
        "positive means the ADC is inside the flat top, matching the "
        '"+ = inside" convention in the Acquisition summary card.</p>'
    )
    return (
        "<h3>k-space vs time</h3>"
        f"{_echo_polarity_svg(chart)}"
        "<h3>Readout edge (zoom)</h3>"
        f"{_echo_polarity_edge_zoom_svg(chart.edge_zoom)}"
        f"{zoom_note}"
        "<h3>Echo times and polarity</h3>"
        f"{_echo_polarity_table_html(chart)}"
        f"{note}"
    )


def render_html(data: ReportData) -> str:
    """Render `data` as one self-contained HTML page."""
    title = html.escape(f"{data.header.sequence_name} review report")
    body = (
        f"{_header_html(data.header)}"
        '<div class="card">'
        "<h2>Acquisition summary</h2>"
        f"{_protocol_html(data.protocol)}"
        f"{_readout_html(data.readout)}"
        f"{_echoes_html(data.echoes)}"
        f"{_timing_html(data.timing)}"
        f"{_spoiling_html(data.spoiling)}"
        f"{_checks_html(data.checks)}"
        "</div>"
        '<div class="card">'
        "<h2>Echo and polarity map</h2>"
        f"{_echo_polarity_html(data.echo_polarity)}"
        "</div>"
    )
    return (
        "<!DOCTYPE html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f"<title>{title}</title>\n"
        f"<style>{_CSS}</style>\n"
        "</head>\n"
        f"<body>\n{body}\n</body>\n"
        "</html>\n"
    )


def main(argv: list[str] | None = None) -> int:
    """Build the sequence, write and read back its files, analyse them, and write
    one self-contained HTML review report. Prints the written path and returns 0."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output",
        nargs="?",
        default="ex-vivo-gre-report.html",
        help="path for the HTML report (default: %(default)s)",
    )
    for name, field_type in _OVERRIDE_TYPES.items():
        parser.add_argument(
            f"--{name.replace('_', '-')}",
            dest=name,
            type=field_type,
            default=None,
            help=f"override GreParams.{name} (default: {getattr(DEFAULT_PARAMS, name)})",
        )
    args = parser.parse_args(argv)

    overrides = {
        name: getattr(args, name) for name in _OVERRIDE_TYPES if getattr(args, name) is not None
    }
    params = dataclasses.replace(DEFAULT_PARAMS, **overrides)

    data = build_report_data(params)
    page = render_html(data)

    out_path = Path(args.output)
    out_path.write_text(page, encoding="utf-8")
    print(str(out_path))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
