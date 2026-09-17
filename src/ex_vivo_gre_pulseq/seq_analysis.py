"""Analyze the readouts and TRs of a segmented acquisition (one pp.Sequence per .seq file).

`analyze` reports, for every ADC readout and every TR, the k-space position, timing, phases
and labels. The module only reads the input sequences.

Conventions:

- Each file starts at t = 0. Block start times are cumulative sums of `seq.block_durations`
  in block order.
- Every RF event is an excitation and starts a new TR. The excitation centre is
  block start + rf.delay + calc_rf_center(rf)[0].
- The k-space position on each axis is the time integral of the gradient amplitude (Hz/m)
  from the excitation centre. Gradient area in the RF block before the centre is ignored.
- ADC sample n is at block start + adc.delay + (n + 0.5) * dwell.
- Only trapezoid gradients are supported. Moments are closed-form integrals, not sums over
  a time grid.
"""

import collections.abc
import math
import types
from collections.abc import Mapping
from dataclasses import dataclass
from typing import NamedTuple

import pypulseq as pp

__all__ = ["Acquisition", "Readout", "Tr", "analyze"]

# Absolute tolerance (s) for the ends of the readout flat top when te_s is found.
_FLAT_TOP_TOLERANCE_S = 1e-12


@dataclass(frozen=True)
class Readout:
    """One ADC event."""

    file_index: int
    block_index: int
    tr_index: int
    labels: Mapping[str, int]
    num_samples: int
    dwell_s: float
    adc_phase_rad: float
    adc_start_s: float
    adc_end_s: float
    k_first: tuple[float, float, float]
    k_last: tuple[float, float, float]
    gx_amplitude: float
    gx_duration_s: float
    gx_flat_start_s: float
    gx_flat_end_s: float
    te_s: float | None
    kx_zero_sample: float | None


@dataclass(frozen=True)
class Tr:
    """One TR: from an RF block to the next RF block in the same file, or to the end of it."""

    file_index: int
    tr_index: int
    start_s: float
    duration_s: float
    rf_phase_rad: float
    end_moment: tuple[float, float, float]
    readout_indices: tuple[int, ...]


@dataclass(frozen=True)
class Acquisition:
    """All readouts and TRs of all files, and the label names that each file uses."""

    readouts: tuple[Readout, ...]
    trs: tuple[Tr, ...]
    label_names: tuple[frozenset[str], ...]


class _Trap(NamedTuple):
    """Trapezoid timing (s, relative to block start) and amplitude (Hz/m)."""

    amplitude: float
    delay: float
    rise: float
    flat: float
    fall: float
    end: float
    area: float


class _Adc(NamedTuple):
    num_samples: int
    dwell: float
    delay: float
    phase: float


class _Block(NamedTuple):
    """The data of one block that the analysis uses. It does not depend on block duration."""

    rf_centre: float | None  # rf.delay + calc_rf_center(rf)[0], relative to block start
    rf_phase: float
    traps: tuple[_Trap | None, _Trap | None, _Trap | None]
    adc: _Adc | None
    labels: tuple[tuple[bool, str, int], ...]  # (is_increment, name, value), in block order


def _trap_from_event(grad, block_index: int) -> _Trap | None:
    if grad is None:
        return None
    if grad.type != "trap":
        raise NotImplementedError(
            f"block {block_index}: gradient on axis {grad.channel!r} has type {grad.type!r}; "
            "only trapezoids ('trap') are supported"
        )
    amplitude = float(grad.amplitude)
    delay = float(grad.delay)
    rise = float(grad.rise_time)
    flat = float(grad.flat_time)
    fall = float(grad.fall_time)
    return _Trap(
        amplitude=amplitude,
        delay=delay,
        rise=rise,
        flat=flat,
        fall=fall,
        end=delay + rise + flat + fall,
        area=amplitude * (0.5 * rise + flat + 0.5 * fall),
    )


def _trap_moment(trap: _Trap | None, t: float) -> float:
    """Return the integral of the trapezoid from block start to time t (s, from block start)."""
    if trap is None:
        return 0.0
    u = t - trap.delay
    if u <= 0.0:
        return 0.0
    amplitude = trap.amplitude
    if u < trap.rise:
        return amplitude * u * u / (2.0 * trap.rise)
    moment = 0.5 * amplitude * trap.rise
    u -= trap.rise
    if u < trap.flat:
        return moment + amplitude * u
    moment += amplitude * trap.flat
    u -= trap.flat
    if u < trap.fall:
        return moment + amplitude * (u - u * u / (2.0 * trap.fall))
    return moment + 0.5 * amplitude * trap.fall


def _trap_moment_to_end(trap: _Trap | None, block_duration: float) -> float:
    if trap is None:
        return 0.0
    if trap.end <= block_duration:
        return trap.area
    return _trap_moment(trap, block_duration)


def _label_value(value, block_index: int, name: str) -> int:
    as_int = int(value)
    if as_int != value:
        raise ValueError(f"block {block_index}: label {name!r} has non-integer value {value!r}")
    return as_int


def _summarize_block(seq: pp.Sequence, block_index: int) -> _Block:
    block = seq.get_block(block_index)

    rf = block.rf
    if rf is None:
        rf_centre = None
        rf_phase = 0.0
    else:
        rf_centre = float(rf.delay) + float(pp.calc_rf_center(rf)[0])
        rf_phase = float(rf.phase_offset)

    traps = (
        _trap_from_event(block.gx, block_index),
        _trap_from_event(block.gy, block_index),
        _trap_from_event(block.gz, block_index),
    )

    adc = block.adc
    if adc is not None:
        adc = _Adc(
            num_samples=int(adc.num_samples),
            dwell=float(adc.dwell),
            delay=float(adc.delay),
            phase=float(adc.phase_offset),
        )

    labels = []
    if block.label is not None:
        for label in block.label.values():
            if label.type == "labelset":
                is_increment = False
            elif label.type == "labelinc":
                is_increment = True
            else:
                raise ValueError(f"block {block_index}: unknown label type {label.type!r}")
            name = str(label.label)
            labels.append((is_increment, name, _label_value(label.value, block_index, name)))

    return _Block(
        rf_centre=rf_centre,
        rf_phase=rf_phase,
        traps=traps,
        adc=adc,
        labels=tuple(labels),
    )


def _event_key(events) -> collections.abc.Hashable:
    tolist = getattr(events, "tolist", None)
    return tuple(tolist() if tolist is not None else events)


def analyze(sequences: collections.abc.Sequence[pp.Sequence]) -> Acquisition:
    """Return the readouts and TRs of the sequences, in file order and block order.

    Raises NotImplementedError for a gradient that is not a trapezoid, and ValueError for an
    ADC before the first RF of a file.
    """
    readouts: list[Readout] = []
    trs: list[Tr] = []
    label_names: list[frozenset[str]] = []

    for file_index, seq in enumerate(sequences):
        # The get_block fields used here depend only on the block's event IDs and the event
        # libraries, so blocks with the same event IDs share one summary.
        summaries: dict[collections.abc.Hashable, _Block] = {}
        block_durations = seq.block_durations

        labels: dict[str, int] = {}
        labels_view: Mapping[str, int] | None = None
        names: set[str] = set()

        # Block start time from the start of the file, as a compensated (Neumaier) sum.
        start_sum = 0.0
        start_comp = 0.0

        in_tr = False
        tr_start = 0.0
        tr_phase = 0.0
        tr_centre = 0.0  # excitation centre relative to the RF block start
        tr_readouts: list[int] = []
        elapsed = 0.0  # from the RF block start to the current block start
        kx = ky = kz = 0.0  # moment from the excitation centre to the current block start

        for block_index, events in seq.block_events.items():
            key = _event_key(events)
            info = summaries.get(key)
            if info is None:
                info = _summarize_block(seq, block_index)
                summaries[key] = info
            duration = float(block_durations[block_index])
            gx, gy, gz = info.traps

            if info.labels:
                for is_increment, name, value in info.labels:
                    names.add(name)
                    if is_increment:
                        labels[name] = labels.get(name, 0) + value
                    else:
                        labels[name] = value
                labels_view = None

            if info.rf_centre is not None:
                if in_tr:
                    trs.append(
                        Tr(
                            file_index=file_index,
                            tr_index=len(trs),
                            start_s=tr_start,
                            duration_s=elapsed,
                            rf_phase_rad=tr_phase,
                            end_moment=(kx, ky, kz),
                            readout_indices=tuple(tr_readouts),
                        )
                    )
                in_tr = True
                tr_start = start_sum + start_comp
                tr_phase = info.rf_phase
                tr_centre = info.rf_centre
                tr_readouts = []
                elapsed = 0.0
                kx = -_trap_moment(gx, tr_centre)
                ky = -_trap_moment(gy, tr_centre)
                kz = -_trap_moment(gz, tr_centre)

            adc = info.adc
            if adc is not None:
                if not in_tr:
                    raise ValueError(
                        f"file {file_index}, block {block_index}: ADC before the first RF event"
                    )
                t_first = adc.delay + 0.5 * adc.dwell
                t_last = adc.delay + (adc.num_samples - 0.5) * adc.dwell

                te_s = None
                kx_zero_sample = None
                if gx is None:
                    gx_amplitude = 0.0
                    gx_duration = 0.0
                    flat_start = math.nan
                    flat_end = math.nan
                else:
                    gx_amplitude = gx.amplitude
                    gx_duration = gx.end
                    flat_start = gx.delay + gx.rise
                    flat_end = flat_start + gx.flat
                    if gx_amplitude != 0.0:
                        kx_flat_start = kx + _trap_moment(gx, flat_start)
                        t0 = flat_start - kx_flat_start / gx_amplitude
                        if (
                            flat_start - _FLAT_TOP_TOLERANCE_S
                            <= t0
                            <= flat_end + _FLAT_TOP_TOLERANCE_S
                        ):
                            te_s = elapsed + t0 - tr_centre
                            kx_zero_sample = (t0 - adc.delay) / adc.dwell - 0.5

                if labels_view is None:
                    labels_view = types.MappingProxyType(dict(labels))

                tr_readouts.append(len(readouts))
                readouts.append(
                    Readout(
                        file_index=file_index,
                        block_index=int(block_index),
                        tr_index=len(trs),
                        labels=labels_view,
                        num_samples=adc.num_samples,
                        dwell_s=adc.dwell,
                        adc_phase_rad=adc.phase,
                        adc_start_s=adc.delay,
                        adc_end_s=adc.delay + adc.num_samples * adc.dwell,
                        k_first=(
                            kx + _trap_moment(gx, t_first),
                            ky + _trap_moment(gy, t_first),
                            kz + _trap_moment(gz, t_first),
                        ),
                        k_last=(
                            kx + _trap_moment(gx, t_last),
                            ky + _trap_moment(gy, t_last),
                            kz + _trap_moment(gz, t_last),
                        ),
                        gx_amplitude=gx_amplitude,
                        gx_duration_s=gx_duration,
                        gx_flat_start_s=flat_start,
                        gx_flat_end_s=flat_end,
                        te_s=te_s,
                        kx_zero_sample=kx_zero_sample,
                    )
                )

            if in_tr:
                kx += _trap_moment_to_end(gx, duration)
                ky += _trap_moment_to_end(gy, duration)
                kz += _trap_moment_to_end(gz, duration)
                elapsed += duration

            total = start_sum + duration
            if abs(start_sum) >= abs(duration):
                start_comp += (start_sum - total) + duration
            else:
                start_comp += (duration - total) + start_sum
            start_sum = total

        if in_tr:
            trs.append(
                Tr(
                    file_index=file_index,
                    tr_index=len(trs),
                    start_s=tr_start,
                    duration_s=elapsed,
                    rf_phase_rad=tr_phase,
                    end_moment=(kx, ky, kz),
                    readout_indices=tuple(tr_readouts),
                )
            )
        label_names.append(frozenset(names))

    return Acquisition(readouts=tuple(readouts), trs=tuple(trs), label_names=tuple(label_names))
