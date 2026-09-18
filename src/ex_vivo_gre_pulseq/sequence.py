"""Build and write the multi-echo 3D GRE sequence as segmented Pulseq files."""

import argparse
import collections
import pathlib
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import pypulseq as pp


@dataclass(frozen=True)
class GreParams:
    """Sequence parameters and system limits."""

    # System limits (pp.Opts)
    max_grad_mt_per_m: float = 28
    max_slew_t_per_m_per_s: float = 10
    rf_ringdown_time_s: float = 20e-6
    rf_dead_time_s: float = 100e-6
    adc_dead_time_s: float = 10e-6

    flip_angle_deg: float = 20
    rf_duration_s: float = 100e-6
    tr_s: float = 0.080
    # Min resolution in meters (actual resolution may be finer than this)
    min_resolution_m: float = 0.003
    readout_fov_m: float = 0.2
    phase_fov_m: float = 0.20
    partition_fov_m: float = 0.20
    readout_bw_hzperpix: float = 80
    # Number of TEs encoded per TR (actual number of TEs is 2x this number)
    echoes_per_tr: int = 3
    # Number of files to split the sequence over
    num_segments: int = 4
    rf_spoiling_inc_deg: float = 117.0


DEFAULT_PARAMS = GreParams()

# The gradient moment on the readout axis at the end of every TR, as cycles of phase
# across one readout voxel.
SPOILER_CYCLES_PER_VOXEL = 2.5


class Encoding(NamedTuple):
    """Matrix sizes, readout bandwidth, and prewinder areas."""

    readout_num_voxels: float
    readout_bw_hz: float
    dwell_time_w_oversampling: float
    phase_num_voxels: float
    partition_num_voxels: float
    phase_gradient_areas: np.ndarray
    partition_gradient_areas: np.ndarray


class ReadoutEvents(NamedTuple):
    """Readout ADC, readout gradient, readout prewinder, and the prewinder duration."""

    adc: object
    gradient: object
    prewinder: object
    prewinder_duration: float


class TrTiming(NamedTuple):
    """Delays and echo times for one TR."""

    pc_adc_delay: float
    min_te: float
    te_spacing: float
    alt_te_delay: float
    tr_delay: float
    tr_delay_alt: float


def make_system(params: GreParams) -> pp.Opts:
    """Return the system limits."""
    return pp.Opts(
        max_grad=params.max_grad_mt_per_m,
        grad_unit="mT/m",
        max_slew=params.max_slew_t_per_m_per_s,
        slew_unit="T/m/s",
        rf_ringdown_time=params.rf_ringdown_time_s,
        rf_dead_time=params.rf_dead_time_s,
        adc_dead_time=params.adc_dead_time_s,
    )


def encoding(params: GreParams, system: pp.Opts) -> Encoding:
    """Return the matrix sizes, readout bandwidth, dwell time, and prewinder areas."""
    # The min resolution is the ceiling, but we may need more voxels to ensure an even
    # number of voxels
    readout_num_voxels = np.ceil(params.readout_fov_m / params.min_resolution_m / 2) * 2
    readout_bw_hz = params.readout_bw_hzperpix * readout_num_voxels
    dwell_time_w_oversampling = system.adc_raster_time * np.ceil(
        0.5 / readout_bw_hz / system.adc_raster_time
    )

    phase_num_voxels = np.ceil(params.phase_fov_m / params.min_resolution_m / 2) * 2

    partition_num_voxels = np.ceil(params.partition_fov_m / params.min_resolution_m / 2) * 2

    phase_gradient_areas = (np.arange(phase_num_voxels) - phase_num_voxels / 2) / params.phase_fov_m
    partition_gradient_areas = (
        np.arange(partition_num_voxels) - partition_num_voxels / 2
    ) / params.partition_fov_m

    return Encoding(
        readout_num_voxels=readout_num_voxels,
        readout_bw_hz=readout_bw_hz,
        dwell_time_w_oversampling=dwell_time_w_oversampling,
        phase_num_voxels=phase_num_voxels,
        partition_num_voxels=partition_num_voxels,
        phase_gradient_areas=phase_gradient_areas,
        partition_gradient_areas=partition_gradient_areas,
    )


def excitation_pulse(params: GreParams, system: pp.Opts):
    """Return the block excitation pulse."""
    return pp.make_block_pulse(
        flip_angle=params.flip_angle_deg * np.pi / 180,
        system=system,
        delay=system.rf_dead_time,
        duration=params.rf_duration_s,
        use="excitation",
    )


def phase_correction_adc(system: pp.Opts):
    """Return the phase-correction ADC event (not added to the sequence)."""
    return pp.make_adc(
        num_samples=150,
        dwell=system.adc_raster_time,
        delay=max(system.rf_ringdown_time, system.adc_dead_time),
        system=system,
    )


def readout_events(params: GreParams, system: pp.Opts, enc: Encoding) -> ReadoutEvents:
    """Return the readout ADC, readout gradient, readout prewinder, and prewinder duration."""
    ro_adc = pp.make_adc(
        num_samples=2 * enc.readout_num_voxels,
        delay=system.adc_dead_time,
        dwell=enc.dwell_time_w_oversampling,
        system=system,
    )

    # Size the readout from the ADC it has to cover, not from the nominal bandwidth: the
    # dwell time was rounded up to the ADC raster, so the ADC lasts a little longer than
    # the nominal readout. The flat top is the ADC duration, rounded up to the gradient
    # raster, and the amplitude moves k-space by one step of 1 / (2 * FOV) per sample.
    adc_duration = ro_adc.num_samples * ro_adc.dwell

    readout_gradient = pp.make_trapezoid(
        channel="x",
        amplitude=enc.readout_num_voxels / params.readout_fov_m / adc_duration,
        flat_time=system.grad_raster_time * np.ceil(adc_duration / system.grad_raster_time),
        system=system,
    )

    prewinder_duration = np.max(
        [
            pp.calc_duration(
                pp.make_trapezoid(channel="x", area=readout_gradient.area / 2.0, system=system)
            ),
            pp.calc_duration(
                pp.make_trapezoid(channel="y", area=enc.phase_gradient_areas[0], system=system)
            ),
            pp.calc_duration(
                pp.make_trapezoid(channel="z", area=enc.partition_gradient_areas[0], system=system)
            ),
        ]
    )

    readout_prewinder = pp.make_trapezoid(
        channel="x",
        area=-readout_gradient.area / 2.0,
        duration=prewinder_duration,
        system=system,
    )

    # Center the ADC on the flat top of the readout gradient. pypulseq's timing check
    # wants the ADC delay on the RF raster, and half of the spare flat top can fall
    # between two raster steps, so round to the nearest step. That moves the ADC by at
    # most half a step, and never by more than the spare flat top on that side, so the
    # ADC stays inside the flat top and as close to its center as the raster allows.
    adc_centered_delay = (
        readout_gradient.rise_time + (readout_gradient.flat_time - adc_duration) / 2.0
    )
    ro_adc.delay = system.rf_raster_time * np.floor(
        adc_centered_delay / system.rf_raster_time + 0.5
    )

    return ReadoutEvents(
        adc=ro_adc,
        gradient=readout_gradient,
        prewinder=readout_prewinder,
        prewinder_duration=prewinder_duration,
    )


def spoiler_events(params: GreParams, enc: Encoding, readout_gradient, system: pp.Opts) -> tuple:
    """Return the readout spoilers as (after a positive last lobe, after a negative last lobe).

    After the echo train, k-space sits at plus or minus half of the readout gradient's
    area, ramps included, depending on the sign of the last readout lobe. Each spoiler
    takes k-space from there to the same target, SPOILER_CYCLES_PER_VOXEL cycles of phase
    across a readout voxel, so every TR ends at the same moment, which RF spoiling
    needs. Both spoilers take the duration of the longer one.
    """
    target_moment = SPOILER_CYCLES_PER_VOXEL * enc.readout_num_voxels / params.readout_fov_m
    half_readout_area = abs(readout_gradient.area) / 2.0

    after_negative_lobe = pp.make_trapezoid(
        channel="x",
        area=target_moment + half_readout_area,
        system=system,
    )
    after_positive_lobe = pp.make_trapezoid(
        channel="x",
        area=target_moment - half_readout_area,
        duration=pp.calc_duration(after_negative_lobe),
        system=system,
    )

    return after_positive_lobe, after_negative_lobe


def segment_line_ranges(phase_num_voxels: float, num_segments: int) -> list[range]:
    """Return the range of phase-encoding line indices for each segment.

    The lines are split as evenly as they divide. When the segment count does not divide
    the line count, the earlier segments each take one line more. Every line is in
    exactly one segment.
    """
    chunks = np.array_split(np.arange(int(phase_num_voxels)), num_segments)
    return [
        range(int(chunk[0]), int(chunk[-1]) + 1) if chunk.size else range(0) for chunk in chunks
    ]


def tr_timing(
    params: GreParams,
    system: pp.Opts,
    rf,
    pc_adc,
    readout_gradient,
    readout_prewinder,
    readout_spoil_gradient,
) -> TrTiming:
    """Return the phase-correction delay, TE values, TE shift delay, and TR delays."""
    pc_adc_delay = system.block_duration_raster * np.ceil(
        (pp.calc_duration(pc_adc) + system.adc_dead_time) / system.block_duration_raster
    )

    min_te = (
        pp.calc_duration(rf)
        - pp.calc_rf_center(rf)[0]
        - rf.delay
        + pp.calc_duration(pc_adc_delay)
        + pp.calc_duration(readout_prewinder)
        + readout_gradient.rise_time
        + readout_gradient.flat_time / 2
    )

    te_spacing = pp.calc_duration(readout_gradient)
    # The second TE is shifted by half of the echo spacing, rounded to the nearest block
    # raster step: half of a readout can fall between two steps, and pypulseq refuses a
    # block whose duration is not a whole number of steps.
    alt_te_delay = system.block_duration_raster * np.floor(
        te_spacing / 2.0 / system.block_duration_raster + 0.5
    )

    tr_delay = params.tr_s
    tr_delay -= pp.calc_duration(rf)
    tr_delay -= pp.calc_duration(pc_adc_delay)
    tr_delay -= pp.calc_duration(readout_prewinder)
    tr_delay -= params.echoes_per_tr * pp.calc_duration(readout_gradient)
    # The spoiler block also holds the phase and partition rewinders, which last as long
    # as the prewinders, so it lasts as long as the longer of the two.
    tr_delay -= pp.calc_duration(readout_spoil_gradient, readout_prewinder)

    tr_delay_alt = tr_delay - alt_te_delay

    # The TR delay after a shifted TE is the shorter one, and pypulseq needs it to be
    # positive.
    if tr_delay_alt <= 0:
        min_tr_s = params.tr_s - tr_delay_alt
        raise ValueError(
            f"TR of {params.tr_s * 1e3:.2f} ms is too short for this echo train: "
            f"TR must be longer than {min_tr_s * 1e3:.2f} ms"
        )

    return TrTiming(
        pc_adc_delay=pc_adc_delay,
        min_te=min_te,
        te_spacing=te_spacing,
        alt_te_delay=alt_te_delay,
        tr_delay=tr_delay,
        tr_delay_alt=tr_delay_alt,
    )


def readout_labels(
    i_phase: int,
    i_partition: int,
    echo: int,
    alt_te: int,
    readout_amplitude: float,
) -> list:
    """Return the label events for one readout block.

    ECO and REV identify a readout within its (LIN, PAR) line: for one ECO value, the
    two TRs that acquire it have opposite readout polarity, so REV tells them apart.
    """
    labels = [
        pp.make_label(type="SET", label="LIN", value=i_phase),
        pp.make_label(type="SET", label="PAR", value=i_partition),
        pp.make_label(type="SET", label="ECO", value=(echo * 2 + alt_te)),
        pp.make_label(type="SET", label="NAV", value=0),
    ]

    if readout_amplitude < 0:
        labels.append(pp.make_label(type="SET", label="REV", value=1))
    else:
        labels.append(pp.make_label(type="SET", label="REV", value=0))

    return labels


def build_segments(params: GreParams = DEFAULT_PARAMS) -> list[pp.Sequence]:
    """Return one pp.Sequence for each segment."""
    system = make_system(params)
    enc = encoding(params, system)
    rf = excitation_pulse(params, system)
    pc_adc = phase_correction_adc(system)
    readout = readout_events(params, system, enc)
    ro_adc = readout.adc
    readout_gradient = readout.gradient
    readout_prewinder = readout.prewinder
    spoiler_after_positive, spoiler_after_negative = spoiler_events(
        params, enc, readout_gradient, system
    )
    timing = tr_timing(
        params, system, rf, pc_adc, readout_gradient, readout_prewinder, spoiler_after_positive
    )

    rf_phase = 0
    rf_inc = 0

    sequences = []
    for phase_range in segment_line_ranges(enc.phase_num_voxels, params.num_segments):
        seq = pp.Sequence(system=system)

        for i_phase in phase_range:
            phase_prewinder = pp.make_trapezoid(
                channel="y",
                area=enc.phase_gradient_areas[i_phase],
                duration=readout.prewinder_duration,
                system=system,
            )

            # The rewinder undoes the prewinder at the end of the TR. It is a separate
            # event, so that the prewinder keeps its sign for every TR of this line.
            phase_rewinder = pp.scale_grad(phase_prewinder, -1.0)

            for i_partition in range(int(enc.partition_num_voxels)):
                partition_prewinder = pp.make_trapezoid(
                    channel="z",
                    area=enc.partition_gradient_areas[i_partition],
                    duration=readout.prewinder_duration,
                    system=system,
                )
                partition_rewinder = pp.scale_grad(partition_prewinder, -1.0)

                for alt_te in range(2):
                    for polarity in range(2):
                        rf.phase_offset = rf_phase / 180.0 * np.pi
                        ro_adc.phase_offset = rf_phase / 180.0 * np.pi
                        pc_adc.phase_offset = rf_phase / 180.0 * np.pi
                        rf_inc = divmod(rf_inc + params.rf_spoiling_inc_deg, 360.0)[1]
                        rf_phase = divmod(rf_phase + rf_inc, 360.0)[1]

                        seq.add_block(rf)
                        seq.add_block(pp.make_delay(timing.pc_adc_delay))

                        if alt_te == 1:
                            seq.add_block(pp.make_delay(timing.alt_te_delay))

                        if polarity == 0:
                            readout_prewinder.amplitude *= -np.sign(readout_prewinder.amplitude)
                            readout_gradient.amplitude *= np.sign(readout_gradient.amplitude)
                        else:
                            readout_prewinder.amplitude *= np.sign(readout_prewinder.amplitude)
                            readout_gradient.amplitude *= -np.sign(readout_gradient.amplitude)

                        seq.add_block(readout_prewinder, phase_prewinder, partition_prewinder)

                        for echo in range(params.echoes_per_tr):
                            labels = readout_labels(
                                i_phase,
                                i_partition,
                                echo,
                                alt_te,
                                readout_gradient.amplitude,
                            )
                            seq.add_block(readout_gradient, ro_adc, *labels)
                            readout_gradient.amplitude = -readout_gradient.amplitude

                        # The amplitude flips after each readout, so a negative amplitude
                        # here means that the last readout lobe was positive.
                        if readout_gradient.amplitude < 0:
                            spoiler = spoiler_after_positive
                        else:
                            spoiler = spoiler_after_negative
                        seq.add_block(spoiler, phase_rewinder, partition_rewinder)

                        if alt_te == 0:
                            seq.add_block(pp.make_delay(timing.tr_delay))
                        else:
                            seq.add_block(pp.make_delay(timing.tr_delay_alt))

        sequences.append(seq)

    return sequences


def write_segments(sequences: list[pp.Sequence], out_dir) -> list[pathlib.Path]:
    """Write exvivo_gre_seg_<i>.seq for each sequence into out_dir and return the paths.

    Runs pypulseq's timing check on every sequence first. If any sequence has a timing
    error, raises ValueError that lists the errors, and writes no file.
    """
    problems = []
    for i_segment, seq in enumerate(sequences):
        ok, error_report = seq.check_timing()
        if not ok:
            counts = collections.Counter(error.error_type for error in error_report)
            summary = ", ".join(f"{count} {kind}" for kind, count in sorted(counts.items()))
            problems.append(f"segment {i_segment}: {summary}")
    if problems:
        raise ValueError("timing check failed, no file written: " + "; ".join(problems))

    out_path = pathlib.Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    paths = []
    for i_segment, seq in enumerate(sequences):
        path = out_path / ("exvivo_gre_seg_" + str(i_segment) + ".seq")
        seq.write(str(path))
        paths.append(path)
    return paths


def _summary_lines(params: GreParams) -> list[str]:
    """Return the summary lines that main prints before it builds the segments."""
    system = make_system(params)
    enc = encoding(params, system)
    rf = excitation_pulse(params, system)
    pc_adc = phase_correction_adc(system)
    readout = readout_events(params, system, enc)
    spoiler, _ = spoiler_events(params, enc, readout.gradient, system)
    timing = tr_timing(params, system, rf, pc_adc, readout.gradient, readout.prewinder, spoiler)

    return [
        "system.adc_raster_time: " + str(system.adc_raster_time),
        "Num RO voxels: " + str(enc.readout_num_voxels),
        "Num PE voxels: " + str(enc.phase_num_voxels),
        "Num PA voxels: " + str(enc.partition_num_voxels),
        "RO BW (Hz): " + str(enc.readout_bw_hz),
        "Dwell Time w OS (s): " + str(enc.dwell_time_w_oversampling),
        "Min TE: " + str(timing.min_te),
        "TE Spacing: " + str(timing.te_spacing),
    ]


def main(argv: list[str] | None = None) -> None:
    """Build the segments, print a summary and timing checks, and write the .seq files."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "out_dir",
        nargs="?",
        default=".",
        help="directory for the .seq files (default: current directory)",
    )
    parser.add_argument(
        "--plot",
        action="store_true",
        help="plot the gradient spectrum and the first second of each segment",
    )
    args = parser.parse_args(argv)

    params = GreParams()
    for line in _summary_lines(params):
        print(line)

    sequences = build_segments(params)

    for seq in sequences:
        ok, error_report = seq.check_timing()
        if ok:
            print("Timing check passed successfully")
        else:
            print("Timing check failed. Error listing follows:")
            for e in error_report:
                print(e)

        print("Segment duration (s): " + str(seq.duration()[0]))

    write_segments(sequences, args.out_dir)

    if args.plot:
        for seq in sequences:
            seq.calculate_gradient_spectrum(plot=True, time_range=[0, 10])
            seq.plot(time_range=[0, 1], grad_disp="mT/m")


if __name__ == "__main__":
    main()
