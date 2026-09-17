"""Unit tests for `ex_vivo_gre_pulseq.seq_analysis`, written from its specification.

Each hand-made sequence uses only block pulses and trapezoids, with all delays and
gradient timings on round multiples of 10 us (the default block/gradient raster), so
that a sequence can also be written to disk and read back without losing timing
precision (see `test_analyze_matches_after_write_and_read_back`). RF and ADC dead
times/ringdown are set to zero in `_system()` so that block durations are exactly the
sum of the events placed in them, with no implicit padding to hand-calculate around.

Expected k-space and moment values below are computed by hand in comments next to each
assertion, following the module's stated conventions: k/moment is zero at the
excitation centre (block start + rf.delay + `pp.calc_rf_center(rf)[0]`), gradient area
in the RF's own block counts only after that centre, sample n of an ADC is at
block start + adc.delay + (n + 0.5) * dwell, and a trapezoid's area is
amplitude * (flat_time + rise_time / 2 + fall_time / 2).
"""

import pypulseq as pp
import pytest

from ex_vivo_gre_pulseq.seq_analysis import analyze


def _system() -> pp.Opts:
    """System limits generous enough for all amplitudes/slew rates used below, with no
    RF dead time/ringdown and no ADC dead time, so block durations equal exactly the
    sum of the events placed in them."""
    return pp.Opts(
        max_grad=200,
        grad_unit="mT/m",
        max_slew=1000,
        slew_unit="T/m/s",
        rf_dead_time=0.0,
        rf_ringdown_time=0.0,
        adc_dead_time=0.0,
    )


def _rf(system, delay, duration, phase_offset=0.0):
    """A block (rectangular) RF pulse. Its centre is duration / 2 after its own start
    (`pp.calc_rf_center` for a block pulse), so the excitation centre is at
    delay + duration / 2 relative to the block start."""
    return pp.make_block_pulse(
        flip_angle=0.35,
        delay=delay,
        duration=duration,
        phase_offset=phase_offset,
        use="excitation",
        system=system,
    )


def _trap(system, channel, amplitude, rise_time, flat_time, fall_time, delay=0.0):
    return pp.make_trapezoid(
        channel=channel,
        amplitude=amplitude,
        rise_time=rise_time,
        flat_time=flat_time,
        fall_time=fall_time,
        delay=delay,
        system=system,
    )


def _adc(system, num_samples, dwell, delay, phase_offset=0.0):
    return pp.make_adc(
        num_samples=num_samples,
        dwell=dwell,
        delay=delay,
        phase_offset=phase_offset,
        system=system,
    )


def _label(label, label_type, value):
    return pp.make_label(type=label_type, label=label, value=value)


def _build_echo_pair_sequence(system):
    """One TR: RF, an x/y/z prewinder, a positive readout, then a negative (bipolar)
    readout directly after it.

    Block 1, RF: delay 100 us, duration 200 us -> centre 100 us after its own start,
    so the excitation centre t_exc = 0 (block start) + 100 us + 100 us = 200 us.
    Block duration = 100 + 200 = 300 us (no ringdown).

    Block 2, prewinder (starts at t = 300 us, entirely after t_exc so its full area
    counts):
      gx: amplitude -8000 Hz/m, rise 100 us, flat 200 us, fall 100 us
          area = -8000 * (200e-6 + 50e-6 + 50e-6) = -8000 * 300e-6 = -2.4 (1/m)
      gy: amplitude 3000 Hz/m, rise/flat/fall 100/100/100 us
          area = 3000 * (100e-6 + 50e-6 + 50e-6) = 3000 * 200e-6 = 0.6 (1/m)
      gz: amplitude -1000 Hz/m, rise/flat/fall 100/50/100 us
          area = -1000 * (50e-6 + 50e-6 + 50e-6) = -1000 * 150e-6 = -0.15 (1/m)
      Block duration = max(100+200+100, 100+100+100, 100+50+100) = 400 us.
      So kx = -2.4, ky = 0.6, kz = -0.15 on entry to block 3 (t = 700 us).

    Block 3, positive readout (starts at t = 700 us):
      gx: amplitude 8000 Hz/m, rise 100 us, flat 1000 us, fall 100 us, delay 0
      adc: 100 samples, dwell 10 us, delay 100 us (so the ADC window is exactly the
           gx flat top: [100, 1100] us relative to the block start)
      During the ramp (0 to 100 us): kx gains 0.5 * 8000 * 100e-6 = 0.4, so
      kx at the start of the flat top (t' = 100 us) = -2.4 + 0.4 = -2.0.
      On the flat top, gx is constant at 8000 Hz/m, so
      kx(t') = -2.0 + 8000 * (t' - 100e-6) for t' in [100e-6, 1100e-6].
      Sample 0 is at t' = 100e-6 + 0.5 * 10e-6 = 105e-6:
          kx = -2.0 + 8000 * 5e-6 = -1.96
      Sample 99 is at t' = 100e-6 + 99.5 * 10e-6 = 1095e-6:
          kx = -2.0 + 8000 * 995e-6 = 5.96
      kx = 0 where -2.0 + 8000 * (t' - 100e-6) = 0 -> t' = 100e-6 + 2.0/8000 = 350e-6,
      which is inside [100e-6, 1100e-6] (the flat top), so te_s is defined:
          t0 (absolute) = 700e-6 + 350e-6 = 1050e-6; te_s = 1050e-6 - 200e-6 = 850e-6
          kx_zero_sample = (350e-6 - 100e-6) / 10e-6 - 0.5 = 25 - 0.5 = 24.5
      ky, kz are unchanged by this block (no y/z gradient): 0.6, -0.15 throughout.
      Block duration = max(100+1000+100, 100+100*10e-6) = 1200 us.

    Block 4, negative readout (starts at t = 1900 us, right after block 3):
      Entering this block, kx carries the *entire* area of block 3's gx (including its
      down-ramp): -2.4 + 8000 * (1000e-6 + 50e-6 + 50e-6) = -2.4 + 8.8 = 6.4.
      gx: amplitude -8000 Hz/m, rise 100 us, flat 1000 us, fall 100 us, delay 0
      adc: 100 samples, dwell 10 us, delay 100 us (again exactly the flat top)
      During the ramp (0 to 100 us, amplitude going 0 -> -8000): kx changes by
      -0.5 * 8000 * 100e-6 = -0.4, so kx at flat top start = 6.4 - 0.4 = 6.0.
      kx(t') = 6.0 - 8000 * (t' - 100e-6) for t' in [100e-6, 1100e-6].
      Sample 0 (t' = 105e-6): kx = 6.0 - 8000 * 5e-6 = 5.96
      Sample 99 (t' = 1095e-6): kx = 6.0 - 8000 * 995e-6 = -1.96
      kx = 0 where 6.0 - 8000 * (t' - 100e-6) = 0 -> t' = 100e-6 + 6.0/8000 = 850e-6,
      inside the flat top:
          t0 (absolute) = 1900e-6 + 850e-6 = 2750e-6; te_s = 2750e-6 - 200e-6 = 2550e-6
          kx_zero_sample = (850e-6 - 100e-6) / 10e-6 - 0.5 = 75 - 0.5 = 74.5
    """
    seq = pp.Sequence(system=system)

    seq.add_block(_rf(system, delay=100e-6, duration=200e-6, phase_offset=0.0))

    seq.add_block(
        _trap(system, "x", -8000, 100e-6, 200e-6, 100e-6),
        _trap(system, "y", 3000, 100e-6, 100e-6, 100e-6),
        _trap(system, "z", -1000, 100e-6, 50e-6, 100e-6),
    )

    seq.add_block(
        _trap(system, "x", 8000, 100e-6, 1000e-6, 100e-6),
        _adc(system, num_samples=100, dwell=10e-6, delay=100e-6, phase_offset=0.5),
        _label("LIN", "SET", 5),
        _label("PAR", "SET", 2),
        _label("ECO", "SET", 0),
        _label("REV", "SET", 0),
    )

    seq.add_block(
        _trap(system, "x", -8000, 100e-6, 1000e-6, 100e-6),
        _adc(system, num_samples=100, dwell=10e-6, delay=100e-6, phase_offset=-0.5),
        _label("LIN", "SET", 5),
        _label("PAR", "SET", 2),
        _label("ECO", "SET", 1),
        _label("REV", "SET", 1),
    )

    return seq


def test_single_positive_readout_matches_hand_calculation():
    system = _system()
    seq = _build_echo_pair_sequence(system)
    acq = analyze([seq])

    r = acq.readouts[0]

    assert r.file_index == 0
    assert r.block_index == 3  # RF=1, prewinder=2, this readout=3 (blocks are 1-based)
    assert r.tr_index == 0
    assert dict(r.labels) == {"LIN": 5, "PAR": 2, "ECO": 0, "REV": 0}
    assert r.num_samples == 100
    assert r.dwell_s == pytest.approx(10e-6, abs=1e-12)
    assert r.adc_phase_rad == pytest.approx(0.5, abs=1e-12)
    assert r.adc_start_s == pytest.approx(100e-6, abs=1e-12)
    assert r.adc_end_s == pytest.approx(100e-6 + 100 * 10e-6, abs=1e-12)  # 1100 us

    assert r.gx_amplitude == pytest.approx(8000, abs=1e-6)
    assert r.gx_duration_s == pytest.approx(100e-6 + 1000e-6 + 100e-6, abs=1e-12)
    assert r.gx_flat_start_s == pytest.approx(100e-6, abs=1e-12)
    assert r.gx_flat_end_s == pytest.approx(1100e-6, abs=1e-12)

    assert r.k_first == pytest.approx((-1.96, 0.6, -0.15), abs=1e-9)
    assert r.k_last == pytest.approx((5.96, 0.6, -0.15), abs=1e-9)
    assert r.te_s == pytest.approx(850e-6, abs=1e-12)
    assert r.kx_zero_sample == pytest.approx(24.5, abs=1e-9)


def test_bipolar_second_echo_reverses_kx_sign_and_shifts_te():
    system = _system()
    seq = _build_echo_pair_sequence(system)
    acq = analyze([seq])

    r0, r1 = acq.readouts[0], acq.readouts[1]

    assert r1.file_index == 0
    assert r1.block_index == 4
    assert r1.tr_index == 0
    assert dict(r1.labels) == {"LIN": 5, "PAR": 2, "ECO": 1, "REV": 1}

    # The first (positive) readout sweeps kx from negative to positive; the second
    # (negative) readout continues from where the first left off and sweeps back down.
    assert r0.k_first[0] < 0 < r0.k_last[0]
    assert r1.k_first[0] > 0 > r1.k_last[0]

    assert r1.k_first == pytest.approx((5.96, 0.6, -0.15), abs=1e-9)
    assert r1.k_last == pytest.approx((-1.96, 0.6, -0.15), abs=1e-9)
    assert r1.te_s == pytest.approx(2550e-6, abs=1e-12)
    assert r1.kx_zero_sample == pytest.approx(74.5, abs=1e-9)


def _build_no_crossing_sequence(system):
    """One TR whose readout gx never brings kx through zero: the x prewinder alone
    already puts kx at +5.0 (1/m), and the readout gx only ever adds more.

    Prewinder gx: amplitude 10000 Hz/m, rise 100 us, flat 400 us, fall 100 us
        area = 10000 * (400e-6 + 50e-6 + 50e-6) = 10000 * 500e-6 = 5.0 (1/m)
    Readout gx: amplitude 8000 Hz/m, rise 100 us, flat 1000 us, fall 100 us, delay 0
    adc: 100 samples, dwell 10 us, delay 100 us (flat top again)
    kx at the flat top start = 5.0 + 0.5 * 8000 * 100e-6 = 5.0 + 0.4 = 5.4
    kx(t') = 5.4 + 8000 * (t' - 100e-6), t' in [100e-6, 1100e-6] -- always >= 5.4 > 0,
    and it is already 5.0 (> 0) even before the ramp starts, so kx is never zero
    anywhere in this block.
    Sample 0 (t' = 105e-6): kx = 5.4 + 8000 * 5e-6 = 5.44
    Sample 99 (t' = 1095e-6): kx = 5.4 + 8000 * 995e-6 = 13.36
    """
    seq = pp.Sequence(system=system)
    seq.add_block(_rf(system, delay=100e-6, duration=200e-6))
    seq.add_block(_trap(system, "x", 10000, 100e-6, 400e-6, 100e-6))
    seq.add_block(
        _trap(system, "x", 8000, 100e-6, 1000e-6, 100e-6),
        _adc(system, num_samples=100, dwell=10e-6, delay=100e-6),
        _label("LIN", "SET", 1),
    )
    return seq


def test_readout_with_no_kx_zero_crossing_has_none_te_and_sample():
    system = _system()
    seq = _build_no_crossing_sequence(system)
    acq = analyze([seq])

    r = acq.readouts[0]
    assert r.k_first == pytest.approx((5.44, 0.0, 0.0), abs=1e-9)
    assert r.k_last == pytest.approx((13.36, 0.0, 0.0), abs=1e-9)
    assert r.te_s is None
    assert r.kx_zero_sample is None


def _build_two_tr_sequence(system):
    """Two TRs in one file: RF, readout, spoiler, delay, RF, readout.

    Block 1, RF1: delay 100 us, duration 200 us -> t_exc1 = 0 + 100e-6 + 100e-6 = 200e-6
        block duration = 300 us
    Block 2, readout 0 (t = 300..600 us): gx amplitude 4000, rise/flat/fall 50/200/50 us
        area = 4000 * (200e-6 + 25e-6 + 25e-6) = 4000 * 250e-6 = 1.0 (1/m) on x
        block duration = max(gx: 50+200+50, adc: 50+20*10 (us)) = max(300, 250) = 300 us
    Block 3, spoiler (t = 600..1100 us): gz amplitude 6000, rise/flat/fall 100/300/100 us
        area = 6000 * (300e-6 + 50e-6 + 50e-6) = 6000 * 400e-6 = 2.4 (1/m) on z
        block duration = 500 us
    Block 4, delay (t = 1100..2100 us): pure 1000 us delay, no gradient.
    Block 5, RF2 (t = 2100..2350 us): delay 50 us, duration 200 us
        t_exc2 = 2100e-6 + 50e-6 + 100e-6 = 2250e-6
        block duration = 250 us
    Block 6, readout 1 (t = 2350..2550 us): gx amplitude 2000, rise/flat/fall 50/100/50 us
        area = 2000 * (100e-6 + 25e-6 + 25e-6) = 2000 * 150e-6 = 0.3 (1/m) on x
        block duration = 200 us

    TR0 runs from block 1's start (t = 0) to block 5's start (t = 2100e-6): duration
    2100e-6. Its end_moment is everything after t_exc1 = 200e-6 and up to t = 2100e-6:
    block 2's x area (1.0, entirely after 200e-6) and block 3's z area (2.4, entirely
    after 200e-6); block 4 has no gradient. end_moment = (1.0, 0.0, 2.4).

    TR1 runs from block 5's start (2100e-6) to the end of the file
    (2100e-6 + 250e-6 + 200e-6 = 2550e-6): duration 450e-6. Its end_moment is
    block 6's x area (0.3, entirely after t_exc2 = 2250e-6): end_moment = (0.3, 0.0, 0.0).
    """
    seq = pp.Sequence(system=system)

    seq.add_block(_rf(system, delay=100e-6, duration=200e-6, phase_offset=0.0))

    seq.add_block(
        _trap(system, "x", 4000, 50e-6, 200e-6, 50e-6),
        _adc(system, num_samples=20, dwell=10e-6, delay=50e-6, phase_offset=0.3),
        _label("LIN", "SET", 1),
    )

    seq.add_block(_trap(system, "z", 6000, 100e-6, 300e-6, 100e-6))

    seq.add_block(pp.make_delay(1000e-6))

    seq.add_block(_rf(system, delay=50e-6, duration=200e-6, phase_offset=1.25))

    seq.add_block(
        _trap(system, "x", 2000, 50e-6, 100e-6, 50e-6),
        _adc(system, num_samples=10, dwell=10e-6, delay=50e-6, phase_offset=-0.75),
        _label("LIN", "SET", 2),
    )

    return seq


def test_two_trs_have_correct_bookkeeping():
    system = _system()
    seq = _build_two_tr_sequence(system)
    acq = analyze([seq])

    assert len(acq.trs) == 2
    tr0, tr1 = acq.trs

    assert tr0.file_index == 0
    assert tr0.tr_index == 0
    assert tr0.start_s == pytest.approx(0.0, abs=1e-12)
    assert tr0.duration_s == pytest.approx(2100e-6, abs=1e-12)
    assert tr0.rf_phase_rad == pytest.approx(0.0, abs=1e-12)
    assert tr0.readout_indices == (0,)
    assert tr0.end_moment == pytest.approx((1.0, 0.0, 2.4), abs=1e-9)

    assert tr1.file_index == 0
    assert tr1.tr_index == 1
    assert tr1.start_s == pytest.approx(2100e-6, abs=1e-12)
    assert tr1.duration_s == pytest.approx(450e-6, abs=1e-12)
    assert tr1.rf_phase_rad == pytest.approx(1.25, abs=1e-12)
    assert tr1.readout_indices == (1,)
    assert tr1.end_moment == pytest.approx((0.3, 0.0, 0.0), abs=1e-9)

    r0, r1 = acq.readouts
    assert r0.block_index == 2
    assert r1.block_index == 6
    assert r0.adc_phase_rad == pytest.approx(0.3, abs=1e-12)
    assert r1.adc_phase_rad == pytest.approx(-0.75, abs=1e-12)


def _build_labelled_file(system, labels, phase_offset):
    seq = pp.Sequence(system=system)
    seq.add_block(_rf(system, delay=50e-6, duration=100e-6))
    seq.add_block(
        _trap(system, "x", 4000, 50e-6, 100e-6, 50e-6),
        _adc(system, num_samples=10, dwell=10e-6, delay=50e-6, phase_offset=phase_offset),
        *labels,
    )
    return seq


def test_tr_index_continues_and_labels_reset_across_files():
    system = _system()

    # File A: LIN reached via two INCs from an implicit 0 (0 + 3 + 2 = 5), PAR set directly.
    seq_a = _build_labelled_file(
        system,
        labels=[_label("LIN", "INC", 3), _label("LIN", "INC", 2), _label("PAR", "SET", 1)],
        phase_offset=0.1,
    )
    # File B: unrelated labels; must not see file A's LIN/PAR.
    seq_b = _build_labelled_file(
        system,
        labels=[_label("ECO", "SET", 2), _label("REV", "SET", 1)],
        phase_offset=-0.1,
    )

    acq = analyze([seq_a, seq_b])

    assert len(acq.trs) == 2
    assert len(acq.readouts) == 2

    assert acq.trs[0].file_index == 0
    assert acq.trs[0].tr_index == 0
    assert acq.trs[1].file_index == 1
    assert acq.trs[1].tr_index == 1  # tr_index continues across files

    r_a, r_b = acq.readouts
    assert r_a.file_index == 0
    assert r_a.block_index == 2
    assert r_b.file_index == 1
    assert r_b.block_index == 2  # block_index resets per file

    assert dict(r_a.labels) == {"LIN": 5, "PAR": 1}
    assert dict(r_b.labels) == {"ECO": 2, "REV": 1}

    assert acq.label_names == (frozenset({"LIN", "PAR"}), frozenset({"ECO", "REV"}))


def _build_partial_gradient_sequence(system):
    """A single block containing both the RF and a gradient that spans the excitation
    centre, to check that only the area after the centre counts.

    RF: delay 200 us, duration 200 us -> centre 100 us after its own start, so
        t_exc = 0 + 200e-6 + 100e-6 = 300e-6.
    gx: amplitude 4000 Hz/m, delay 100 us, rise 100 us, flat 300 us, fall 100 us.
        Relative to the block start, gx's ramp is [100, 200] us, its flat top is
        [200, 500] us (straddling t_exc = 300 us), and its fall is [500, 600] us.
        Area from the block start to t_exc (300 us) -- to be ignored:
            full ramp (100->200 us): 0.5 * 4000 * 100e-6 = 0.2
            partial flat (200->300 us): 4000 * 100e-6 = 0.4
            total ignored = 0.6
        Area from t_exc (300 us) to the end of the block (600 us) -- counted:
            remaining flat (300->500 us): 4000 * 200e-6 = 0.8
            fall (500->600 us): 0.5 * 4000 * 100e-6 = 0.2
            total counted = 1.0
        (Check: 0.6 + 1.0 = 1.6 = 4000 * (300e-6 + 50e-6 + 50e-6), the untruncated area.)
    Block duration = max(200+200, 100+100+300+100) = 600 us.
    """
    seq = pp.Sequence(system=system)
    seq.add_block(
        _rf(system, delay=200e-6, duration=200e-6),
        _trap(system, "x", 4000, 100e-6, 300e-6, 100e-6, delay=100e-6),
    )
    return seq


def test_gradient_area_before_excitation_centre_is_ignored():
    system = _system()
    seq = _build_partial_gradient_sequence(system)
    acq = analyze([seq])

    assert len(acq.readouts) == 0
    assert len(acq.trs) == 1

    tr = acq.trs[0]
    assert tr.readout_indices == ()
    assert tr.end_moment == pytest.approx((1.0, 0.0, 0.0), abs=1e-9)


def test_adc_before_first_rf_raises_value_error():
    system = _system()
    seq = pp.Sequence(system=system)
    seq.add_block(_adc(system, num_samples=10, dwell=10e-6, delay=0.0))

    with pytest.raises(ValueError):
        analyze([seq])


def _build_gradient_before_first_rf_sequence(system):
    """A gradient before the first RF of the file, which must be ignored, followed by an
    RF and a readout with no prewinder.

    Block 1: gx amplitude 9000 Hz/m, rise/flat/fall 100/200/100 us, before any RF.
        Its area, 9000 * (200e-6 + 50e-6 + 50e-6) = 2.7 (1/m), must NOT reach k-space.
    Block 2, RF: delay 50 us, duration 100 us -> t_exc = block2_start + 50e-6 + 50e-6.
    Block 3, readout: gx amplitude 5000 Hz/m, rise/flat/fall 50/100/50 us, delay 0;
        adc: 10 samples, dwell 10 us, delay 50 us (flat top start).
        With nothing between t_exc and this block (block 1 ignored, block 2's RF has no
        gradient), kx enters block 3 at 0.
        Ramp (0->50 us): kx gains 0.5 * 5000 * 50e-6 = 0.125, so kx at flat top start
        (t' = 50 us) = 0.125.
        kx(t') = 0.125 + 5000 * (t' - 50e-6), t' in [50e-6, 150e-6].
        Sample 0 (t' = 55e-6): kx = 0.125 + 5000 * 5e-6 = 0.15
        Sample 9 (t' = 145e-6): kx = 0.125 + 5000 * 95e-6 = 0.6
        If block 1's area had leaked in, both would be offset by roughly +2.7.
    """
    seq = pp.Sequence(system=system)
    seq.add_block(_trap(system, "x", 9000, 100e-6, 200e-6, 100e-6))
    seq.add_block(_rf(system, delay=50e-6, duration=100e-6))
    seq.add_block(
        _trap(system, "x", 5000, 50e-6, 100e-6, 50e-6),
        _adc(system, num_samples=10, dwell=10e-6, delay=50e-6),
        _label("LIN", "SET", 1),
    )
    return seq


def test_gradient_before_first_rf_is_ignored():
    system = _system()
    seq = _build_gradient_before_first_rf_sequence(system)
    acq = analyze([seq])

    r = acq.readouts[0]
    assert r.block_index == 3
    assert r.k_first == pytest.approx((0.15, 0.0, 0.0), abs=1e-9)
    assert r.k_last == pytest.approx((0.6, 0.0, 0.0), abs=1e-9)


def test_k_first_and_k_last_match_pypulseq_calculate_kspace():
    """Cross-check against pypulseq's own `Sequence.calculate_kspace()`.

    Read from `pypulseq/Sequence/sequence.py`:
    - `calculate_kspace()` resets the trajectory to zero at each `t_excitation` time
      (from `self.rf_times()`), and `rf_times()` computes that time for an excitation
      RF as `curr_dur + rf.delay + calc_rf_center(rf)[0]`, i.e. block start + rf.delay
      + the RF centre -- the same excitation centre this module uses. An RF pulse is
      classed as an excitation there when it has no `use` attribute or `use` is
      "excitation" or "undefined"; the RF pulses here are built with `use="excitation"`.
    - `calculate_kspace()` samples the trajectory at `t_adc` from `self.adc_times()`,
      which computes each sample as block start + adc.delay + (n + 0.5) * dwell -- the
      same per-sample time this module uses.
    - Its first return value, `k_traj_adc`, has one row per gradient channel in the
      fixed order x, y, z (`Sequence.waveforms`' `grad_channels = ['gx', 'gy', 'gz']`),
      and one column per ADC sample in the order the ADCs occur in the sequence.
    So `k_traj_adc[:, i]` for the i-th sample overall should equal this module's k_first
    (i = 0 of a readout) or k_last (i = last of a readout), for any sequence containing
    only trapezoids and block pulses.
    """
    system = _system()
    seq = _build_echo_pair_sequence(system)
    acq = analyze([seq])

    k_traj_adc, *_ = seq.calculate_kspace()

    offset = 0
    for r in acq.readouts:
        first_col = offset
        last_col = offset + r.num_samples - 1
        assert tuple(k_traj_adc[:, first_col]) == pytest.approx(r.k_first, abs=1e-6)
        assert tuple(k_traj_adc[:, last_col]) == pytest.approx(r.k_last, abs=1e-6)
        offset += r.num_samples


def test_analyze_matches_after_write_and_read_back(tmp_path):
    """Writing a sequence to a .seq file and reading it back should not change what
    `analyze` computes, beyond the limited precision `seq.write` stores amplitudes and
    phases with (times are stored as whole microseconds, and all times used here are
    already round microseconds, so times round-trip exactly)."""
    system = _system()
    seq = _build_echo_pair_sequence(system)
    acq_in_memory = analyze([seq])

    path = tmp_path / "echo_pair.seq"
    seq.write(str(path))

    seq_read_back = pp.Sequence()
    seq_read_back.read(str(path))
    acq_read_back = analyze([seq_read_back])

    assert len(acq_read_back.readouts) == len(acq_in_memory.readouts)
    assert len(acq_read_back.trs) == len(acq_in_memory.trs)

    for r_in, r_out in zip(acq_in_memory.readouts, acq_read_back.readouts, strict=True):
        assert r_out.num_samples == r_in.num_samples
        assert dict(r_out.labels) == dict(r_in.labels)
        assert r_out.dwell_s == pytest.approx(r_in.dwell_s, abs=1e-9)
        assert r_out.adc_start_s == pytest.approx(r_in.adc_start_s, abs=1e-9)
        assert r_out.adc_end_s == pytest.approx(r_in.adc_end_s, abs=1e-9)
        assert r_out.adc_phase_rad == pytest.approx(r_in.adc_phase_rad, abs=1e-4)
        assert r_out.gx_amplitude == pytest.approx(r_in.gx_amplitude, abs=1.0)
        assert r_out.gx_duration_s == pytest.approx(r_in.gx_duration_s, abs=1e-9)
        assert r_out.gx_flat_start_s == pytest.approx(r_in.gx_flat_start_s, abs=1e-9)
        assert r_out.gx_flat_end_s == pytest.approx(r_in.gx_flat_end_s, abs=1e-9)
        assert r_out.k_first == pytest.approx(r_in.k_first, abs=1e-4)
        assert r_out.k_last == pytest.approx(r_in.k_last, abs=1e-4)
        assert r_out.te_s == pytest.approx(r_in.te_s, abs=1e-9)
        assert r_out.kx_zero_sample == pytest.approx(r_in.kx_zero_sample, abs=1e-4)

    for tr_in, tr_out in zip(acq_in_memory.trs, acq_read_back.trs, strict=True):
        assert tr_out.readout_indices == tr_in.readout_indices
        assert tr_out.start_s == pytest.approx(tr_in.start_s, abs=1e-9)
        assert tr_out.duration_s == pytest.approx(tr_in.duration_s, abs=1e-9)
        assert tr_out.rf_phase_rad == pytest.approx(tr_in.rf_phase_rad, abs=1e-4)
        assert tr_out.end_moment == pytest.approx(tr_in.end_moment, abs=1e-4)
