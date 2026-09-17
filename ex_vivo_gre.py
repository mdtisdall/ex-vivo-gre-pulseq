import pypulseq as pp
import numpy as np
import matplotlib.pyplot as plt

# Set system limits
system = pp.Opts(
    max_grad=28,
    grad_unit='mT/m',
    max_slew=10,
    slew_unit='T/m/s',
    rf_ringdown_time=20e-6,
    rf_dead_time=100e-6,
    adc_dead_time=10e-6,
    )

# Key parameters
alpha = 20  # Flip angle
rf_len = 100e-6 #Length of RF pulse
tr_s = 0.080 # TR in seconds 
min_resolution_m = 0.003 # min resolution in meters (actual resolution may be finer than this) 
readout_fov_m = 0.2 # readout FOV in meters
phase_fov_m = 0.20 # phase-encoded FOV in meters 
partition_fov_m = 0.20 # partition-encoded FOV in meters 
readout_bw_hzperpix = 80 # bandwidth in hertz per pixel
num_tes = 3 # number of TEs encoded per TR (actual number of TEs will be 2x this number)
num_segments = 4 # number of files to split the sequence over

# the min_resolution is the ceiling, but we may need more voxels to ensure an even number of voxels
readout_num_voxels = np.ceil(readout_fov_m / min_resolution_m / 2) * 2
readout_bw_hz = readout_bw_hzperpix * readout_num_voxels
dwell_time_w_oversampling = system.adc_raster_time * np.ceil(0.5 / readout_bw_hz / system.adc_raster_time)

phase_num_voxels = np.ceil(phase_fov_m / min_resolution_m / 2) * 2

partition_num_voxels = np.ceil(partition_fov_m / min_resolution_m / 2) * 2

print("system.adc_raster_time: " + str(system.adc_raster_time))
print("Num RO voxels: " + str(readout_num_voxels))
print("Num PE voxels: " + str(phase_num_voxels))
print("Num PA voxels: " + str(partition_num_voxels))
print("RO BW (Hz): " + str(readout_bw_hz))
print("Dwell Time w OS (s): " + str(dwell_time_w_oversampling))


phase_gradient_areas = (np.arange(phase_num_voxels) - phase_num_voxels / 2) / phase_fov_m
partition_gradient_areas = (np.arange(partition_num_voxels) - partition_num_voxels / 2) / partition_fov_m

rf = pp.make_block_pulse(flip_angle=alpha * np.pi / 180, system=system, delay=system.rf_dead_time, duration=rf_len, use="excitation")

ro_adc = pp.make_adc(num_samples=2 * readout_num_voxels, delay=system.adc_dead_time, dwell=dwell_time_w_oversampling, system=system)

pc_adc = pp.make_adc(num_samples=150, dwell=system.adc_raster_time, delay=max(system.rf_ringdown_time, system.adc_dead_time), system=system)

pc_adc_delay = system.block_duration_raster * np.ceil((pp.calc_duration(pc_adc) + system.adc_dead_time) / system.block_duration_raster)

readout_gradient = pp.make_trapezoid(
  channel = 'x',
  flat_area = readout_num_voxels / readout_fov_m,
  flat_time = system.grad_raster_time * np.ceil((readout_num_voxels / readout_bw_hz) / system.grad_raster_time),
  system=system)

readout_spoil_gradient_rev_pol = pp.make_trapezoid(
  channel = 'x',
  area = readout_gradient.flat_area * 3,
  system=system)

readout_spoil_gradient = pp.make_trapezoid(
  channel = 'x',
  area = readout_gradient.flat_area * 2,
  duration = pp.calc_duration(readout_spoil_gradient_rev_pol),
  system=system)



prewinder_duration = np.max([
  pp.calc_duration(pp.make_trapezoid(channel = 'x', area = readout_gradient.area / 2.0, system=system)),
  pp.calc_duration(pp.make_trapezoid(channel = 'y', area = phase_gradient_areas[0], system=system)),
  pp.calc_duration(pp.make_trapezoid(channel = 'z', area = partition_gradient_areas[0], system=system))
])

readout_prewinder = pp.make_trapezoid(
  channel = 'x',
  area = -readout_gradient.area / 2.0,
  duration = prewinder_duration,
  system=system)

#center the adc during the flat of the readout gradient
ro_adc.delay = (readout_gradient.flat_time - ro_adc.duration)/2.0 + readout_gradient.rise_time

min_te = (pp.calc_duration(rf)
  - pp.calc_rf_center(rf)[0]
  - rf.delay
  + pp.calc_duration(pc_adc_delay)
  + pp.calc_duration(readout_prewinder)
  + readout_gradient.rise_time
  + readout_gradient.flat_time / 2
  )

te_spacing = pp.calc_duration(readout_gradient)
alt_te_delay = te_spacing / 2.0

print("Min TE: " + str(min_te))
print("TE Spacing: " + str(te_spacing))

tr_delay = tr_s
tr_delay -= pp.calc_duration(rf) 
tr_delay -= pp.calc_duration(pc_adc_delay) 
tr_delay -= pp.calc_duration(readout_prewinder) 
tr_delay -= num_tes * pp.calc_duration(readout_gradient)
tr_delay -= pp.calc_duration(readout_spoil_gradient)

tr_delay_alt = tr_delay - alt_te_delay 

rf_spoiling_inc = 117.0  # RF spoiling increment

rf_phase = 0
rf_inc = 0

num_phase_steps_per_segment = int(np.ceil(phase_num_voxels / num_segments))

for i_segment in range(num_segments):
  seq = pp.Sequence(system=system)

  phase_range = range(i_segment * num_phase_steps_per_segment, (i_segment + 1) * num_phase_steps_per_segment)

  if i_segment == num_segments - 1:
    phase_range = range(i_segment * num_phase_steps_per_segment, int(phase_num_voxels))

  for i_phase in phase_range :
    
    phase_prewinder = pp.make_trapezoid(
      channel='y',
      area=phase_gradient_areas[i_phase],
      duration = prewinder_duration,
      system=system,
    )
  
    for i_partition in range(int(partition_num_voxels)) :
      partition_prewinder = pp.make_trapezoid(
        channel='z',
        area=partition_gradient_areas[i_partition],
        duration = prewinder_duration,
        system=system,
      )
  
      for alt_te in range(2):
  
        for polarity in range(2):
          rf.phase_offset = rf_phase / 180.0 * np.pi
          ro_adc.phase_offset = rf_phase / 180.0 * np.pi
          pc_adc.phase_offset = rf_phase / 180.0 * np.pi
          rf_inc = divmod(rf_inc + rf_spoiling_inc, 360.0)[1]
          rf_phase = divmod(rf_phase + rf_inc, 360.0)[1]
    
          seq.add_block(rf)
          labels = [
            pp.make_label(type="SET", label="LIN", value=i_phase),
            pp.make_label(type="SET", label="PAR", value=i_partition),
            pp.make_label(type="SET", label="SET", value=polarity),
            pp.make_label(type="SET", label="NAV", value=1),
          ]

          #seq.add_block(pp.make_delay(pc_adc_delay), pc_adc, *labels)
          seq.add_block(pp.make_delay(pc_adc_delay))
 
          if alt_te == 1:
            seq.add_block(pp.make_delay(alt_te_delay))
     
          if polarity == 0 :
            readout_prewinder.amplitude *= -np.sign(readout_prewinder.amplitude)
            readout_gradient.amplitude *= np.sign(readout_gradient.amplitude)
          else :
            readout_prewinder.amplitude *= np.sign(readout_prewinder.amplitude)
            readout_gradient.amplitude *= -np.sign(readout_gradient.amplitude)
     
          seq.add_block(readout_prewinder, phase_prewinder, partition_prewinder)
    
          for echo in range(num_tes) :
            labels = [
              pp.make_label(type="SET", label="LIN", value=i_phase),
              pp.make_label(type="SET", label="PAR", value=i_partition),
              pp.make_label(type="SET", label="SET", value=polarity),
              pp.make_label(type="SET", label="ECO", value=(echo * 2 + alt_te)),
              pp.make_label(type="SET", label="NAV", value=0),
            ]

            if readout_gradient.amplitude < 0:
              labels.append(pp.make_label(type="SET", label="REV", value=1)) 
            else:
              labels.append(pp.make_label(type="SET", label="REV", value=0)) 
 
            seq.add_block(readout_gradient, ro_adc, *labels)
            readout_gradient.amplitude = -readout_gradient.amplitude
  
          phase_prewinder.amplitude *= -1.0
          partition_prewinder.amplitude *= -1.0
          if(readout_gradient.amplitude < 0) :
            seq.add_block(readout_spoil_gradient, phase_prewinder, partition_prewinder)
          else :
            seq.add_block(readout_spoil_gradient_rev_pol, phase_prewinder, partition_prewinder)
  
          if alt_te == 0 :
            seq.add_block(pp.make_delay(tr_delay))
          else :
            seq.add_block(pp.make_delay(tr_delay_alt))
  
          phase_prewinder.amplitude *= -np.sign(phase_prewinder.amplitude)
          partition_prewinder.amplitude *= -np.sign(partition_prewinder.amplitude)
      

  ok, error_report = seq.check_timing()
  if ok:
      print('Timing check passed successfully')
  else:
      print('Timing check failed. Error listing follows:')
      [print(e) for e in error_report]
  
  print("Segment duration (s): " + str(seq.duration()[0]))
  
  seq.write('exvivo_gre_seg_' + str(i_segment) + '.seq')
  
  spectrum = seq.calculate_gradient_spectrum(
    plot = True,
    time_range = [0, 10]
  )
  
  seq.plot(time_range=[0, 1], grad_disp='mT/m')

