# Code review: sequence generation and CI tests (2026-09-19)

A read-through of `src/ex_vivo_gre_pulseq/sequence.py` and the CI tests at
commit `2409949` (`main`), with probes run against the code. `report.py` and
`test_report.py` are out of scope. Nothing was changed.
`nix develop --command scripts/check` passed on `main` at the time of the
review: 88 tests passed, TESTS.md OK, shellcheck OK.

Each item is a finding to confirm, then fix, accept, or clarify.
"Confirmed" means a probe reproduced it.

## A. Likely errors in `sequence.py`

### A1. Matrix size can be 2 voxels too large from floating-point error

Confirmed. `encoding` (`sequence.py:96-104`) computes
`np.ceil(fov / res / 2) * 2`.

- `0.07 / 0.0007` evaluates to `100.00000000000001`, so N = 102.
  `0.14 / 0.0007` gives 202.
- The defaults are not affected (N = 68).
- The dwell calculation at line 98, `ceil(0.5 / bw / raster)`, has the same
  pattern and can add a spurious 100 ns step.
- The tests cannot catch this. `_num_voxels` in `tests/test_coverage.py:32`
  and `tests/test_kspace_encoding.py:36` repeats the same float formula.

### A2. `num_segments` larger than the number of phase lines produces empty sequences and an opaque crash

Confirmed. With 8 lines and 12 segments, `build_segments` returns 4
sequences with 0 blocks, and `write_segments` raises a bare `StopIteration`.
`segment_line_ranges` deliberately returns `range(0)` for an empty chunk
(`sequence.py:242`), but nothing downstream handles it.

### A3. `GreParams` is not validated

Confirmed.

- `echoes_per_tr=0` builds and writes files with no readouts, with no error.
- `num_segments=0` fails with numpy's "number sections must be larger than 0".
- A `tr_s` or `rf_duration_s` that is off the raster is caught only at write
  time, as "64 RASTER" errors that do not name the parameter.
- Only the TR-too-short case has a purpose-made message.

### A4. The `.seq` files have no `FOV` or `Name` definitions

Confirmed from a written file. `[DEFINITIONS]` holds only the raster times
and `TotalDuration`; `seq.set_definition` is never called. Interpreters and
recon tools commonly use `FOV` for positioning and scaling, and `Name` on
the console. Confirm whether the omission is intended.

### A5. The rounding of the TE shift depends on float noise at an exact half

Confirmed on the `matrix8` variant. `tr_timing` (`sequence.py:274`) rounds
626.5 block-raster steps with `floor(x + 0.5)`. The measured interleaved
spacings alternate 6.26 / 6.27 ms, so 626.5 was evaluated just below the
half. Which way it rounds is arbitrary, and the interleaved echo spacing is
uneven by 10 us. No test checks the spacing from ECO e to e + 1 (see C3).

## B. Design points that need confirmation

### B1. The phase-correction ADC is never played

- `phase_correction_adc` says "(not added to the sequence)".
- Its duration still reserves a 60 us delay in every TR.
- `pc_adc.phase_offset` is set on every TR (`sequence.py:384`); dead code.
- The ADC is 150 samples at 100 ns, a 15 us window at 10 MHz. Placeholder,
  or should it be played?
- TESTS.md §2.6 and the `test_spoiling.py` docstring both say the PC ADC
  phase is set, which suggests it exists in the files.

### B2. `max_slew` of 10 T/m/s, and simultaneous ramps on three axes

- 10 T/m/s is roughly 10 to 20 times below typical limits. Deliberate (eddy
  currents, vibration), or a units slip?
- In the spoiler/rewinder block, x, y and z ramp together at 9.98, 9.56 and
  9.56 T/m/s. The vector slew is about 16.8 T/m/s. The per-axis limits
  hold; a limit on the vector magnitude, or a rotated FOV on the scanner,
  would exceed 10.

### B3. No dummy TRs at the start of any file

- With the defaults, file 2 starts at LIN 34, the ky = 0 line, from thermal
  equilibrium.
- The RF-spoiling phase counter carries on across files as if there were no
  pause between them.
- Confirm this is acceptable for the recon.

### B4. The real bandwidth differs from the nominal one

The dwell time is rounded up, so the actual bandwidth is 79.92 Hz/px, not
80. The summary prints the nominal "RO BW (Hz)", and `GreParams` documents
only the nominal value.

### B5. Ambiguous names

- `min_resolution_m` is really a maximum voxel size.
- The summary's "TE Spacing" (12.66 ms) is the spacing within one TR. The
  effective interleaved spacing is 6.33 ms.
- "Min TE" is the unshifted first echo.

### B6. `ex-vivo-gre` takes no parameter options

`main` hard-codes `GreParams()`, so a variant protocol can be reported on
but cannot be written from the CLI. If out-of-repo edits are how the
protocol gets changed, state that in the README.

## C. CI and test issues

### C1. The variants are not covered where they matter

- `bw70` ("a second readout bandwidth") runs only in the timing tests. The
  readout geometry tests (ADC inside the flat top, FOV step, symmetry) do
  not run on it, and those are the tests a bandwidth change would affect.
- `segments6` runs only in the coverage tests.
- `matrix8` is excluded from the echo, spoiling and k-space tests.

### C2. The `matrix8` purpose text in TESTS.md looks stale

`TESTS.md:152` reads "A short readout, where the ADC can be longer than its
block". The readout is 12.53 ms, the same length as the other variants, and
the ADC plus dead time ends at 12525.8 us, inside the 12530 us block.

### C3. `test_te_order` checks only the ECO e to e + 2 spacing

The `test_echoes.py` docstring and TESTS.md §2.4 say that adding 1 to ECO
shifts TE by half a readout duration. That is not exactly true once the
shift is rounded (see A5), and no test checks it.

### C4. Behaviour with no test

- `sequence.main` and `_summary_lines`, the output file names, and stale
  `exvivo_gre_seg_*.seq` files left in the output directory from an earlier
  run with more segments.
- RF flip angle and duration. `analyze` ignores RF amplitude.
- Gradient and slew values against the system limits in the final files.
  The build mutates amplitudes and uses `scale_grad` after `make_trapezoid`
  has done its own check.
- The absolute value of TE. Only the consistency of TE across readouts is
  tested.
- The edge cases in A1 to A3.

### C5. Test docstrings and comments use stale "known bug" wording

Examples: "the known spoiler inconsistency below", "the known sign bug
below", "the known amplitude bug produces". These describe bugs that are
already fixed as if they were current. `test_coverage.py`'s three tests have
no docstrings, unlike every other test file.

### C6. The `_num_voxels` helper is duplicated

It appears in two test files, once annotated `-> int` and once `-> float`.
It re-implements `encoding` instead of calling it.

### C7. `scripts/check` uses `uv sync --frozen`

Drift between `pyproject.toml` and `uv.lock` is not caught. TESTS.md
documents this as an assumption; `--locked` would close the gap. Minor
items in `.github/workflows/check.yml`: actions are pinned by tag, not SHA;
no `timeout-minutes` or `concurrency`; nix and uv are not cached.

## D. Minor maintainability issues in `sequence.py`

### D1. `main` runs `check_timing` on every segment, then `write_segments` runs it again

This doubles the slowest step. On failure, `main` prints the errors and then
raises a traceback. `main` also builds all the events twice, once in
`_summary_lines` and once in `build_segments`.

### D2. Voxel counts are `np.float64`, and `Encoding` annotates them as `float`

`num_samples=136.0` is passed to `make_adc` (it is written correctly as
`136`). The code needs `int(...)` casts in several places because of this.
The fields of `ReadoutEvents` are typed `object`.

### D3. The polarity flip at `sequence.py:394-399` is hard to follow

It uses `amp *= ±np.sign(amp)`, and mutates events that are shared across
TRs. This is correct only because `add_block` copies the event. After a
flip, the event's `.area` no longer matches its amplitude.

### D4. `pyproject.toml` lists `matplotlib` as a direct dependency

Only pypulseq's plotting uses it.

## Probe values (default protocol)

For reference, from the probes run during the review:

| Quantity | Value |
|---|---|
| Matrix | 68 × 68 × 68 |
| Readout gradient | 0.638 mT/m, rise/flat/fall 70 / 12520 / 70 us |
| ADC | 136 samples, dwell 92 us, delay 74 us, 12512 us long |
| Real bandwidth | 79.92 Hz/px (nominal 80) |
| Min TE / in-TR spacing / TE shift | 7.74 ms / 12.66 ms / 6.33 ms |
| TR delay / TR delay (shifted) | 37.36 ms / 31.03 ms |
| Spoiler after positive lobe | 8.71 mT/m, 3100 us |
| Spoiler after negative lobe | 15.47 mT/m, 3100 us, slew 9.98 T/m/s |
| Max slew in spoiler block, x / y / z | 9.98 / 9.56 / 9.56 T/m/s |
