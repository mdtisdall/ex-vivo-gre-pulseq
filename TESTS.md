# Tests

This file describes each check that CI runs. CI runs `scripts/check` in the
`ci` Nix devShell on every pull request and on every push to `main`. The `ci`
devShell has only the tools that `scripts/check` uses. Run the same checks
locally with:

```bash
nix develop --command scripts/check
```

Each check below has:

- **Checks:** one statement of what the check makes sure of.
- **How:** the logic of the check, in words.
- **Assumptions:** what the check takes as true without testing it, and what
  it does not cover. A check can pass while one of its assumptions is false.

When you add, remove or change a test, update this file in the same pull
request. CI fails when a test has no entry here (see
[TESTS.md coverage](#testsmd-coverage)).

A test that fails because of a known problem in the sequence is marked
`pytest.mark.xfail(strict=True)`. Its reason names the pull request that
corrects the problem. A strict xfail fails the run when the test passes, so
the pull request that corrects the problem must remove the mark.

Terms used below:

- **Readout** is one ADC event of the image data.
- **TR type** is one of the four TRs for each pair of a phase-encode line and
  a partition-encode line: TE shift 0 or 1, and readout polarity 0 or 1.
- **Protocol variant** is a named set of sequence parameters that the tests
  build. See [Protocol variants](#protocol-variants).

Contents:

1. [Static checks](#1-static-checks)
2. [Sequence tests](#2-sequence-tests)

---

## 1. Static checks

### Dependency install

**Checks:** The locked dependencies install.

**How:** `uv sync --frozen` installs the dependencies at the exact versions in
`uv.lock`, into the project environment. Every later step uses this
environment.

**Assumptions:**

- `--frozen` reads `uv.lock` and does not compare it to `pyproject.toml`. CI
  does not fail when `pyproject.toml` has a dependency change that is not in
  `uv.lock`.
- The Python version is the one from the Nix devShell (3.12). No other version
  is tested.

### Lint

**Checks:** The Python code has no findings from the rules that ruff turns on
by default.

**How:** `ruff check` checks every Python file in the repository. The project
sets only the line length (100), so ruff uses its default rule set.

**Assumptions:**

- The rule set is ruff's default. `pyproject.toml` does not pin ruff, so an
  update of ruff in `uv.lock` can add or remove rules.
- ruff does not check the files that `[tool.ruff]` in `pyproject.toml`
  excludes, or the files that `.gitignore` ignores.
- ruff does not check types. No type checker runs in CI.

### Format

**Checks:** The Python code is formatted as `ruff format` would format it.

**How:** `ruff format --check` fails when any file would change. The line
length is 100.

**Assumptions:** The same files are excluded as for [Lint](#lint).

### Shell scripts

**Checks:** The shell scripts have no shellcheck warnings or errors.

**How:** shellcheck runs on `scripts/check` and the hook
`.claude/hooks/block-main-writes.sh`, at severity warning and above.

**Assumptions:**

- Only these two files are checked. A new shell script is not checked until
  it is added to the list in `scripts/check`.
- Info and style findings do not fail the check.

### TESTS.md coverage

**Checks:** TESTS.md has exactly one entry for each test that pytest collects,
in the section of that test's file, and no entry for a test that does not
exist.

**How:** In `scripts/check`, the pytest run writes the ID of each test that it
collects to a temporary file (option `--collected-tests-file`, from
`tests/conftest.py`), and the check reads that file (option `--collected`).
When there is no `tests/` directory, the check runs `pytest --collect-only`
itself, which lists the tests without running them. Each test is identified
by its file name and its function name. A parametrized test is one test. The
check reads TESTS.md and takes each level-4 heading that is a test name in
backticks as an entry. The entry belongs to the test file named in the
nearest level-3 heading above it. The check then reports:

- each test with no entry in its file's section;
- each entry for a test that does not exist in that file;
- each test with more than one entry;
- each entry that is not under a test file's heading.

It fails if it reports anything, if pytest cannot collect the tests, or if it
cannot read the file of test IDs or TESTS.md.

**Assumptions:**

- In `scripts/check`, the check runs after pytest. When a test fails,
  `scripts/check` stops, and the check does not run.
- Test files are identified by file name only, without the directory. The
  check fails if two test files have the same name.
- The check looks only at the headings. It does not check that an entry has
  its Checks, How and Assumptions parts, or that the text is still correct
  after a test changes.
- A level-4 heading that is not a test name in backticks is not an entry and
  is ignored.

---

## 2. Sequence tests

These tests are in `tests/`.

### Protocol variants

The tests build the sequence for these parameter sets. Each variant changes
only the listed values of `GreParams`. `tests/protocols.py` defines them.

| Variant | Changes from the defaults | Purpose |
|---|---|---|
| `default` | none | The protocol that is used on the scanner: 68 × 68 × 68, 4 files |
| `small` | `phase_fov_m` and `partition_fov_m` 0.024 (8 lines each), 2 files | All the sequence logic, in less time |
| `even_echoes` | as `small`, with `echoes_per_tr` 2 | Readout polarity and spoiler logic with an even number of echoes |
| `segments6` | as `small`, with 6 files | A segment split with a remainder |
| `matrix8` | `min_resolution_m` 0.025 (8 × 8 × 8), 2 files | A short readout, where the ADC can be longer than its block |
| `bw70` | as `small`, with `readout_bw_hzperpix` 70 | A second readout bandwidth, with a longer readout |

`tests/conftest.py` gives two session fixtures. Each one returns a function
that takes a variant name and keeps its result for the whole test session:

- `built(name)` returns the sequences that `build_segments` makes, in memory.
- `acquisition(name)` writes the sequences with `write_segments` to a
  temporary directory, reads the files again with pypulseq, and returns the
  file paths, the sequences that it read, and the result of `analyze` for
  them.

When the build, the write, the read or the analysis raises an exception, the
function raises the same exception again at each call. A test calls these
functions in its body, so a strict xfail mark applies to the exception.

### 2.1 Sequence analysis (`test_seq_analysis.py`)

These tests check `ex_vivo_gre_pulseq.seq_analysis.analyze` against sequences
built by hand in the test file, not against sequences from `build_segments`.
They rely on these conventions of the module. K-space and gradient moment are
zero at the excitation centre of the current TR (the centre of the RF pulse,
not the start of its block), and only run forward from there: gradient area
in the RF pulse's own block before that centre is ignored. An ADC sample's
time is the block start plus the ADC delay plus the sample number plus a half,
times the dwell time. A block's label values apply to that block's own ADC,
before any later block is considered. Only trapezoid gradients are supported.

#### `test_single_positive_readout_matches_hand_calculation`

**Checks:** A readout's k-space, timing, gradient and label fields match a
hand calculation for one TR with a prewinder and a single positive readout.

**How:** Builds a sequence with an RF block, an x/y/z prewinder block, and a
readout block with an x trapezoid, an ADC with a delay, and LIN/PAR/ECO/REV
labels. Computes the expected k-space position at the first and last ADC
sample, the echo time, the fractional sample at which kx crosses zero, and
the ADC and gradient timing fields by hand, from the block timings and
trapezoid areas, and compares them to the `Readout` that `analyze` returns.

**Assumptions:** The hand calculation assumes the pypulseq conventions this
suite confirms independently in
[`test_k_first_and_k_last_match_pypulseq_calculate_kspace`](#test_k_first_and_k_last_match_pypulseq_calculate_kspace).

#### `test_bipolar_second_echo_reverses_kx_sign_and_shifts_te`

**Checks:** A second, negative readout placed directly after the first in the
same TR gets the correct k-space, echo time and zero-crossing sample, and its
readout polarity is the opposite of the first readout's.

**How:** Reuses the sequence from
[`test_single_positive_readout_matches_hand_calculation`](#test_single_positive_readout_matches_hand_calculation),
which has a negative readout block right after the positive one. Checks by
hand calculation that the first readout's k-space goes from negative to
positive and the second readout's goes from positive to negative, and checks
the second readout's te_s and kx_zero_sample by hand calculation.

**Assumptions:** Same as
[`test_single_positive_readout_matches_hand_calculation`](#test_single_positive_readout_matches_hand_calculation).

#### `test_readout_with_no_kx_zero_crossing_has_none_te_and_sample`

**Checks:** A readout whose kx never reaches zero gets `te_s` and
`kx_zero_sample` equal to `None`, instead of a wrong value.

**How:** Builds a sequence whose prewinder already moves kx away from zero by
more than the readout gradient's own area, so kx has the same sign for the
whole readout block, including its ramps. Checks the k-space at the first and
last sample by hand calculation, and that `te_s` and `kx_zero_sample` are
`None`.

**Assumptions:** None beyond the conventions stated above.

#### `test_two_trs_have_correct_bookkeeping`

**Checks:** `Tr.start_s`, `duration_s`, `rf_phase_rad`, `end_moment` and
`readout_indices` are correct for two TRs in one file, one of which has a
spoiler block and a delay block, and that the last TR's duration reaches the
end of the file.

**How:** Builds a sequence with RF, readout, spoiler and delay blocks for the
first TR, and RF and readout blocks for the second. Computes each TR's start
and duration from the block durations by hand, and each TR's end_moment as
the gradient area, on each axis, from that TR's excitation centre to the end
of the TR, by hand, from the trapezoid areas. Also checks that each readout's
`adc_phase_rad` and `block_index` are correct, and that `block_index` counts
from 1.

**Assumptions:** None beyond the conventions stated above.

#### `test_tr_index_continues_and_labels_reset_across_files`

**Checks:** `Tr.tr_index` counts across files without resetting, while labels
and `block_index` reset at the start of each file, and `Acquisition.label_names`
lists only the labels touched in each file.

**How:** Builds two one-TR, one-readout sequences. The first file increments
the LIN label twice and sets PAR; the second file sets ECO and REV only.
Checks that the second file's TR has `tr_index` 1, that its readout's
`block_index` is the same as the first file's (both count from 1 within their
own file), that its readout's labels are exactly `{ECO, REV}` with no trace
of LIN or PAR, and that `label_names` has one entry per file with the right
label names.

**Assumptions:** None beyond the conventions stated above.

#### `test_gradient_area_before_excitation_centre_is_ignored`

**Checks:** Gradient area in the RF pulse's own block, before the excitation
centre, does not count toward the moment, while area after the centre does.

**How:** Builds a single block that holds both the RF pulse and an x
trapezoid whose flat top straddles the RF's excitation centre. Computes by
hand the area of the part of the trapezoid before the centre and the part
after it, and checks that the TR's `end_moment` equals only the after-centre
part.

**Assumptions:** None beyond the conventions stated above.

#### `test_adc_before_first_rf_raises_value_error`

**Checks:** An ADC in a file before that file's first RF block raises
`ValueError`.

**How:** Builds a sequence whose only block is an ADC, with no RF anywhere in
the file, and checks that `analyze` raises `ValueError`.

**Assumptions:** None beyond the conventions stated above.

#### `test_gradient_before_first_rf_is_ignored`

**Checks:** A gradient block before a file's first RF block does not
contribute to the k-space of a readout later in the same file.

**How:** Builds a sequence with a large x trapezoid before any RF, then an RF
block, then a readout block with no prewinder. Computes by hand the k-space
at the first and last ADC sample assuming the pre-RF gradient is ignored, and
checks the readout against that. The pre-RF gradient's own area is chosen
large enough that, if it were not ignored, the check would fail by an amount
much bigger than the tolerance.

**Assumptions:** None beyond the conventions stated above.

#### `test_k_first_and_k_last_match_pypulseq_calculate_kspace`

**Checks:** `k_first` and `k_last` agree with pypulseq's own
`Sequence.calculate_kspace()` for a sequence with two readouts in one TR.

**How:** Reuses the sequence from
[`test_single_positive_readout_matches_hand_calculation`](#test_single_positive_readout_matches_hand_calculation).
Calls `seq.calculate_kspace()` and compares its `k_traj_adc` column at each
readout's first and last sample to that readout's `k_first` and `k_last`.

**Assumptions:** Confirmed by reading
`pypulseq/Sequence/sequence.py`: `calculate_kspace()` zeroes the trajectory at
each RF classed as an excitation (no `use` attribute, or `use` of
"excitation" or "undefined"), at the time `rf_times()` computes for it, which
is block start plus `rf.delay` plus `pp.calc_rf_center(rf)[0]` -- the same
excitation centre this module uses. It samples the trajectory at the times
`adc_times()` computes, which are block start plus `adc.delay` plus the
sample number plus a half, times the dwell time -- the same per-sample time
this module uses. Its `k_traj_adc` rows are the gradient channels in the
fixed order x, y, z, and its columns are ADC samples in sequence order. This
check does not cover sequences with refocusing pulses or `soft_delay`
extensions, which this test suite does not build.

#### `test_analyze_matches_after_write_and_read_back`

**Checks:** Writing a sequence to a `.seq` file and reading it back with
pypulseq does not change what `analyze` computes, other than the loss of
precision the file format itself introduces.

**How:** Reuses the sequence from
[`test_single_positive_readout_matches_hand_calculation`](#test_single_positive_readout_matches_hand_calculation),
writes it to a file in `tmp_path`, reads it back into a new `Sequence`, runs
`analyze` on both, and compares every field of every `Readout` and `Tr`
between the two, with a tolerance loose enough for the amplitude and phase
precision that `seq.write` stores.

**Assumptions:** The times in the hand-made sequence are all whole multiples
of 10 us, and `seq.write` stores times as whole microseconds, so this check
does not cover a time that is not a whole number of microseconds.

### 2.2 K-space encoding (`test_kspace_encoding.py`)

These tests check that a readout's k-space position, as `analyze` computes it from
the written and read-back sequence, matches the position that its own LIN or PAR
label claims. They run on the `default`, `small` and `even_echoes` variants, through
the `acquisition` fixture, so they check the files the scanner actually loads, not
the sequence still in memory.

Both tests use a tolerance of one thousandth of the k-space step between neighbouring
lines on their axis: `1e-3 / phase_fov_m` for ky, `1e-3 / partition_fov_m` for kz. The
step itself is `1 / fov_m`. This tolerance sits between two known, unrelated sources
of error. Writing a sequence to a `.seq` file and reading it back shifts a correctly
encoded k value by a small amount, because pypulseq writes trapezoid amplitudes with
6 significant digits, up to about 3.3e-4 1/m at the edge of k-space. The sign bug
described below shifts a wrongly encoded k value by at least two full k-space steps,
since it flips the sign of the encoding gradient. One thousandth of a k-space step is
more than 10 times the round-trip error and far below the smallest sign-bug error, on
every variant these tests run, so the tolerance tells a round-trip rounding error
apart from a genuinely wrong k value.

Both tests passed for the first time when the phase and partition rewinders became
separate gradient events. Before that, a sign bug gave most readouts of a LIN or PAR
index above the middle of its axis the negative of the intended ky or kz, and both
tests were expected failures.

#### `test_ky_matches_lin`

**Checks:** Every readout's ky at the first and last ADC sample matches the position
its LIN label claims, for the `default`, `small` and `even_echoes` variants.

**How:** For each readout, computes the expected ky as `(LIN - Ny / 2) / phase_fov_m`,
where `Ny` is `2 * ceil(phase_fov_m / min_resolution_m / 2)`, the phase matrix size
that `encoding` in `sequence.py` computes. Compares that to `k_first` and `k_last` on
the ky axis, with the tolerance described above, `1e-3 / phase_fov_m` (0.005 1/m for
`default`, about 0.0417 1/m for `small` and `even_echoes`). Calls `acquisition(variant)`
in the test body. On failure, reports the number of readouts that disagree, out of the
total, and the LIN, ECO, expected ky and actual ky of the first few.

**Assumptions:** The expected-ky formula matches the phase-encode gradient areas that
`encoding` computes, read from the source, not confirmed against an independent
calculation of the gradient waveform.

#### `test_kz_matches_par`

**Checks:** Every readout's kz at the first and last ADC sample matches the position
its PAR label claims, for the `default`, `small` and `even_echoes` variants.

**How:** Same as
[`test_ky_matches_lin`](#test_ky_matches_lin), on the PAR label and the kz axis
instead of LIN and ky: expected kz is `(PAR - Nz / 2) / partition_fov_m`, with `Nz`
computed from `partition_fov_m` the same way as `Ny`, and the tolerance is
`1e-3 / partition_fov_m`.

**Assumptions:** Same as
[`test_ky_matches_lin`](#test_ky_matches_lin).

### 2.3 Coverage and labels (`test_coverage.py`)

These tests check that the segment files of an acquisition together cover k-space exactly
once, and that every readout's labels stay in range. They run on the `default`, `small`,
`even_echoes` and `segments6` variants, through the `acquisition` fixture, so they check the
files the scanner actually loads.

The `segments6` cases passed for the first time when `segment_line_ranges` in
`sequence.py` began to split the lines with `numpy.array_split`. Before that it computed a
per-segment line count with `ceil`, and `build_segments` raised `IndexError` for a segment
count that does not divide the line count.

Labels are integers and round-trip through a `.seq` file exactly, so none of these tests use a
tolerance.

#### `test_each_readout_key_once`

**Checks:** Across all files of a variant, each (LIN, PAR, ECO, REV) combination of labels
appears on exactly one readout, and the set of combinations that appear is exactly the full
grid: LIN 0 to Ny - 1, PAR 0 to Nz - 1, ECO 0 to 2 * echoes_per_tr - 1, REV 0 or 1.

**How:** Computes Ny and Nz from `run.params` as `2 * ceil(fov_m / min_resolution_m / 2)`, the
same formula `encoding` in `sequence.py` uses, with `phase_fov_m` for Ny and
`partition_fov_m` for Nz. Builds the expected set of (LIN, PAR, ECO, REV) combinations from
those sizes and `echoes_per_tr`, counts how many readouts have each combination that actually
occurs, and fails if any expected combination is missing, any combination occurs more than
once, or any combination outside the expected set occurs. On failure, reports the counts of
duplicate, missing and extra combinations, out of the number expected, and a few examples of
each. Calls `acquisition(variant)` in the test body.

**Assumptions:** The expected-grid formula matches the phase and partition matrix sizes that
`encoding` computes, read from the source, not confirmed against an independent calculation.

#### `test_files_hold_contiguous_lines`

**Checks:** Every LIN value appears in exactly one file. Each file's LIN values form one
contiguous run, the files are in increasing LIN order with no gap and no overlap between
them, and together they cover 0 to Ny - 1.

**How:** Groups the readouts of a variant by `file_index` and collects the set of LIN values
in each file. Fails if the same LIN value appears in more than one file, if a file's LIN
values are not one contiguous range, if one file's range does not end exactly where the next
file's range begins, or if the files together do not cover 0 to Ny - 1. On failure, reports
the number of problems found, out of the number of files, and a few examples. Calls
`acquisition(variant)` in the test body.

**Assumptions:** Same as
[`test_each_readout_key_once`](#test_each_readout_key_once), for the value of Ny.

#### `test_label_ranges`

**Checks:** For every readout, LIN is in 0 to Ny - 1, PAR is in 0 to Nz - 1, ECO is in 0 to
2 * echoes_per_tr - 1, REV is 0 or 1, and NAV is 0.

**How:** Computes Ny, Nz and the ECO range the same way as
[`test_each_readout_key_once`](#test_each_readout_key_once), then checks every readout's
labels against those ranges and against REV and NAV directly. On failure, reports the number
of readouts with an out-of-range label, out of the total, and the labels of a few of them.
Calls `acquisition(variant)` in the test body.

**Assumptions:** Same as
[`test_each_readout_key_once`](#test_each_readout_key_once).

### 2.4 Echoes and labels (`test_echoes.py`)

These tests check the echo times and the readout polarity and set labels of the
readouts that `analyze` reports, on the `default`, `small` and `even_echoes` variants,
through the `acquisition` fixture, so they check the files the scanner actually loads.

Each TR acquires `echoes_per_tr` readouts with alternating gradient polarity. Each
(phase, partition) line is acquired in four TRs: two TE shifts (the second shifted
later by half a readout duration) times two starting polarities. The ECO label is
`2 * echo + alt_te`, so ECO counts the interleaved echo times in order.

The TE tests use an absolute tolerance of 1e-7 s on `te_s` and on differences of
`te_s`. This sits between two unrelated things. `acquisition()` writes the sequence to
a `.seq` file and reads it back, and an earlier measurement of that round trip found
that it changes `te_s` by at most 1.2e-8 s. The echoes in a TR are spaced by half a
readout gradient duration, which is milliseconds for every variant tested here, almost
five orders of magnitude above the tolerance. So 1e-7 s is comfortably above the
round-trip noise and far below any real difference in echo time.

#### `test_one_te_per_echo`

**Checks:** All readouts that share an ECO value have the same `te_s`, within the
tolerance above, for the `default`, `small` and `even_echoes` variants.

**How:** Groups the readouts of `acquisition(variant)` by their ECO label and compares
every `te_s` in a group to the first one in that group. On failure, reports the number
of readouts that disagree, out of the total, and the ECO, actual and expected `te_s`
of the first few.

**Assumptions:** None beyond the conventions of `seq_analysis.py`.

#### `test_te_order`

**Checks:** `te_s` increases with ECO, and for every ECO value e where e + 2 also
exists, the difference between the two `te_s` values equals the readout gradient
duration (`gx_duration_s`) of those readouts, within the tolerance above, for the
`default`, `small` and `even_echoes` variants.

**How:** Takes one `te_s` and one `gx_duration_s` per ECO value from
`acquisition(variant)`, checks that `te_s` strictly increases from each ECO value to
the next, and checks that `te_s` at ECO `e + 2` minus `te_s` at ECO `e` equals
`gx_duration_s` at ECO `e`, within the tolerance. On failure, reports the ECO pairs
that fail either check.

**Assumptions:** None beyond the conventions of `seq_analysis.py`.

#### `test_rev_matches_gradient_sign`

**Checks:** REV is 1 exactly when `gx_amplitude` is negative, and 0 exactly when it is
positive, for every readout of the `default`, `small` and `even_echoes` variants.

**How:** Compares each readout's REV label to the sign of its `gx_amplitude` in
`acquisition(variant)`. On failure, reports the number of readouts that disagree, out
of the total, and the REV and `gx_amplitude` of the first few.

**Assumptions:** None beyond the conventions of `seq_analysis.py`.

#### `test_no_set_label`

**Checks:** No file uses the SET label, for the `default`, `small` and `even_echoes`
variants.

**How:** Checks that `"SET"` is not in any entry of `Acquisition.label_names` for
`acquisition(variant)`. On failure, reports the number of files that use SET, out of
the total, and their indices.

**Assumptions:** None beyond the conventions of `seq_analysis.py`.

This test passed for the first time when the SET label was removed from
`readout_labels` in `sequence.py`. The sequence used to set SET to the TR's starting
polarity, which carries no information that ECO and REV do not already give between
them.

### 2.5 Readout geometry (`test_readout.py`)

These tests check the geometry of the readout gradient and its ADC, as `analyze`
computes it from the written and read-back sequence: that the ADC samples only the
flat top of the readout gradient, that the k-space step between neighbouring ADC
samples gives the intended field of view, and that positive and negative readouts are
symmetric about k = 0. They run on the `default`, `small` and `matrix8` variants,
through the `acquisition` fixture, so they check the files the scanner actually loads,
not the sequence still in memory. `acquisition(variant)` is called in each test body,
not in a fixture, so a strict xfail mark on a test applies even when `acquisition`
itself raises.

The `default` and `small` cases passed for the first time when `readout_events` in
`sequence.py` began to size the readout gradient from the real ADC duration. Before
that, the dwell time was rounded up to the ADC raster time while the flat top and the
gradient amplitude came from the unrounded bandwidth, so the ADC ran about 6 us past
each end of the flat top and the field of view was about 0.1% off.

The `matrix8` cases are still expected failures, and are marked
`pytest.mark.xfail(strict=True, reason="Phase 14: TE shift delay off the block
raster")`. That variant's readout gradient lasts 12530 us, and `tr_timing` shifts the
second TE by half of it, 6265 us, which is not a whole number of block raster steps, so
pypulseq's `Sequence.write` refuses the file. A later pull request rounds that delay to
the raster and removes these marks.

#### `test_adc_inside_flat_top`

**Checks:** Every readout's ADC samples only the flat top of its readout gradient:
`adc_start_s >= gx_flat_start_s` and `adc_end_s <= gx_flat_end_s`, for the `default`,
`small` and `matrix8` variants.

**How:** For each readout, compares `adc_start_s` and `adc_end_s` to `gx_flat_start_s`
and `gx_flat_end_s`, with an absolute tolerance of 1e-9 s. `acquisition()` writes the
sequence to a `.seq` file and reads it back, and pypulseq stores block times as whole
microseconds, so a correctly sized ADC lines up with the flat top to within a fraction
of a microsecond; 1 ns is far below that and far below the 6 us overrun at each end
that the sizing bug fixed in #13 produced. On failure, reports how many readouts overrun
the flat top and by how much the worst readout overruns each end. Expected to fail
(xfail) for `matrix8`, whose file pypulseq refuses to write (see above).

**Assumptions:** None beyond the conventions of `analyze` stated in
[2.1](#21-sequence-analysis-test_seq_analysispy).

#### `test_k_step_matches_fov`

**Checks:** Every readout's k-space step per sample, `(k_last[0] - k_first[0]) /
(num_samples - 1)`, has magnitude `1 / (2 * readout_fov_m)`, for the `default`, `small`
and `matrix8` variants.

**How:** For each readout, compares the magnitude of that step to
`1 / (2 * readout_fov_m)`, with a relative tolerance of 1e-5. pypulseq writes trapezoid
amplitudes with 6 significant digits, which limits a correctly sized amplitude's
round-trip precision to a relative error of at most about 5e-7; 1e-5 is about 20 times
that, so it comfortably passes a correctly sized readout while still catching the
~0.1% field-of-view error that the amplitude bug fixed in #13 produced. On failure, reports
how many readouts disagree, out of the total, and the worst relative error found.
Expected to fail (xfail) for `matrix8`, whose file pypulseq refuses to write (see above).

**Assumptions:** None beyond the conventions of `analyze` stated in
[2.1](#21-sequence-analysis-test_seq_analysispy).

#### `test_kx_zero_sample_symmetric`

**Checks:** Positive and negative readouts are symmetric about k = 0: for every
readout with a `kx_zero_sample`, `kx_zero_sample` on a positive readout and
`num_samples - 1 - kx_zero_sample` on a negative readout all equal the same value, for
the `default`, `small` and `matrix8` variants.

**How:** For each readout with a `kx_zero_sample` (not `None`), computes that value or
its mirror image, depending on the sign of `gx_amplitude`, and checks that every one of
these values is within 1e-3 of a sample of the first. An earlier measurement found that
writing a sequence to a `.seq` file and reading it back moves `kx_zero_sample` by at
most about 1.3e-4 of a sample, so 1e-3 is about 8 times that round-trip error. On
failure, reports the common value taken from the first readout compared, how many
readouts were compared, and the worst deviation from that value. Passes for `default`
and `small` (the common value is about 67.5 samples). Expected to fail (xfail) for
`matrix8`, whose file pypulseq refuses to write (see above).

**Assumptions:** None beyond the conventions of `analyze` stated in
[2.1](#21-sequence-analysis-test_seq_analysispy).

### 2.6 Spoiling (`test_spoiling.py`)

These tests check that the sequence is RF-spoiled: every TR ends at the same
gradient moment on the readout axis, the phase- and partition-encode
gradients are fully rewound by the end of the TR, and the RF phase follows
the quadratic spoiling schedule that the ADC phase tracks. They run on the
`default`, `small` and `even_echoes` variants, through the `acquisition`
fixture, so they check the files the scanner actually loads, not the
sequence still in memory.

The builder increases an increment by `rf_spoiling_inc_deg` (117 degrees)
after every TR and adds it to a running RF phase, so TR n, counting from 0
across every file of a variant, gets RF phase `117 * n * (n + 1) / 2`
degrees, modulo 360. It sets the same phase on the excitation RF, the
readout ADC and the phase-correction ADC.

The gradient-moment tests use a tolerance of 1e-2 1/m. Writing a sequence to
a `.seq` file and reading it back shifts a correctly spoiled or rewound
moment by a small amount, because pypulseq writes trapezoid amplitudes with
6 significant digits; an earlier measurement found this round trip changes a
TR's end moment by up to 8.7e-4 1/m. 1e-2 1/m is more than 10 times that
round-trip error, and far below the roughly 1.9 1/m gap between the two
values the known spoiler inconsistency below produces, so the tolerance
tells the two apart. The phase tests use a tolerance of 1e-5 rad, compared
modulo 2*pi. The same round trip changes a TR's RF phase by up to 4.9e-6
rad, because pypulseq also writes RF and ADC phase with 6 significant
digits; 1e-5 rad is about twice that round-trip error.

#### `test_readout_moment_same_every_tr`

**Checks:** Every TR ends at the same gradient moment on the readout (x)
axis, for the `default`, `small` and `even_echoes` variants.

**How:** Compares every TR's `end_moment[0]` to the first TR's, within the
1e-2 1/m tolerance described above. On failure, reports the number of TRs
that disagree, out of the total, and the range of values found. Calls
`acquisition(variant)` in the test body.

**Assumptions:** `end_moment[0]` is the gradient moment on x from the
excitation centre to the end of the TR, as `analyze` computes it, not
confirmed against an independent calculation of the gradient waveform.

This test passed for the first time when `spoiler_events` in `sequence.py`
began to size each readout spoiler from the k-space position after the echo
train. Before that, the two spoilers were multiples of the readout gradient's
flat-top area, while the k-space position after the echo train is half of the
full readout area including its ramps, so the end moment on x took two values
about 0.2% apart.

#### `test_phase_and_partition_rewound`

**Checks:** Every TR's phase-encode (y) and partition-encode (z) gradient
moment is 0 at the end of the TR, for the `default`, `small` and
`even_echoes` variants.

**How:** Checks `end_moment[1]` and `end_moment[2]` of every TR against 0,
within the 1e-2 1/m tolerance described above. On failure, reports the
number of TRs that disagree, out of the total, and the first few. Calls
`acquisition(variant)` in the test body.

**Assumptions:** Same as
[`test_readout_moment_same_every_tr`](#test_readout_moment_same_every_tr),
for `end_moment[1]` and `end_moment[2]`.

#### `test_rf_phase_quadratic`

**Checks:** Every TR's RF phase follows the quadratic spoiling schedule, for
the `default`, `small` and `even_echoes` variants.

**How:** For each TR, computes the expected phase as
`117 * n * (n + 1) / 2` degrees, modulo 360, converted to radians, where n
is the TR's `tr_index` and 117 is read from
`run.params.rf_spoiling_inc_deg`, not written as a literal. Compares that to
`rf_phase_rad`, modulo 2*pi, within the 1e-5 rad tolerance described above.
On failure, reports the number of TRs that disagree, out of the total, and
the first few. Calls `acquisition(variant)` in the test body.

**Assumptions:** The expected-phase formula matches the RF phase update in
`build_segments` in `sequence.py`, read from the source, not confirmed
against an independent calculation.

#### `test_adc_phase_follows_rf`

**Checks:** Every readout's ADC phase equals its own TR's RF phase, for the
`default`, `small` and `even_echoes` variants.

**How:** For each readout, compares `adc_phase_rad` to the `rf_phase_rad` of
the TR with the same `tr_index`, modulo 2*pi, within the 1e-5 rad tolerance
described above. On failure, reports the number of readouts that disagree,
out of the total, and the first few. Calls `acquisition(variant)` in the
test body.

**Assumptions:** None beyond that `tr_index` on a `Readout` and a `Tr`
identify the same TR, which `analyze` guarantees by construction.

### 2.7 Timing and raster (`test_timing.py`)

These tests check that pypulseq's own timing rules hold for the built sequence: that
`check_timing` passes, that every block duration is a whole number of block raster steps,
and that every TR lasts exactly the requested TR. They also check that a TR too short for
the echo train fails with a message a user can act on, and that `write_segments` refuses a
sequence with a timing error before it writes a file.

`test_timing_check_passes` and `test_block_durations_on_raster` run on the `default`,
`small`, `even_echoes`, `matrix8` and `bw70` variants, through the `built` fixture, so they
check the sequence still in memory, before it is written to a `.seq` file.
`test_tr_duration` runs on the same variants, through the `acquisition` fixture, so it
checks the TR durations of the written and read-back files. `built(variant)` and
`acquisition(variant)` are called in each test body, not in a fixture, so a strict xfail
mark applies even when the fixture itself raises.

The `matrix8` case of all three is an expected failure, marked
`pytest.mark.xfail(strict=True, reason="Phase 14: timing")`. That variant's readout
gradient lasts 12530 us, and `tr_timing` in `sequence.py` shifts the second TE by half of
that, 6265 us, which is not a whole number of the 10 us block raster. In memory, the delay
block built from that shift is off the raster, so `check_timing` and the raster check both
find it directly. Writing the file calls pypulseq's own `Sequence.write`, which asserts
that every block duration is a whole number of the raster and raises `AssertionError` for
`matrix8`, so `acquisition` re-raises that same error when `test_tr_duration` calls it. A
later pull request rounds that delay to the raster and removes these marks.

`test_short_tr_raises` and `test_write_refuses_timing_errors` are single, unparametrized
tests, each an expected failure now for its own reason, marked the same way.

#### `test_timing_check_passes`

**Checks:** pypulseq's own `check_timing` reports no error for every in-memory sequence
that `built(variant)` returns, for the `default`, `small`, `even_echoes`, `matrix8` and
`bw70` variants.

**How:** Calls `seq.check_timing()` on every sequence `built(variant)` returns. On
failure, reports the number of files with an error, the number of errors in each, and a
count of those errors by `error_type`, instead of the full error listing, which can run to
thousands of lines. Expected to fail (xfail) for `matrix8`.

**Assumptions:** None beyond `check_timing` itself being a correct implementation of
pypulseq's timing rules.

#### `test_block_durations_on_raster`

**Checks:** Every block duration of every in-memory sequence from `built(variant)` is a
whole number of `seq.system.block_duration_raster` (10 us) steps, for the `default`,
`small`, `even_echoes`, `matrix8` and `bw70` variants.

**How:** For each block, divides its duration by `block_duration_raster` and compares the
result to the nearest whole number, within `1e-6` of a step. This matches the tolerance
pypulseq's own `check_timing` uses for the same comparison (`div_check` in
`pypulseq/check_timing.py` treats a step within `1e-6` of a whole number as on-raster), so
this test finds exactly the blocks that pypulseq's own check would flag. On failure,
reports how many blocks are off the raster, out of the total, and up to 5 examples with
their duration in us. Expected to fail (xfail) for `matrix8`.

**Assumptions:** None beyond `seq.block_durations` and `seq.system.block_duration_raster`
correctly reflecting the block timing pypulseq stores.

#### `test_tr_duration`

**Checks:** Every TR in `acquisition(variant).analysis.trs` lasts `params.tr_s`, for the
`default`, `small`, `even_echoes`, `matrix8` and `bw70` variants.

**How:** Compares each TR's `duration_s` to `run.params.tr_s`, with an absolute tolerance
of `1e-7` s. `build_segments` computes the TR delay so that the block durations of one TR
add up to `tr_s`, and a correctly built sequence stores every block duration as a whole
number of the 10 us block raster (see
[`test_block_durations_on_raster`](#test_block_durations_on_raster)), so a correctly built
TR matches `tr_s` to within a fraction of that 10 us step, far better than this tolerance.
On failure, reports how many TRs disagree, out of the total, and the worst absolute error
found, in us. Expected to fail (xfail) for `matrix8`, because `acquisition("matrix8")`
raises `AssertionError` from pypulseq's own `Sequence.write` before any TR can be measured.

**Assumptions:** None beyond `Tr.duration_s` correctly reflecting the sum of the TR's
block durations, which `seq_analysis.py` computes from `analyze`'s own conventions.

#### `test_short_tr_raises`

**Checks:** `build_segments(GreParams(tr_s=0.02))` raises `ValueError`, with a message
that contains "TR", so a user who hits this can tell that TR is the problem.

**How:** Calls `build_segments` with a TR of 20 ms, too short for the default echo train,
inside `pytest.raises(ValueError)`, and checks that `"TR"` is in the exception's message.

**Assumptions:** None. Today the delay pypulseq computes for a TR this short is negative,
and reaches `pypulseq.make_delay`, which raises `ValueError("Delay -22.64 ms is
invalid")`: a `ValueError`, but with a message that does not mention TR. This is an
expected failure (xfail) until `sequence.py` checks TR itself and raises its own, clearer
message.

#### `test_write_refuses_timing_errors`

**Checks:** `write_segments` raises `ValueError`, and writes no `.seq` file, for a
sequence that pypulseq's own `check_timing` reports an error for, even when every block
duration is already a whole number of the block raster, so pypulseq's own `Sequence.write`
does not refuse the file on its own.

**How:** Builds a single block with an ADC event whose `delay` is set to 0.0, below the
system's 10 us ADC dead time, before the block is added. pypulseq's block library always
stores an ADC delay of at least the dead time, so the delay used to size the block when it
was added (0.0, before the clamp) and the delay `check_timing` reads back from the library
afterwards (10 us, the clamped value) disagree. `check_timing` reports this as a
BLOCK_DURATION_MISMATCH error and a POST_ADC_DEAD_TIME error, and the block's own stored
duration is still exactly 2 block raster steps, so plain `seq.write` accepts the file, with
only a warning printed. The test confirms all three of these first (`check_timing` reports
an error, the block's stored duration is on the raster, and plain `seq.write` accepts the
file without raising), then checks that `write_segments` raises `ValueError` and that no
`.seq` file exists in `tmp_path` afterwards.

**Assumptions:** None beyond pypulseq's `register_adc_event` continuing to clamp a
registered ADC's delay to at least the system's ADC dead time. Today `write_segments` runs
no timing check of its own before it calls `seq.write` for each sequence, so it accepts
this file too: this is an expected failure (xfail) until `write_segments` checks timing
itself.

### 2.8 Review report (`test_report.py`)

These tests check `ex_vivo_gre_pulseq.report`, the module behind the
`ex-vivo-gre-report` command, which builds the sequence, writes and reads
back its files, analyses them, and writes one self-contained HTML page with
an "Acquisition summary" card and an "Echo and polarity map" card (a
kx-vs-time chart and an ECO/polarity table for the four TR types that
acquire the first phase and partition line). The point of the report is to
compare the numbers it prints on two git branches. Rather than the
`acquisition` fixture, these tests call `report.build_report_data` directly
on a small variant, `GreParams(phase_fov_m=0.024, partition_fov_m=0.024,
num_segments=2)` (the same parameters as the `small` protocol variant),
since `report.py` runs its own build/write/read-back/analyze pipeline and
does not take an already-analysed sequence.

#### `test_report_data_matches_analysis`

**Checks:** `build_report_data` on the small variant returns a TE list of
the length `2 * echoes_per_tr`, the same number of files as `write_segments`
wrote, a measured TR range that matches the TRs `analyze` reports, and an
ADC-inside-flat-top flag that matches an independent computation from
`analyze`'s output.

**How:** Uses the `acquisition` fixture's `"small"` variant (defined with
the same parameters) to get an independent `analyze` result, and separately
calls `report.build_report_data` with the same `GreParams`. Compares the
length of `data.echoes.te_ms` and `data.echoes.eco_values` to
`2 * echoes_per_tr`, `data.protocol.num_files` to the number of paths
`write_segments` returned, `data.timing.tr_measured_min_s` and
`tr_measured_max_s` to the min and max of `tr.duration_s` over
`run.analysis.trs`, and `data.checks.adc_inside_flat_top_all` to a flag
computed by hand from `run.analysis.readouts`, the same way
`tests/test_readout.py`'s `test_adc_inside_flat_top` does, with the same
1e-9 s tolerance.

**Assumptions:** The small variant's `GreParams` matches
`tests/protocols.py`'s `"small"` entry exactly; if the two drift apart, the
two builds are no longer of the same protocol.

#### `test_main_writes_self_contained_html`

**Checks:** `report.main` writes an HTML file that starts with
`<!DOCTYPE html>`, contains the sequence name and every TE value it
computed, and has no `http://` or `https://` reference, for the small
variant.

**How:** Calls `report.main` with an output path and `--phase_fov_m`,
`--partition_fov_m` and `--num_segments` set to the small variant's values,
then reads the written file back as text. Checks the file starts with the
doctype and contains `report.SEQUENCE_NAME`. Separately calls
`report.build_report_data` on the same parameters and checks that each of
its `echoes.te_ms` values, formatted the same way the report itself formats
them (3 decimal digits, comma thousands separator), appears in the file.
Checks that neither `"http://"` nor `"https://"` appears anywhere in the
file, since the report must be self-contained.

**Assumptions:** The report formats a TE value with 3 decimal digits, read
from `report.py`'s own formatting helper, not otherwise guaranteed by an
interface; if that formatting changes, this test's expected string must
change with it.

#### `test_cli_override_changes_echo_count`

**Checks:** A `--echoes_per_tr` command-line override reaches the report:
the TE values written to the page are those of the overridden protocol, not
the small variant's own `echoes_per_tr`.

**How:** Calls `report.main` with the small variant's parameters plus
`--echoes_per_tr 2`, then separately calls `report.build_report_data` with
`echoes_per_tr=2` and with the small variant's own `echoes_per_tr`, and
checks that the two calls produce a different number of TE values. Checks
that every TE value from the overridden call, formatted the same way as in
`test_main_writes_self_contained_html`, appears in the written file.

**Assumptions:** The small variant's own `echoes_per_tr` differs from 2 (it
is 3, from `GreParams`'s default), so the two calls are expected to differ.

#### `test_echo_polarity_traces_cover_four_tr_types`

**Checks:** The echo/polarity chart's data has exactly four traces (the four
TR types that acquire the first (LIN, PAR) line), and each trace has
`echoes_per_tr` echo markers and `echoes_per_tr` readout indices, one per
lobe of that TR.

**How:** Calls `report.build_report_data` on the small variant and checks
`len(data.echo_polarity.traces) == 4`, and for each trace,
`len(trace.echo_t_ms)` and `len(trace.readout_indices)` both equal
`run.params.echoes_per_tr` (from the `acquisition` fixture's `"small"`
variant, used only for `run.params`).

**Assumptions:** None beyond `_SMALL_PARAMS`/`"small"` staying in sync
(shared with the other tests in this file).

#### `test_echo_polarity_trace_kx_matches_analysis`

**Checks:** For every readout of the four charted TRs, the chart's kx value
at that readout's first and last ADC sample time equals
`Readout.k_first[0]` and `k_last[0]` from an independent `analyze` call,
within 1e-6 1/m.

**How:** Calls `report.build_report_data` on the small variant. For each
trace and each of its `readout_indices`/`sample_kx_per_m` pairs, looks up
the same-index readout in the `acquisition` fixture's `"small"` variant
(`run.analysis.readouts`) and compares with `pytest.approx(..., abs=1e-6)`.
Also checks the total number of readouts compared is `4 * echoes_per_tr`,
so the loop did not silently check zero readouts.

**Assumptions:** `report.build_report_data`'s own build/write/read-back
pipeline produces the same `Acquisition.readouts` order and values (up to
float round-off) as the `acquisition` fixture's independent build of the
same `GreParams`, the same assumption `test_report_data_matches_analysis`
makes for other fields.

#### `test_echo_polarity_rows_increase_and_have_opposite_polarity`

**Checks:** The ECO/polarity table has `2 * echoes_per_tr` rows, one per
ECO value with strictly increasing echo time, and in every row the readout
gradient polarity and REV label for the TR type that starts positive are
the opposite of the TR type that starts negative.

**How:** Calls `report.build_report_data` on the small variant and checks
`len(data.echo_polarity.rows) == 2 * echoes_per_tr`, that consecutive
`row.te_ms` values are strictly increasing (`itertools.pairwise`), and for
every row that `row.pos_start_polarity == -row.neg_start_polarity` and
`row.pos_start_rev != row.neg_start_rev`.

**Assumptions:** None beyond `_SMALL_PARAMS`/`"small"` staying in sync.

#### `test_main_writes_echo_polarity_card`

**Checks:** `report.main` writes a second card headed "Echo and polarity
map" with an inline `<svg` chart, and the page is still self-contained (no
`http://` or `https://` reference), for the small variant.

**How:** Calls `report.main` with the small variant's parameters, reads the
written file back as text, and checks it contains `"Echo and polarity
map"` and `"<svg"`, and neither `"http://"` nor `"https://"`.

**Assumptions:** None beyond the card's heading text staying
`"Echo and polarity map"`.

#### `test_echo_polarity_y_axis_ticks_are_round_and_include_zero`

**Checks:** The kx-vs-time chart's y-axis ticks are evenly spaced by a round
step (1, 2 or 5 times a power of ten) and include kx = 0, since every echo
marker sits on it.

**How:** Calls `report.build_report_data` on the small variant, gathers
every `curve_kx_per_m` value across the chart's traces, and calls
`report._nice_ticks` on their min/max with `include_zero=True` (the same
call `report._echo_polarity_svg` makes). Checks `0.0 in ticks`, that
consecutive ticks are equally spaced (`itertools.pairwise`), and that the
step's leading digit (the step divided by its own power of ten) is within
1e-9 of 1, 2 or 5.

**Assumptions:** None beyond `report._nice_ticks` staying the function
`_echo_polarity_svg` uses to compute the y-axis ticks.

#### `test_readout_edge_zoom_matches_analysis`

**Checks:** The readout-edge zoom's ADC/flat-top margins for the first
readout of the first TR type equal `adc_start_s - gx_flat_start_s` and
`gx_flat_end_s - adc_end_s` computed by hand from an independent `analyze`
result, and its gradient amplitude, flat-top edges and ADC window match
that same readout.

**How:** Calls `report.build_report_data` on the small variant to get
`data.echo_polarity.edge_zoom`. Separately, from the `acquisition`
fixture's `"small"` variant, looks up `run.analysis.trs[0]` (the first TR)
and its first readout, `run.analysis.readouts[first_tr.readout_indices[0]]`,
and computes `expected_start_margin = adc_start_s - gx_flat_start_s` and
`expected_end_margin = gx_flat_end_s - adc_end_s` from it. Compares these
to `zoom.start_margin_s` and `zoom.end_margin_s` with
`pytest.approx(..., abs=1e-9)`, and compares `zoom.gx_amplitude_hz_per_m`,
`zoom.gx_flat_start_s`, `zoom.gx_flat_end_s`, `zoom.adc_start_s` and
`zoom.adc_end_s` to the same readout's fields with `pytest.approx`.

**Assumptions:** `report.build_report_data`'s own build/write/read-back
pipeline produces the same first TR and first readout (up to float
round-off) as the `acquisition` fixture's independent build of the same
`GreParams`, the same assumption `test_echo_polarity_trace_kx_matches_analysis`
makes.

#### `test_main_writes_readout_edge_zoom_panel`

**Checks:** `report.main` writes the "Readout edge (zoom)" heading and
exactly two inline `<svg` charts (the main kx-vs-time chart and the zoom
chart), and the page is still self-contained.

**How:** Calls `report.main` with the small variant's parameters, reads
the written file back as text, and checks it contains `"Readout edge
(zoom)"`, that `text.count("<svg")` is 2, and that neither `"http://"` nor
`"https://"` appears.

**Assumptions:** None beyond the card having exactly two `<svg>` charts in
total (the main chart and the zoom chart) and the zoom heading text staying
`"Readout edge (zoom)"`.
