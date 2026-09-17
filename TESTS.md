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
| `bw70` | as `small`, with `readout_bw_hzperpix` 70 | A readout duration whose half is not on the block raster |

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

No tests yet.

### 2.4 Echoes and labels (`test_echoes.py`)

No tests yet.

### 2.5 Readout geometry (`test_readout.py`)

No tests yet.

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

This test is an expected failure,
`pytest.mark.xfail(strict=True, reason="Phase 12: spoiler moment")`, for all
three variants, until a later pull request fixes the sequence and removes
the mark. The readout spoilers are sized in `spoiler_events` in
`sequence.py` as multiples of the readout gradient's flat-top area, one
multiple for each readout polarity, but the k-space position at the end of
the echo train is half of the full readout area including its ramps, so the
two spoilers do not land on the same moment. The end moment on x takes two
values that differ by about 0.2%: about 849.05 and 850.95 1/m for `default`.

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

No tests yet.
