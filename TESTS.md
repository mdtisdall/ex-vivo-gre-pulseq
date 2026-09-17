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

No variants yet.

### 2.1 Sequence analysis (`test_seq_analysis.py`)

No tests yet.

### 2.2 K-space encoding (`test_kspace_encoding.py`)

No tests yet.

### 2.3 Coverage and labels (`test_coverage.py`)

No tests yet.

### 2.4 Echoes and labels (`test_echoes.py`)

No tests yet.

### 2.5 Readout geometry (`test_readout.py`)

No tests yet.

### 2.6 Spoiling (`test_spoiling.py`)

No tests yet.

### 2.7 Timing and raster (`test_timing.py`)

No tests yet.
