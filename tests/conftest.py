"""Shared pytest fixtures: build/write/read/analyze each named protocol variant once per
session, and cache the result (or the exception it raised) for every later test."""

import pypulseq as pp
import pytest
from protocols import VARIANTS, ProtocolRun

from ex_vivo_gre_pulseq.seq_analysis import analyze
from ex_vivo_gre_pulseq.sequence import build_segments, write_segments


def pytest_addoption(parser):
    """Add `--collected-tests-file`, so the TESTS.md check can read this run's test
    IDs instead of collecting the test files a second time in `scripts/check`."""
    parser.addoption(
        "--collected-tests-file",
        action="store",
        default=None,
        help="write the node ID of each collected test, one per line, to this path",
    )


def pytest_collection_finish(session):
    """Write the collected node IDs to `--collected-tests-file`, if it was given."""
    path = session.config.getoption("--collected-tests-file")
    if path is None:
        return
    with open(path, "w", encoding="utf-8") as f:
        f.writelines(f"{item.nodeid}\n" for item in session.items)


@pytest.fixture(scope="session")
def built():
    """Return a function `built(name) -> list[pp.Sequence]` that builds the segments for a
    named entry of `VARIANTS`, once per session.

    Call the returned function inside the test body, not at collection time or from a
    fixture used only for setup: if `build_segments` raises for that name, the same
    exception object is raised again on every call, so a `pytest.mark.xfail(strict=True)`
    on the test is reported as xfailed instead of as an error. An unknown name raises
    KeyError.

    The returned list is the same object on every call and is shared across tests in the
    session, so tests must not modify it or the `pp.Sequence` objects it contains.
    """
    cache: dict[str, list[pp.Sequence] | Exception] = {}

    def _built(name: str) -> list[pp.Sequence]:
        if name not in cache:
            try:
                cache[name] = build_segments(VARIANTS[name])
            except Exception as exc:  # noqa: BLE001 - cached and re-raised verbatim below
                cache[name] = exc
        result = cache[name]
        if isinstance(result, Exception):
            raise result
        return result

    return _built


@pytest.fixture(scope="session")
def acquisition(built, tmp_path_factory):
    """Return a function `acquisition(name) -> ProtocolRun` that builds, writes, reads back,
    and analyzes a named entry of `VARIANTS`, once per session.

    Call the returned function inside the test body, not at collection time or from a
    fixture used only for setup: if any step (`built`, `write_segments`, reading a written
    file back, or `analyze`) raises for that name, the same exception object is raised again
    on every call, so a `pytest.mark.xfail(strict=True)` on the test is reported as xfailed
    instead of as an error. An unknown name raises KeyError.

    The returned `ProtocolRun` is the same object on every call and is shared across tests
    in the session, so tests must not modify it, its `sequences`, or the files at its
    `paths`.
    """
    cache: dict[str, ProtocolRun | Exception] = {}

    def _acquisition(name: str) -> ProtocolRun:
        if name not in cache:
            try:
                sequences = built(name)
                out_dir = tmp_path_factory.mktemp(f"protocol_{name}")
                paths = write_segments(sequences, out_dir)
                read_back = []
                for path in paths:
                    seq = pp.Sequence()
                    seq.read(str(path))
                    read_back.append(seq)
                run = ProtocolRun(
                    name=name,
                    params=VARIANTS[name],
                    paths=tuple(paths),
                    sequences=tuple(read_back),
                    analysis=analyze(read_back),
                )
                cache[name] = run
            except Exception as exc:  # noqa: BLE001 - cached and re-raised verbatim below
                cache[name] = exc
        result = cache[name]
        if isinstance(result, Exception):
            raise result
        return result

    return _acquisition
