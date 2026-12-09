import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import os
import pytest

# Modules that error/fail when the data is absent (taken from a bare run, see docs/ADVERSARIAL_R2_stepB.md).
NEEDS_BENCH = {"test_linear_itr_mt", "test_genes_taxon", "test_graph", "test_s4_fix", "test_s5_thread", "test_s6_replicons",
               "test_s7", "test_s8_reads", "test_simulate", "test_s9_export", "test_gfa_export", "test_r4_e2e"}
NEEDS_DB = {"test_linear_itr_mt", "test_genes_taxon", "test_golden_s8", "test_s6_proto2", "test_s6_replicons", "test_s7",
            "test_s8_reads", "test_s9_export", "test_gfa_export", "test_r4_e2e"}


def _bench_ok():
    b = os.environ.get("MTASM_BENCH")
    return bool(b) and Path(b).is_dir()


def _db_ok():
    d = os.environ.get("MTASM_DB")
    return bool(d) and (Path(d) / "ann.dmnd").exists()


def pytest_collection_modifyitems(config, items):
    bench, db = _bench_ok(), _db_ok()
    for it in items:
        mod = Path(str(it.fspath)).stem
        if mod in NEEDS_BENCH:
            it.add_marker(pytest.mark.needs_bench)
            if not bench:
                it.add_marker(pytest.mark.skip(reason="MTASM_BENCH not set or missing"))
        if mod in NEEDS_DB:
            it.add_marker(pytest.mark.needs_db)
            if not db:
                it.add_marker(pytest.mark.skip(reason="MTASM_DB/ann.dmnd not set or missing"))


@pytest.fixture(scope="session")
def fixtures_dir(tmp_path_factory):
    """All synthetic fixtures (a)-(j), generated once per session with seed 1."""
    import simulate
    d = tmp_path_factory.mktemp("fx")
    for n in simulate.ALL:
        simulate.write_fixture(d, n, 1)
    return d


@pytest.fixture(autouse=True)
def _no_preflight(request, monkeypatch):
    """Bare-env tests mock the pipeline stages; the real preflight (DB / tools on PATH) is tested in test_preflight_fallback."""
    if request.module.__name__.endswith("test_preflight_fallback"):
        return
    from mtasm import pipeline
    monkeypatch.setattr(pipeline, "preflight", lambda *a, **k: None)
