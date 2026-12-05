"""S10 P1: --profile instrumentation (per-call wait4 rusage, per-segment records); default path unchanged."""
import time
from mtasm import profile as prof, tools


def test_tools_run_default_trace_has_three_fields():
    old = tools.TRACE, tools.PROFILE
    try:
        tools.TRACE, tools.PROFILE = [], False
        cp = tools.run(["true"])
        assert cp.returncode == 0 and len(tools.TRACE[0]) == 3
    finally:
        tools.TRACE, tools.PROFILE = old


def test_tools_run_profile_wait4_rusage_and_exit_code():
    old = tools.TRACE, tools.PROFILE
    try:
        tools.TRACE, tools.PROFILE = [], True
        cp = tools.run(["python3", "-c", "x = bytearray(60 * 1024 * 1024); x[::4096] = b'1' * len(x[::4096])"])
        assert cp.returncode == 0
        name, wall, cpu, rss, thr = tools.TRACE[-1]
        assert name == "python3" and rss >= 60
        cp = tools.run(["sh", "-c", "exit 3"], check=False)
        assert cp.returncode == 3
        try:
            tools.run(["sleep", "5"], timeout=1)
            raise AssertionError("no timeout")
        except tools.ToolError:
            pass
    finally:
        tools.TRACE, tools.PROFILE = old


def test_seg_noop_when_disabled_and_records_when_enabled():
    prof.RECORDS.clear()
    with prof.seg("x"):
        pass
    assert prof.RECORDS == []
    old = prof.ENABLED, tools.PROFILE, tools.TRACE
    try:
        prof.ENABLED, tools.TRACE = True, []
        with prof.seg("outer"):
            with prof.seg("inner"):
                b = bytearray(80 * 1024 * 1024)
                b[::4096] = b"1" * len(b[::4096])
                del b
            time.sleep(0.01)
        inner, outer = prof.RECORDS
        assert inner["seg"] == "inner" and outer["seg"] == "outer" and inner["depth"] == 1
        assert outer["self_peak_mb"] >= inner["self_peak_mb"] >= 80
        assert "| outer |" in prof.table()
    finally:
        prof.ENABLED, tools.PROFILE, tools.TRACE = old
        prof.RECORDS.clear()
