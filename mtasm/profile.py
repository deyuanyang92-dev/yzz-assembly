"""--profile (S10 P1): per-segment wall / CPU / peak RSS. Off by default: seg() is then a no-op context.

Per segment: wall; cpu_self (this Python process); cpu_children (reaped children: tools, multiprocessing workers);
self_peak_mb (VmHWM of this process, reset per segment through /proc/self/clear_refs); tree_peak_mb (largest summed RSS of
this process + all descendants, sampled every 0.25 s); tools (per external program: calls, wall, cpu, max single-call peak RSS,
from tools.TRACE rows written in the segment; exact only with tools.PROFILE, which reaps each call with wait4)."""
from __future__ import annotations
import contextlib
import os
import resource
import threading
import time

ENABLED = False
RECORDS: list = []
_stack: list = []
_lock = threading.Lock()
_thr = None


def _kb(key: str) -> int:
    try:
        with open("/proc/self/status") as f:
            for l in f:
                if l.startswith(key):
                    return int(l.split()[1])
    except OSError:
        pass
    return 0


def _reset_hwm() -> None:
    try:
        with open("/proc/self/clear_refs", "w") as f:
            f.write("5")
    except OSError:
        pass


def _tree_rss_kb() -> int:
    """Summed VmRSS of this process and every descendant (one /proc scan)."""
    me = os.getpid()
    kids: dict = {}
    rss: dict = {}
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open(f"/proc/{d}/stat") as f:
                s = f.read()
            fl = s[s.rindex(")") + 2:].split()
            pid, ppid = int(d), int(fl[1])
            kids.setdefault(ppid, []).append(pid)
            rss[pid] = int(fl[21]) * (os.sysconf("SC_PAGE_SIZE") // 1024)
        except (OSError, ValueError, IndexError):
            continue
    tot, todo = 0, [me]
    while todo:
        p = todo.pop()
        tot += rss.get(p, 0)
        todo.extend(kids.get(p, ()))
    return tot


def _sampler():
    while ENABLED:
        v = _tree_rss_kb()
        with _lock:
            for r in _stack:
                if v > r["tree_peak_kb"]:
                    r["tree_peak_kb"] = v
        time.sleep(0.25)


def enable() -> None:
    global ENABLED, _thr
    from mtasm import tools
    ENABLED = True
    tools.PROFILE = True
    if _thr is None:
        _thr = threading.Thread(target=_sampler, daemon=True)
        _thr.start()


def _cpu(who):
    r = resource.getrusage(who)
    return r.ru_utime + r.ru_stime


@contextlib.contextmanager
def seg(name: str):
    if not ENABLED:
        yield
        return
    from mtasm import tools
    rec = {"seg": name, "depth": len(_stack), "tree_peak_kb": _tree_rss_kb(), "child_peak_kb": 0,
           "t": time.time(), "cs": _cpu(resource.RUSAGE_SELF), "cc": _cpu(resource.RUSAGE_CHILDREN),
           "ntr": len(tools.TRACE) if tools.TRACE is not None else 0, "load1": os.getloadavg()[0]}
    _reset_hwm()
    with _lock:
        _stack.append(rec)
    try:
        yield
    finally:
        hwm = max(_kb("VmHWM"), rec["child_peak_kb"])
        with _lock:
            _stack.pop()
            if _stack:
                _stack[-1]["child_peak_kb"] = max(_stack[-1]["child_peak_kb"], hwm)
        tr = tools.TRACE[rec["ntr"]:] if tools.TRACE is not None else []
        agg: dict = {}
        for row in tr:
            a = agg.setdefault(row[0], {"calls": 0, "wall": 0.0, "cpu": 0.0, "peak_rss_mb": 0.0, "threads": ""})
            a["calls"] += 1
            a["wall"] = round(a["wall"] + row[1], 2)
            a["cpu"] = round(a["cpu"] + row[2], 2)
            if len(row) > 3:
                a["peak_rss_mb"] = max(a["peak_rss_mb"], row[3])
                a["threads"] = row[4] or a["threads"]
        RECORDS.append({"seg": name, "depth": rec["depth"], "wall": round(time.time() - rec["t"], 2),
                        "cpu_self": round(_cpu(resource.RUSAGE_SELF) - rec["cs"], 2),
                        "cpu_children": round(_cpu(resource.RUSAGE_CHILDREN) - rec["cc"], 2),
                        "self_peak_mb": round(hwm / 1024, 1), "tree_peak_mb": round(rec["tree_peak_kb"] / 1024, 1),
                        "load1_start": round(rec["load1"], 1), "tools": agg})


def table(records=None) -> str:
    rows = ["| segment | wall s | cpu self s | cpu children s | self peak MB | tree peak MB | tools (calls, wall, cpu, peak MB, -t) |",
            "|---|---|---|---|---|---|---|"]
    for r in records if records is not None else RECORDS:
        tl = "; ".join(f"{k} x{v['calls']} {v['wall']}/{v['cpu']} s {v['peak_rss_mb']} MB t{v['threads']}" for k, v in r["tools"].items())
        rows.append(f"| {'  ' * r['depth']}{r['seg']} | {r['wall']} | {r['cpu_self']} | {r['cpu_children']} | {r['self_peak_mb']} | "
                    f"{r['tree_peak_mb']} | {tl} |")
    return "\n".join(rows)
