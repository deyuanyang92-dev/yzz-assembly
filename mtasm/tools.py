"""External program lookup and invocation (subprocess only)."""
from __future__ import annotations
import os
import re
import resource
import shutil
import subprocess
import time
from pathlib import Path

ENV_ROOT = Path(os.environ.get("MTASM_ENV_ROOT", Path.home() / "miniforge3" / "envs"))
# fallback conda envs searched after PATH (first hit wins)
ENV_SEARCH = ("hifi_mt", "mitgard", "mitotools")

# name -> (version argv, regex for version)
TOOLS = {
    "minimap2": (["--version"], r"(\S+)"),
    "diamond": (["--version"], r"version\s+(\S+)"),
    "nhmmer": (["-h"], r"HMMER\s+(\S+)"),
    "seqkit": (["version"], r"seqkit\s+(\S+)"),
    "syncasm": (["--version"], r"(\S+)"),
    "flye": (["--version"], r"(\S+)"),
}
OPTIONAL = {
    "mitom": (["--version"], r"(\S+)"),
    "hifiasm": (["--version"], r"(?:version[: ]+)?(\d+(?:\.\d+)*(?:-[^\s]+)?)"),
}


TRACE: list | None = None      # when a list: every run() appends [tool, wall_s, child_cpu_s] (S8 per-call timing; CPU is only exact when calls are serial)
PROFILE: bool = False          # --profile (S10 P1): reap each call with os.wait4 -> exact per-call CPU and peak RSS; TRACE rows get
                               # [tool, wall_s, cpu_s, peak_rss_mb, threads_arg]. Default off: subprocess.run path unchanged.


def _threads_arg(cmd) -> str:
    for flag in ("-t", "--threads", "--cpu", "-p"):
        if flag in cmd[:-1]:
            return cmd[cmd.index(flag) + 1]
    return ""


def _run_wait4(cmd, stdout, stderr, timeout, cwd):
    """Popen + os.wait4 polling: returns (returncode, rusage). The child is reaped here, so Popen never sees it."""
    pr = subprocess.Popen(cmd, stdout=stdout, stderr=stderr, cwd=cwd)
    t_end = time.time() + timeout if timeout else None
    dt = 0.001
    while True:
        pid, status, ru = os.wait4(pr.pid, os.WNOHANG)
        if pid:
            break
        if t_end is not None and time.time() > t_end:
            pr.kill()
            os.wait4(pr.pid, 0)
            pr.returncode = -9
            raise subprocess.TimeoutExpired(cmd, timeout)
        time.sleep(dt)
        dt = min(0.05, dt * 2)
    pr.returncode = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    return subprocess.CompletedProcess(cmd, pr.returncode), ru


def _child_cpu() -> float:
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


class ToolError(RuntimeError):
    pass


def find(name: str) -> str | None:
    """Locate an executable: env override MTASM_<NAME>, PATH, then fallback conda envs."""
    ov = os.environ.get("MTASM_" + name.upper())
    if ov and os.access(ov, os.X_OK):
        return ov
    p = shutil.which(name)
    if p:
        return p
    for env in ENV_SEARCH:
        c = ENV_ROOT / env / "bin" / name
        if c.exists() and os.access(c, os.X_OK):
            return str(c)
    return None


def require(name: str) -> str:
    p = find(name)
    if p is None:
        raise ToolError(f"required tool not found: {name}")
    return p


def has(name: str) -> bool:
    """Whether an external tool can be resolved (small convenience for optional tools)."""
    return find(name) is not None


def run(cmd, log=None, threads: int | None = None, timeout: int | None = None,
        check: bool = True, cwd=None, stdout=None) -> subprocess.CompletedProcess:
    """Run cmd (list). stderr (and stdout unless redirected) appended to log file.
    cmd[0] is resolved via find(). Raises ToolError on non-zero exit when check."""
    cmd = [str(c) for c in cmd]
    exe = find(cmd[0]) or cmd[0]
    cmd[0] = exe
    lf = open(log, "ab") if log else None
    sink = lf if lf is not None else subprocess.DEVNULL
    _t0, _c0 = time.time(), _child_cpu()
    ru = None
    try:
        try:
            if PROFILE:
                cp, ru = _run_wait4(cmd, stdout if stdout is not None else sink, sink, timeout, cwd)
            else:
                cp = subprocess.run(cmd, stdout=stdout if stdout is not None else sink,
                                    stderr=sink, timeout=timeout, cwd=cwd)
        except subprocess.TimeoutExpired as e:
            raise ToolError(f"timeout after {timeout}s: {' '.join(cmd)}") from e
        except FileNotFoundError as e:
            raise ToolError(f"cannot execute {cmd[0]}") from e
    finally:
        if lf is not None:
            lf.close()
        if TRACE is not None:
            if ru is not None:
                TRACE.append([os.path.basename(cmd[0]), round(time.time() - _t0, 2), round(ru.ru_utime + ru.ru_stime, 2),
                              round(ru.ru_maxrss / 1024.0, 1), _threads_arg(cmd)])
            else:
                TRACE.append([os.path.basename(cmd[0]), round(time.time() - _t0, 2), round(_child_cpu() - _c0, 2)])
    if check and cp.returncode != 0:
        raise ToolError(f"exit {cp.returncode}: {' '.join(cmd)}")
    return cp


def version(name: str, timeout: int | None = None) -> str | None:
    """Tool version string; timeout defaults to Params.subproc_version_timeout."""
    if timeout is None:
        from mtasm.config import Params
        timeout = Params().subproc_version_timeout
    spec = TOOLS.get(name) or OPTIONAL.get(name)
    exe = find(name)
    if exe is None or spec is None:
        return None
    argv, rx = spec
    try:
        cp = subprocess.run([exe] + argv, capture_output=True, text=True, timeout=timeout)
    except Exception:
        return "unknown"
    txt = (cp.stdout or "") + "\n" + (cp.stderr or "")
    m = re.search(rx, txt)
    return m.group(1) if m else "unknown"


def doctor() -> dict:
    out = {}
    for n in list(TOOLS) + list(OPTIONAL):
        exe = find(n)
        out[n] = {"path": exe, "version": version(n) if exe else None,
                  "required": n in TOOLS}
    return out
