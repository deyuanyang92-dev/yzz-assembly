"""Resumable stages: work/<name>/.done holds JSON (input stats, params hash, outputs)."""
from __future__ import annotations
import json
import os
from pathlib import Path


def _stat(p) -> list:
    st = os.stat(p)
    return [str(p), st.st_size, int(st.st_mtime)]


class Stage:
    def __init__(self, workdir, name: str, inputs=(), outputs=(), params_hash: str = "", code_hash: str = "",
                 ignore_code: bool = False):
        self.dir = Path(workdir) / name
        self.name = name
        self.inputs = [Path(x) for x in inputs]
        self.outputs = [Path(x) for x in outputs]
        self.params_hash = params_hash
        self.code_hash, self.ignore_code = code_hash, ignore_code
        self.code_mismatch = None                    # code hash of the earlier run, set by done() when --resume-ignore-code reused it
        self.dir.mkdir(parents=True, exist_ok=True)

    @property
    def done_file(self) -> Path:
        return self.dir / ".done"

    def _pruned(self) -> set:
        """Paths deleted on purpose by pipeline.cleanup_work (work/PRUNED.json); a missing pruned file does not invalidate the stage."""
        try:
            return set(json.loads((self.dir.parent / "PRUNED.json").read_text()))
        except Exception:
            return set()

    def done(self) -> bool:
        if not self.done_file.exists():
            return False
        try:
            rec = json.loads(self.done_file.read_text())
        except Exception:
            return False
        if rec.get("params_hash") != self.params_hash:
            return False
        self.code_mismatch = None
        if self.code_hash and rec.get("code_hash") != self.code_hash:   # (no code_hash given = code not tracked) # P0-8: computed by other code (an old .done without the field counts as other)
            if not self.ignore_code:
                return False
            self.code_mismatch = rec.get("code_hash") or "absent"
        pr = self._pruned()
        gone = lambda x: not x.exists() and str(x.resolve()) in pr      # missing because cleanup removed it: tolerated
        if not all(o.exists() or gone(o) for o in self.outputs):
            return False
        if not all(i.exists() or gone(i) for i in self.inputs):
            return False
        cur = [None if gone(i) else _stat(i) for i in self.inputs]
        old = rec.get("inputs") or []
        if len(old) != len(cur):
            return False
        return all(c is None or c == o for c, o in zip(cur, old))

    def mark(self) -> None:
        rec = {"stage": self.name, "params_hash": self.params_hash, "code_hash": self.code_hash,
               "inputs": [_stat(i) for i in self.inputs],
               "outputs": [str(o) for o in self.outputs]}
        tmp = self.done_file.with_suffix(".done.tmp")
        tmp.write_text(json.dumps(rec))
        os.replace(tmp, self.done_file)

    def invalidate(self) -> None:
        if self.done_file.exists():
            self.done_file.unlink()


def atomic_write(path, data: str | bytes) -> None:
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    mode = "wb" if isinstance(data, bytes) else "w"
    with open(tmp, mode) as f:
        f.write(data)
    os.replace(tmp, path)
