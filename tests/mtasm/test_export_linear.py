"""T15a: verdict linear_molecule is exported as <prefix>_mt_linear.fasta (circular=no); kind reflects the real topology."""
import random
from mtasm.config import Params
from mtasm.export import writer
from mtasm.io.fastx import read_fastx


def _rep(i, verdict, reason, n, seed):
    rng = random.Random(seed)
    return {"id": i, "verdict": verdict, "reason": reason, "role": "mt", "seq": "".join(rng.choice("ACGT") for _ in range(n)), "length": n,
            "depth": 30.0, "rel_copy": 1.0, "gene_completeness": {}, "evidence": {}}


def _run(tmp_path, monkeypatch, reps, kind):
    monkeypatch.setattr(writer, "_annotate_unit", lambda *a, **k: None)
    monkeypatch.setattr(writer.stt, "evidence_text", lambda r, nr: "x")
    monkeypatch.setattr(writer.stt, "gene_text", lambda g: "-")
    monkeypatch.setattr(writer.stt, "build", lambda *a, **k: {"status": "complete", "kind": kind})
    monkeypatch.setattr(writer.stt, "write_tables", lambda *a, **k: None)
    monkeypatch.setattr(writer.stt, "write_summary", lambda *a, **k: None)
    monkeypatch.setattr(writer.stt, "write_status", lambda *a, **k: None)
    monkeypatch.setattr(writer.stt, "no_reads_run", lambda s: False)
    writer.export_run(tmp_path, "X", Params(taxon="Annelida", threads=1), {"replicons": reps}, {}, None)


def test_linear_only_writes_mt_linear(tmp_path, monkeypatch):
    _run(tmp_path, monkeypatch, [_rep("c1", "linear_molecule", "linear_molecule", 18400, 1)], "linear")
    recs = list(read_fastx(str(tmp_path / "X_mt_linear.fasta")))
    assert len(recs) == 1 and len(recs[0].seq) == 18400
    assert not (tmp_path / "X_mt_circles.fasta").exists()


def test_circle_and_linear_both_written(tmp_path, monkeypatch):
    _run(tmp_path, monkeypatch, [_rep("c1", "circle", "", 15000, 2), _rep("c2", "linear_molecule", "linear_molecule", 3000, 3)], "circles+linear")
    assert len(list(read_fastx(str(tmp_path / "X_mt_circles.fasta")))) == 1
    assert len(list(read_fastx(str(tmp_path / "X_mt_linear.fasta")))) == 1
    assert "circular=no" in open(tmp_path / "X_mt_linear.fasta").readline()
