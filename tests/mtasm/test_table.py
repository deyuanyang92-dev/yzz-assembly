"""mtasm table (DESIGN_GFA 7.3.6)."""
import json
import pytest
from mtasm.cli import main
from mtasm.table import DEFAULT_FIELDS


def _mk(tmp_path, name, st=None, raw=None):
    d = tmp_path / name
    d.mkdir()
    if st is not None:
        (d / "status.json").write_text(json.dumps(st))
    if raw is not None:
        (d / "status.json").write_text(raw)
    return str(d)


FULL = {"status": "complete", "kind": "circles", "exit_code": 0, "n_circles": 1, "n_partial": 0, "n_unresolved": 0,
        "reasons": ["a", "b"], "replicons": [{"length": 15000, "depth": 20.5}, {"length": 900, "depth": 3}],
        "graph": {"written": True}, "outputs": {"graph": ["graph/x.gfa"]}, "work_cleaned": {"bytes": 123}}


def test_normal_and_missing(tmp_path, capsys):
    a, b = _mk(tmp_path, "run_a", FULL), _mk(tmp_path, "run_b")
    assert main(["table", "--header", a, b]) == 0
    lines = capsys.readouterr().out.rstrip("\n").split("\n")
    assert len(lines) == 3
    assert lines[0].split("\t") == ["run"] + DEFAULT_FIELDS
    assert lines[1].split("\t") == ["run_a", "complete", "circles", "0", "1", "0", "0", "a,b", "15000,900", "20.5,3", "true", "123"]
    r = lines[2].split("\t")
    assert r[0] == "run_b" and r[1] == "missing" and all(x == "" for x in r[2:]) and len(r) == 12


def test_fields_order_and_nested(tmp_path, capsys):
    a = _mk(tmp_path, "r", FULL)
    assert main(["table", "--fields", "n_circles,run,outputs.graph,work_cleaned.level", a]) == 0
    assert capsys.readouterr().out.rstrip("\n").split("\t") == ["r", "1", "r", "graph/x.gfa", ""]


def test_graph_written_falls_back_to_outputs_graph(tmp_path, capsys):
    st = {k: v for k, v in FULL.items() if k != "graph"}
    a = _mk(tmp_path, "old", st)
    assert main(["table", "--fields", "graph.written", a]) == 0
    assert capsys.readouterr().out.strip().split("\t")[1] == "true"


def test_strict_missing_exit2(tmp_path, capsys):
    a, b = _mk(tmp_path, "ok", FULL), _mk(tmp_path, "bad", raw="{not json")
    assert main(["table", a, b]) == 0
    out = capsys.readouterr().out.strip().split("\n")
    assert out[1].split("\t")[1] == "unreadable"
    assert main(["table", "--strict", a, _mk(tmp_path, "none")]) == 2
    assert main(["table", "--strict", a]) == 0


def test_unknown_field_exit2(tmp_path, capsys):
    a = _mk(tmp_path, "r", FULL)
    assert main(["table", "--fields", "status,bogus", a]) == 2
    cap = capsys.readouterr()
    assert "bogus" in cap.err and cap.out == ""
