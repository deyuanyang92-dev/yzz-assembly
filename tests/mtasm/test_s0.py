import json
import pytest
from mtasm import config, tools, stage, cli

def test_params_hash_stable_and_sensitive():
    a, b = config.Params(), config.Params()
    assert a.hash() == b.hash()
    assert config.Params(sync_k=21).hash() != a.hash()
    json.dumps(a.as_dict(), default=str)

def test_preset():
    assert config.preset("HIFI").platform == "HIFI"
    assert config.preset("ont").polish_rounds == 4
    with pytest.raises(ValueError):
        config.preset("xx")

def test_doctor_six_tools():
    info = tools.doctor()
    for n in ["minimap2", "diamond", "nhmmer", "seqkit", "syncasm", "flye"]:
        assert info[n]["path"], n
        assert info[n]["version"] not in (None, "unknown"), n

def test_run_failure_raises(tmp_path):
    with pytest.raises(tools.ToolError):
        tools.run(["false"], log=tmp_path / "l")
    assert tools.run(["true"]).returncode == 0

def test_stage_resume(tmp_path):
    inp = tmp_path / "in.txt"; inp.write_text("x")
    out = tmp_path / "out.txt"
    s = stage.Stage(tmp_path / "work", "a", [inp], [out], "h1")
    assert not s.done()
    out.write_text("y"); s.mark()
    assert stage.Stage(tmp_path / "work", "a", [inp], [out], "h1").done()
    assert not stage.Stage(tmp_path / "work", "a", [inp], [out], "h2").done()   # params changed
    inp.write_text("xx")
    assert not stage.Stage(tmp_path / "work", "a", [inp], [out], "h1").done()   # input changed
    inp.write_text("x")
    s = stage.Stage(tmp_path / "work", "b", [inp], [out], "h1", code_hash="c1")
    s.mark()
    assert stage.Stage(tmp_path / "work", "b", [inp], [out], "h1", code_hash="c1").done()
    assert not stage.Stage(tmp_path / "work", "b", [inp], [out], "h1", code_hash="c2").done()   # P0-8: same params, other code
    s3 = stage.Stage(tmp_path / "work", "b", [inp], [out], "h1", code_hash="c2", ignore_code=True)
    assert s3.done() and s3.code_mismatch == "c1"

def test_cli_parse_and_doctor(capsys):
    ap = cli.build_parser()
    a = ap.parse_args(["reads", "-i", "a.fq", "-o", "o"])
    assert a.cmd == "reads" and a.assembler == "sdbg" and a.seed == "syncasm"
    a = ap.parse_args(["contigs", "-i", "a.fa", "-o", "o", "--taxon", "Annelida"])
    assert a.taxon == "Annelida"
    assert cli.main(["doctor"]) == 0
    out = capsys.readouterr().out
    assert out.count("\n") >= 6
    assert cli.main(["reads", "-i", "a.fq", "-o", "o"]) == 2    # S8: wired; missing input = bad input (was stub 3)
