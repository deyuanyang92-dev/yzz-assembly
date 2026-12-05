"""Step 2a: ONT preset maps with map-ont; recruit uses p.map_preset (no hard-coded map-hifi)."""
from mtasm import tools
from mtasm.config import Params, preset
from mtasm.reads import recruit as rc


def test_ont_preset_map_ont():
    assert preset("ONT").map_preset == "map-ont"
    assert preset("HIFI").map_preset == "map-hifi"


def _cmd(monkeypatch, tmp_path, p):
    seen = []

    def fake(cmd, **kw):
        seen.append([str(c) for c in cmd])
        if kw.get("stdout") is not None:
            kw["stdout"].write(b"")
    monkeypatch.setattr(tools, "run", fake)
    rc.recruit_ids("bait.fa", "reads.fq", p, tmp_path)
    return seen[0]


def test_recruit_cmd_ont(monkeypatch, tmp_path):
    c = _cmd(monkeypatch, tmp_path, preset("ONT"))
    assert c[c.index("-x") + 1] == "map-ont" and "map-hifi" not in c


def test_recruit_cmd_hifi(monkeypatch, tmp_path):
    c = _cmd(monkeypatch, tmp_path, Params())
    assert c[c.index("-x") + 1] == "map-hifi"
