"""Step 2b asserted that --assembler flye fails fast with 'not implemented' (exit 2). Step 4 implements the flye path
(recruit -> flye -> parse_gfa -> candidates_from_graph -> replicons -> decide -> export), so the old assertion no longer holds;
what is kept is the fail-fast contract when flye itself is unavailable: exit 2, a clear message on stderr, OUT not created."""
from mtasm.cli import main


def test_flye_unavailable_fails_fast(tmp_path, capsys, monkeypatch):
    from mtasm.asm import flye as fl
    monkeypatch.setattr(fl, "available", lambda: False)
    x = tmp_path / "r.fq"
    x.write_text("@a\nACGT\n+\nIIII\n")
    rc = main(["reads", "-i", str(x), "-o", str(tmp_path / "o"), "--assembler", "flye"])
    assert rc == 2
    err = capsys.readouterr().err
    assert "flye" in err and "not found" in err and "not implemented" not in err
    assert not (tmp_path / "o").exists()
