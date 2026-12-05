"""Step 2b: --assembler flye fails fast (exit 2) instead of silently running sdbg."""
from mtasm.cli import main


def test_flye_not_implemented(tmp_path, capsys):
    x = tmp_path / "r.fq"
    x.write_text("@a\nACGT\n+\nIIII\n")
    rc = main(["reads", "-i", str(x), "-o", str(tmp_path / "o"), "--assembler", "flye"])
    assert rc == 2
    assert "not implemented" in capsys.readouterr().err
    assert not (tmp_path / "o").exists()
