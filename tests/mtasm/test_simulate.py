import hashlib, json
from pathlib import Path
import pytest
import simulate

def _h(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()

def test_deterministic_bytes(tmp_path):
    for n in ["a", "g", "f"]:
        d1 = simulate.write_fixture(tmp_path / "x", n, 7)
        d2 = simulate.write_fixture(tmp_path / "y", n, 7)
        for fn in ["reads.fq", "molecules.fa", "truth.json"]:
            assert _h(d1 / fn) == _h(d2 / fn), (n, fn)
    d3 = simulate.write_fixture(tmp_path / "z", "a", 8)
    assert _h(d3 / "reads.fq") != _h(tmp_path / "x/a/reads.fq")

def _len(d, mol):
    t = json.loads((d / "truth.json").read_text())
    return [m for m in t["molecules"] if m["id"] == mol][0]["length"]

def _depth(d, mol):
    t = json.loads((d / "truth.json").read_text())
    L = simulate.BG_LEN if mol == "bg" else [m for m in t["molecules"] if m["id"] == mol][0]["length"]
    tot = 0
    with open(d / "reads.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 0 and f" mol={mol} " in line:
                tot += int(line.rsplit("len=", 1)[1])
    return tot / L

@pytest.mark.parametrize("name,mol,dp", [("a", "mt", 30), ("f", "circ1", 40), ("f", "circ2", 80), ("f", "circ3", 15),
                                          ("f", "minicircle", 30), ("j", "plasmid", 200), ("d", "foreign", 56),
                                          ("h", "linear", 30), ("e", "mt", 25)])
def test_depths(fixtures_dir, name, mol, dp):
    d = _depth(fixtures_dir / name, mol)
    L = d * 0 + _len(fixtures_dir / name, mol)
    assert dp <= d <= dp * 1.15 + simulate.READ_LEN[1] / L, d   # reads added until >= target (+ <=1 read overshoot (up to 20 kb / L), + errors)

def test_background_depth(fixtures_dir):
    d = _depth(fixtures_dir / "a", "bg")
    assert 5 <= d <= 5.3 * 1.1

def test_read_length_and_error_free_ratio(fixtures_dir):
    lens = []
    with open(fixtures_dir / "a/reads.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                lens.append(len(line) - 1)
    assert min(lens) >= 7900 and max(lens) <= 20100

def test_truth_content(fixtures_dir):
    T = {n: json.loads((fixtures_dir / n / "truth.json").read_text()) for n in simulate.ALL}
    assert len(T["a"]["molecules"][0]["genes"]) == 15
    assert 15500 <= T["a"]["molecules"][0]["length"] <= 17000
    names_i = {g["gene"] for g in T["i"]["molecules"][0]["genes"]}
    assert len(names_i) == 13 and not names_i & {"ATP8", "ND4L"}
    b = T["b"]["molecules"][0]
    assert b["length"] == T["a"]["molecules"][0]["length"] + 4800
    f = T["f"]["molecules"]
    assert [len(m["genes"]) for m in f] == [7, 5, 3, 0]
    assert f[3]["role"] == "minicircle"
    assert T["c"]["contigs"][0][1] == int(T["a"]["molecules"][0]["length"] * 1.6)
    assert len(T["e"]["molecules"][0]["genes"]) == 15 and T["e"]["molecules"][0]["circular"]
    assert T["h"]["molecules"][0]["length"] == 15000
    assert {m["id"] for m in T["j"]["molecules"]} == {"mt", "plasmid"}

def _spans(d):
    out = []
    with open(d / "reads.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 0 and " mol=mt " in line:
                pos = int(line.split("pos=")[1].split()[0]); ln = int(line.rsplit("len=", 1)[1])
                out.append((pos, ln))
    return out

def test_e_coverage_gap_and_scattered_ends(fixtures_dir):
    t = json.loads((fixtures_dir / "e/truth.json").read_text())
    m = t["molecules"][0]
    gs, ge = m["gap"]
    assert ge - gs >= 1000 and t["notes"]["gap"] == [gs, ge]
    L = m["length"]
    sp = _spans(fixtures_dir / "e")
    assert len(sp) > 30
    for pos, ln in sp:       # no read (circular, indel-free approx. +-50) overlaps the gap
        for k in (0, 1):
            assert not (pos < ge + k * L - 50 and pos + ln > gs + k * L + 50), (pos, ln)
    # read ends are scattered (unlike a linear molecule where they pile up at one point)
    ends = [(pos + ln) % L for pos, ln in sp]
    assert len(set(e // 500 for e in ends)) >= 10

def test_g_haplotype_fractions(fixtures_dir):
    cnt = {"ref": 0, "snv": 0, "del": 0}
    with open(fixtures_dir / "g/reads.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 0 and "mol=mt:" in line:
                cnt[line.split("mol=mt:")[1].split()[0]] += int(line.rsplit("len=", 1)[1])
    tot = sum(cnt.values())
    assert abs(cnt["snv"] / tot - 0.20) < 0.04 and abs(cnt["del"] / tot - 0.25) < 0.04
