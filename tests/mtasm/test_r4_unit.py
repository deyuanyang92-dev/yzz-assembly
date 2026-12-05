"""Round 4 fixes that need no external data: GFA Z tags, paths.tsv contract, graph-file prefix rename, hairpin edge, resume after prune."""
import json
from types import SimpleNamespace
import pytest
from mtasm.config import Params
from mtasm.core.model import AsmGraph, Edge, Node
from mtasm.export.writer import _copy_graph_file
from mtasm.io.gfa import write_gfa
from mtasm.pipeline import Run, cleanup_work
from mtasm.sdbg import graph as sg


# ---- 1. GFA 1.0 string tags are upper-case Z
def test_string_tags_upper_z(tmp_path):
    g = AsmGraph(source="x", has_reads=True)
    g.nodes["utg000001c"] = Node("utg000001c", "ACGT", 4, 3.0, "x", True)
    f = tmp_path / "x.gfa"
    write_gfa(g, f, {"utg000001c": "ACGT"}, [("p", [("utg000001c", "+")])], {"utg000001c": {"CL": "#66c2a5", "LB": "u 3x p", "tag": "s"}})
    txt = f.read_text()
    assert ":z:" not in txt and "CL:Z:#66c2a5" in txt and "LB:Z:u 3x p" in txt and "tag:Z:s" in txt and "H\tVN:Z:1.0" in txt


# ---- 2. paths.tsv columns: graph_length / final_length / polished
ROWS = [("A_mt_circle_1", "c1", "ring", "circle", 15862, "utg000001c+", 1, ""),
        ("A_mtDNA_contig", "c2", "linear", "partial", 900, "utg000002l+", 0, "x")]


def test_paths_tsv_final_columns(tmp_path):
    f = tmp_path / "mito.paths.tsv"
    sg.write_paths_tsv(f, ROWS, None)
    L = f.read_text().splitlines()
    hdr = [l for l in L if not l.startswith("#")]
    assert any("before polishing" in l for l in L if l.startswith("#")) and hdr[0].split("\t")[4] == "graph_length"
    assert hdr[0].split("\t")[-2:] == ["final_length", "polished"] and hdr[1].split("\t")[-2:] == ["NA", "NA"]
    sg.write_paths_tsv(f, ROWS, [(15861, True), (900, False)])
    rows = [l.split("\t") for l in f.read_text().splitlines() if not l.startswith("#")][1:]
    assert rows[0][4] == "15862" and rows[0][-2:] == ["15861", "yes"] and rows[1][-2:] == ["900", "no"]
    assert rows[0][5] == "utg000001c+" and rows[0][6] == "1"          # earlier columns keep their positions


# ---- 4. prefix rename is column-exact
def _gfa(pre):
    seq = "ACGTACGTAAA" + "GGCC"
    return "\n".join([
        "H\tVN:Z:1.0",
        f"S\tutg000001c\t{seq}\tLN:i:{len(seq)}\tKC:i:30\tSC:f:2.000\tdp:f:2.000\tCL:Z:#66c2a5\tLB:Z:utg000001c 2x {pre}_mt_circle_1+{pre}_mt_circle_2",
        f"S\tutg000002l\tAAAA\tLN:i:4\tCL:Z:#e78ac3\tLB:Z:utg000002l 1x off-path\tnm:Z:{pre}_mt_circle_1",
        "L\tutg000001c\t+\tutg000001c\t+\t0M",
        f"P\t{pre}_mt_circle_1\tutg000001c+\t*",
        f"P\t{pre}_mtDNA_contig_2\tutg000002l+\t*", ""])


def _tsv(pre):
    return "\n".join(["# comment " + pre + "_mt_circle_1", "replicon\tcand_id\tkind", f"{pre}_mt_circle_1\tc\tring", f"{pre}_mt_linear\tc\tlinear", ""])


@pytest.mark.parametrize("old", ["A", "utg", "mt", "sample.1"])
def test_copy_graph_file_exact_columns(tmp_path, old):
    for name, mk in (("mito.gfa", _gfa), ("mito.paths.tsv", _tsv)):
        s = tmp_path / ("a_" + name)
        d = tmp_path / ("b_" + name)
        s.write_text(mk(old))
        _copy_graph_file(s, d, "NEW")
        new = d.read_text()
        assert new.splitlines() != s.read_text().splitlines()
        exp = mk("NEW")
        if name == "mito.gfa":
            exp = exp.replace("nm:Z:NEW_mt_circle_1", f"nm:Z:{old}_mt_circle_1")      # a foreign tag is not touched
        else:
            exp = exp.replace("# comment NEW_", f"# comment {old}_")                   # comments are not touched
        assert new == exp
        if name == "mito.gfa":
            a, b = s.read_text().splitlines(), new.splitlines()
            for x, y in zip(a, b):
                if x.startswith(("S", "L", "H")):
                    assert x.split("\t")[:3] == y.split("\t")[:3]                      # S: id + DNA, L: ends, byte equal


def test_copy_graph_file_same_prefix_is_identity(tmp_path):
    s = tmp_path / "a.mito.gfa"
    s.write_text(_gfa("A"))
    _copy_graph_file(s, tmp_path / "b.mito.gfa", "A")
    assert (tmp_path / "b.mito.gfa").read_text() == s.read_text()


# ---- 5. reverse hairpin of a cyclic unitig survives, same-strand loop does not duplicate the ring loop
def test_to_asmgraph_keeps_hairpin(monkeypatch):
    import mtasm.sdbg.spell as spell
    monkeypatch.setattr(spell, "spell_unitig", lambda g, uid: "ACGTACGT")
    ut = SimpleNamespace(cyclic=True, path=[10, 12], depth=5.0)
    g = SimpleNamespace(tag="t", uts=[ut], succ={0: {0, 1}, 1: {0, 1}}, ov={})       # u+ -> u+, u+ -> u-, u- -> u+, u- -> u-
    comp = SimpleNamespace(sdbg=g, uids=[0])
    G = sg.to_asmgraph([comp], {"t.0": "utg000001c"})
    ks = sorted((e.u, e.us, e.v, e.vs) for e in G.edges)
    assert ("utg000001c", 1, "utg000001c", 1) in ks and ks.count(("utg000001c", 1, "utg000001c", 1)) == 1   # explicit ring loop only once
    assert ("utg000001c", 1, "utg000001c", 0) in ks                                                         # hairpin kept


# ---- 3. --keep 1 then resume with an upstream-pruned input
def _two_stage(run, calls):
    reads = run.work / "sample" / "reads.fq"

    def f_sample():
        calls.append("sample")
        reads.write_text("reads")
        (run.work / "sample" / "info.json").write_text("{}")
    st1 = run.stage("sample", [], [run.work / "sample" / "info.json"])
    run.timed("sample", f_sample, st1)

    def f_seed():
        calls.append("seed")
        reads.read_text()                                  # FileNotFoundError when the pruned file is not restored
        (run.work / "seed").mkdir(exist_ok=True)
        (run.work / "seed" / "seed.json").write_text("{}")
    st2 = run.stage("seed", [reads], [run.work / "seed" / "seed.json"], extra=SEED[0])
    run.timed("seed", f_seed, st2)
    return reads


SEED = ["seed_mode=syncasm"]


def test_resume_regenerates_pruned_input(tmp_path):
    SEED[0] = "seed_mode=syncasm"
    calls: list = []
    run = Run(tmp_path / "o", Params(), False, "x")
    reads = _two_stage(run, calls)
    cleanup_work(run, 1)
    assert not reads.exists() and (run.work / "PRUNED.json").exists()
    calls.clear()
    run2 = Run(tmp_path / "o", Params(), True, "x")
    _two_stage(run2, calls)
    assert calls == []                                      # nothing changed: both stages still skipped (pruned input tolerated)
    (run.work / "seed" / ".done").unlink()                  # a downstream stage must rerun -> needs the pruned reads
    run3 = Run(tmp_path / "o", Params(), True, "x")
    _two_stage(run3, calls)
    assert calls == ["sample", "seed"] and reads.exists()
    assert run3.status["stages"]["sample"]["regenerated_for"] == "seed"
    assert str(reads.resolve()) not in json.loads((run.work / "PRUNED.json").read_text())


def test_seed_mode_in_stage_hash(tmp_path):
    SEED[0] = "seed_mode=syncasm"
    calls: list = []
    run = Run(tmp_path / "o", Params(), False, "x")
    _two_stage(run, calls)
    cleanup_work(run, 1)
    calls.clear()
    SEED[0] = "seed_mode=protein"
    run2 = Run(tmp_path / "o", Params(), True, "x")
    _two_stage(run2, calls)
    assert calls == ["sample", "seed"]                      # seed reruns (hash), sample is restored for it, no FileNotFoundError
    SEED[0] = "seed_mode=syncasm"


# ---- Task 2: polish votes on the pad-extended circle, so seam positions get the same coverage / correction as the middle
def test_polish_seam_errors_corrected():
    import random
    from mtasm.core import polish as pl
    from mtasm import tools
    if not tools.find("minimap2"):
        pytest.skip("minimap2 missing")
    rnd = random.Random(3)
    L = 6000
    g = "".join(rnd.choice("ACGT") for _ in range(L))
    gg = g * 3
    reads = [gg[i:i + 1500] for i in range(0, L, 60)]                       # ~25x, reads wrap over the seam
    d = list(g)
    for i in (3, L - 4):
        d[i] = "A" if d[i] != "A" else "C"
    draft = "".join(d)
    draft = draft[:L - 1] + "T" + draft[L - 1:]                             # insertion just before the seam
    draft = draft[:5] + draft[6:]                                           # deletion just after it
    out, st = pl.polish(draft, reads, Params())
    assert len(out) == L and out in g + g and st["per_round"][0]["mean_depth"] > 20
    assert abs(st["per_round"][0]["mean_depth"] - sum(map(len, reads)) / L) < 0.5          # no double counting through the pad copy
    k = int(L * 0.70710678)                                                                 # rotation invariance (the Unicycler trick would add nothing)
    out2, _ = pl.polish(draft[k:] + draft[:k], reads, Params())
    assert len(out2) == L and out2 in g + g


def test_restore_pruned_original_input_missing_clear_error(tmp_path):
    """R5: pruned work file + the original input it came from deleted -> a clear PrunedInputMissing, not a bare FileNotFoundError."""
    import pytest
    from mtasm.pipeline import PrunedInputMissing
    orig = tmp_path / "orig_reads.fq"
    orig.write_text("reads")
    calls: list = []

    def build(run):
        reads = run.work / "sample" / "reads.fq"

        def f_sample():
            calls.append("sample")
            reads.write_text(orig.read_text())
            (run.work / "sample" / "info.json").write_text("{}")
        run.timed("sample", f_sample, run.stage("sample", [orig], [run.work / "sample" / "info.json"]))

        def f_seed():
            reads.read_text()
            (run.work / "seed").mkdir(exist_ok=True)
            (run.work / "seed" / "seed.json").write_text("{}")
        run.timed("seed", f_seed, run.stage("seed", [reads], [run.work / "seed" / "seed.json"]))
        return reads
    run = Run(tmp_path / "o", Params(), False, "x")
    reads = build(run)
    cleanup_work(run, 1)
    assert not reads.exists()
    (run.work / "seed" / ".done").unlink()
    orig.unlink()
    with pytest.raises(PrunedInputMissing, match="orig_reads.fq"):
        build(Run(tmp_path / "o", Params(), True, "x"))
