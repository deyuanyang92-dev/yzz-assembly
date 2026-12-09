"""T16a: A1 competitive polish, A2 syncasm crash after utg.gfa, A3 taxon absent from the library, A4 tiny unassigned circles, A5 escalation_skipped."""
import random
import shutil
import subprocess
from types import SimpleNamespace

import pytest

from mtasm.config import Params
from mtasm.core import decide as dc, paths, polish, taxon
from mtasm.model import PathCand, Replicon, TaxonVote
from mtasm import pipeline as pl
from mtasm.reads import seed as sd
from mtasm.io.gfa import parse_gfa_unitigs

HAS_MM = shutil.which("minimap2") is not None


@pytest.fixture(autouse=True)
def _no_ncbi_taxonomy(monkeypatch, tmp_path):
    """R4: climbing an absent taxon reads the NCBI taxonomy sqlite; the tests that need it set their own."""
    monkeypatch.setenv("MTASM_TAXA_DB", str(tmp_path / "no_such_taxa.sqlite"))
    taxon._resolve.cache_clear()
    yield
    taxon._resolve.cache_clear()


# ------------------------------------------------------------------ A1
def _rand(rnd, n):
    return "".join(rnd.choice("ACGT") for _ in range(n))


def _diverge(rnd, s, frac, conserved=(0, 0)):
    """substitutions at rate frac, except a conserved stretch [a, b) with 1 % (a haplotype pair that shares blocks)."""
    out = []
    for i, c in enumerate(s):
        f = 0.01 if conserved[0] <= i < conserved[1] else frac
        out.append(rnd.choice([x for x in "ACGT" if x != c]) if rnd.random() < f else c)
    return "".join(out)


def _reads(rnd, mol, n, rl=2500, tag="r"):
    d = mol + mol
    out = []
    for j in range(n):
        s = rnd.randint(0, len(mol) - 1)
        out.append((f"{tag}{j}", d[s:s + rl]))
    return out


def _fq(path, recs):
    with open(path, "w") as f:
        for n, s in recs:
            f.write(f"@{n}\n{s}\n+\n{'I' * len(s)}\n")


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_polish_all_low_depth_haplotype_not_rewritten(tmp_path):
    rnd = random.Random(5)
    F = _rand(rnd, 6000)
    M = _diverge(rnd, F, 0.17, conserved=(1000, 3500))           # ~83 % identical overall, long conserved block
    reads = _reads(rnd, F, 100, tag="F") + _reads(rnd, M, 20, tag="M")      # depth ~5:1
    fq = tmp_path / "r.fq"
    _fq(fq, reads)
    p = Params(threads=4)
    old, ost = polish.polish(M, str(fq), p)                     # old behaviour: every read votes
    pol = polish.polish_all({"F": F, "M": M}, str(fq), p, tmp_path)
    assert pol["F"][0] == F
    assert pol["M"][0] == M                                      # the low-depth haplotype keeps its own bases
    assert not pol["M"][1].get("suspect")
    assert old != M or ost.get("suspect")                        # the pre-T16a polish (all reads vote) rewrites M, or the same-basis guard now rejects it


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_polish_all_fixes_errors_with_own_reads(tmp_path):
    rnd = random.Random(8)
    truth = _rand(rnd, 5000)
    asm = truth[:2000] + ("A" if truth[2000] != "A" else "C") + truth[2001:]          # one substitution
    _fq(tmp_path / "r.fq", _reads(rnd, truth, 40))
    pol = polish.polish_all({"x": asm}, str(tmp_path / "r.fq"), Params(threads=4), tmp_path)
    assert pol["x"][0] == truth and pol["x"][1]["changes"] == 1


def _mut(rnd, s, n):
    s = list(s)
    for i in rnd.sample(range(len(s)), n):
        s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[i]]
    return "".join(s)


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
@pytest.mark.parametrize("nerr", [40, 100, 250])
def test_polish_all_reviewer_simulation(tmp_path, nerr):
    """16 kb random circle, 200 x 8 kb reads at 0.2 % error, draft with nerr injected errors: the guard must not reject a legit polish and
    the residual errors must be <= those of the single-replicon polish (expected 0)."""
    rnd = random.Random(1)
    L = 16000
    truth = _rand(rnd, L)
    rd = [_mut(rnd, (truth * 2)[st:st + 8000], 16) for st in (rnd.randrange(L) for _ in range(200))]
    d = _mut(rnd, truth, nerr)
    p = Params(threads=8)
    err = lambda a: sum(x != y for x, y in zip(a, truth)) if len(a) == len(truth) else 10 ** 6
    old, _ = polish.polish(d, rd, p, tmp_path)
    new, st = polish.polish_all({"0": d}, rd, p, tmp_path)["0"]
    assert not st.get("suspect")
    assert err(new) <= err(old)
    assert err(new) == 0


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_polish_guard_rejects_round_that_hurts(tmp_path, monkeypatch):
    rnd = random.Random(9)
    truth = _rand(rnd, 5000)
    _fq(tmp_path / "r.fq", _reads(rnd, truth, 60))
    bad = lambda seq, pafs, p: (_mut(random.Random(3), seq, 50), {"sub": 50, "del": 0, "ins": 0, "changes": 50, "mean_depth": 10.0})
    monkeypatch.setattr(polish, "_vote_round", bad)
    pol = polish.polish_all({"x": truth}, str(tmp_path / "r.fq"), Params(threads=4), tmp_path)
    assert pol["x"][0] == truth and pol["x"][1]["suspect"] and pol["x"][1]["suspect_rounds"] == [1] and pol["x"][1]["changes"] == 0
    seq, st = polish.polish(truth, str(tmp_path / "r.fq"), Params(threads=4), tmp_path)           # polish_compete=False path: same guard
    assert seq == truth and st["suspect"]


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_polish_all_no_reads_warning(tmp_path):
    rnd = random.Random(2)
    a, b = _rand(rnd, 4000), _rand(rnd, 4000)
    _fq(tmp_path / "r.fq", _reads(rnd, a, 40))
    pol = polish.polish_all({"a": a, "b": b}, str(tmp_path / "r.fq"), Params(threads=4), tmp_path)
    assert pol["b"][1].get("no_reads") and pol["b"][0] == b
    w: list = []
    pl._polish_note(w, SimpleNamespace(id="b"), pol["b"][1])
    assert w == ["polish_no_reads:b"]


@pytest.mark.skipif(not HAS_MM, reason="minimap2")
def test_polish_foreign_reads_discarded_and_tie_priority(tmp_path):
    rnd = random.Random(4)
    a = _rand(rnd, 4000)
    f = _diverge(rnd, a, 0.1)
    _fq(tmp_path / "r.fq", _reads(rnd, a, 40, tag="a") + _reads(rnd, f, 40, tag="f"))
    al = polish.assign_reads({"a": a * 2, "f": f * 2}, str(tmp_path / "r.fq"), Params(threads=4), tmp_path)
    assert {x.qname[0] for x in al["a"]} == {"a"} and {x.qname[0] for x in al["f"]} == {"f"}
    pol = polish.polish_all({"a": a}, str(tmp_path / "r.fq"), Params(threads=4), tmp_path, extra={"f": f})
    assert pol["a"][0] == a
    ident = {"c": a, "p": a}                                      # identical references tie: priority decides
    al = polish.assign_reads({k: v * 2 for k, v in ident.items()}, str(tmp_path / "r.fq"), Params(threads=4), tmp_path, prio={"c": 0, "p": 2})
    assert al["p"] == [] and al["c"]


def test_outlier_filter():
    mk = lambda nm: SimpleNamespace(tags={"NM": nm}, alen=1000, nmatch=1000 - nm, identity=1 - nm / 1000)
    al = [mk(2) for _ in range(20)] + [mk(60)]
    out = polish._outlier_filter(al, Params())
    assert len(out) == 20 and all(a.tags["NM"] == 2 for a in out)


def test_polish_all_no_reads_is_noop():
    assert polish.polish_all({"a": "acgt"}, None) == {"a": ("ACGT", {"rounds": 0, "changes": 0, "per_round": [], "mean_depth": 0.0})}


def test_polish_note_warning():
    w: list = []
    pl._polish_note(w, SimpleNamespace(id="c1"), {"suspect": True, "suspect_rounds": [2]})
    pl._polish_note(w, SimpleNamespace(id="c2"), {"changes": 3})
    assert w == ["polish_suspect:c1:round2"]


# ------------------------------------------------------------------ A2
GFA_OK = "S\tu1\t" + "ACGT" * 300 + "\tKC:i:5000\nS\tu2\t" + "GGCA" * 200 + "\tKC:i:2000\n"


def _fake_syncasm(monkeypatch, tmp_path, rc, gfa_text, log=""):
    def fake_run(cmd, **kw):
        (tmp_path / "w").mkdir(parents=True, exist_ok=True)
        if gfa_text is not None:
            (tmp_path / "w" / "sa.utg.gfa").write_text(gfa_text)
        (tmp_path / "w" / "syncasm.log").write_text(log)
        return subprocess.CompletedProcess(cmd, rc)
    monkeypatch.setattr(sd.tools, "run", fake_run)
    monkeypatch.setattr(sd, "_hit_ids", lambda fa, p, wd, tag: set())


P = dict(seed_min_len=500, seed_min_kc_per_bp=1.0, weak_min_len=500, weak_min_kc_per_bp=1.0)


def test_syncasm_crash_after_utg_is_used(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, 139, GFA_OK)
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert r.n_unitigs == 2 and "syncasm_crash_after_utg" in r.warnings and r.evidence["syncasm_exit"] == 139


def test_syncasm_crash_without_gfa_falls_back_to_protein(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, 139, None)
    called = {}

    def fake_protein(reads, p, wd):
        called["wd"] = str(wd)
        return sd.SeedResult(status="not_found", mode="protein")
    monkeypatch.setattr(sd, "seed_protein", fake_protein)
    monkeypatch.setattr(sd.taxon, "absent_in_db", lambda p: False)
    r = sd.seed("x.fq", Params(**P, syncasm_max_bases=0), tmp_path / "w")
    assert r.mode == "protein" and "syncasm_failed_protein_seed_fallback" in r.warnings and "protein_fallback" in called["wd"]


def test_syncasm_truncated_gfa_raises(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, 139, GFA_OK.rstrip("\n"))
    with pytest.raises(sd.tools.ToolError):
        sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    f = tmp_path / "t.gfa"
    f.write_text(GFA_OK.rstrip("\n"))
    with pytest.raises(ValueError):
        parse_gfa_unitigs(f)
    f.write_text(GFA_OK)
    assert len(parse_gfa_unitigs(f)) == 2


def test_syncasm_segv_after_utg_is_used(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, -11, GFA_OK)                  # real N3 case: SIGSEGV in cleanup after sa.utg.gfa was written
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert r.n_unitigs == 2 and "syncasm_crash_after_utg" in r.warnings
    _fake_syncasm(monkeypatch, tmp_path, -11, GFA_OK.rstrip("\n"))      # cut file: error
    with pytest.raises(sd.tools.ToolError):
        sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")


def test_syncasm_killed_by_signal_is_resource_limit(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, -9, GFA_OK)
    with pytest.raises(sd.tools.ToolError, match="resource_limit.*9"):
        sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    monkeypatch.setattr(sd, "seed_protein", lambda *a, **k: pytest.fail("no protein fallback on a signal"))
    with pytest.raises(sd.tools.ToolError, match="resource_limit"):
        sd.seed("x.fq", Params(**P, syncasm_max_bases=0), tmp_path / "w")


def test_syncasm_crash_empty_gfa_and_no_fallback_for_other_errors(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, 1, "")
    with pytest.raises(sd.tools.ToolError):
        sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")


def test_syncasm_clean_exit_has_no_warning(tmp_path, monkeypatch):
    _fake_syncasm(monkeypatch, tmp_path, 0, GFA_OK)
    r = sd._seed_syncasm_on("x.fq", Params(**P), tmp_path / "w")
    assert not r.warnings and not r.evidence


# ------------------------------------------------------------------ A3
def _faa(tmp_path, lineages):
    with open(tmp_path / "metasm.faa", "w") as f:
        for i, lin in enumerate(lineages):
            f.write(f">NC_{i}.1|cox1|5|{lin}\nMKV\n")
    from mtasm.qc import geneqc
    geneqc.load_db_index.cache_clear()


def test_absent_in_db(tmp_path, monkeypatch):
    _faa(tmp_path, ["Metazoa;Arthropoda;Chelicerata", "Metazoa;Annelida;Polychaeta"])
    monkeypatch.setenv("MTASM_DB", str(tmp_path))
    assert taxon.absent_in_db(Params(taxon="Psocodea"))
    assert not taxon.absent_in_db(Params(taxon="annelida"))
    assert not taxon.absent_in_db(Params())
    monkeypatch.setenv("MTASM_DB", str(tmp_path / "nodb"))
    assert not taxon.absent_in_db(Params(taxon="Psocodea"))              # no library FASTA: cannot tell


def test_absent_taxon_votes_neutral_and_warns(tmp_path, monkeypatch):
    _faa(tmp_path, ["Metazoa;Arthropoda;Chelicerata", "Metazoa;Annelida;Polychaeta"])
    monkeypatch.setenv("MTASM_DB", str(tmp_path))
    monkeypatch.setattr(taxon, "run_diamond", lambda *a, **k: [["u1", "NC_0.1|cox1|5|Metazoa;Arthropoda;Chelicerata", "100", "1", "300"]])
    v = taxon.taxon_vote(tmp_path / "x.fa", "Psocodea", Params(taxon="Psocodea"), tmp_path)
    assert v["u1"].verdict == "neutral"
    v = taxon.taxon_vote(tmp_path / "x.fa", "Annelida", Params(taxon="Annelida"), tmp_path)
    assert v["u1"].verdict == "out"                                       # a taxon that IS in the library still votes out
    monkeypatch.setattr(sd, "seed_syncasm", lambda *a, **k: sd.SeedResult())
    r = sd.seed("x.fq", Params(taxon="Psocodea"), tmp_path / "w")
    assert "taxon_absent_in_db" in r.warnings


def test_absent_taxon_climbs_to_library_ancestor(tmp_path, monkeypatch):
    _faa(tmp_path, ["Metazoa;Arthropoda;Chelicerata", "Metazoa;Annelida;Polychaeta"])
    monkeypatch.setenv("MTASM_DB", str(tmp_path))
    taxon._resolve.cache_clear()
    monkeypatch.setattr(taxon, "MIN_ACC", 1)                              # one accession per lineage in this toy library
    monkeypatch.setattr(taxon, "_ancestors", lambda t: ["Paraneoptera", "Insecta", "Arthropoda", "Metazoa"] if t == "Psocodea" else [])
    assert taxon.resolve_taxon(Params(taxon="Psocodea")) == ("resolved", "Arthropoda")
    assert not taxon.absent_in_db(Params(taxon="Psocodea"))
    assert taxon.taxon_warnings(Params(taxon="Psocodea")) == ["taxon_resolved_to:Arthropoda"]
    assert taxon.resolve_taxon(Params(taxon="Annelida"))[0] == "present"
    assert taxon.resolve_taxon(Params(taxon="Nonexistus")) == ("absent", "Nonexistus")
    assert taxon.taxon_warnings(Params(taxon="Nonexistus")) == ["taxon_absent_in_db"]
    monkeypatch.setattr(taxon, "run_diamond", lambda *a, **k: [["u1", "NC_0.1|cox1|5|Metazoa;Arthropoda;Chelicerata", "100", "1", "300"]])
    assert taxon.taxon_vote(tmp_path / "x.fa", "Psocodea", Params(taxon="Psocodea"), tmp_path)["u1"].verdict == "in"     # votes as Arthropoda
    monkeypatch.setattr(sd, "seed_syncasm", lambda *a, **k: sd.SeedResult())
    assert "taxon_resolved_to:Arthropoda" in sd.seed("x.fq", Params(taxon="Psocodea"), tmp_path / "w").warnings
    taxon._resolve.cache_clear()


def test_ancestors_from_ete_sqlite(tmp_path, monkeypatch):
    import sqlite3
    db = tmp_path / "t.sqlite"
    c = sqlite3.connect(db)
    c.execute("CREATE TABLE species (taxid INT PRIMARY KEY, parent INT, spname VARCHAR(50) COLLATE NOCASE, common VARCHAR(50), rank VARCHAR(50), track TEXT)")
    c.execute("CREATE TABLE synonym (taxid INT, spname VARCHAR(50) COLLATE NOCASE, PRIMARY KEY (spname, taxid))")
    c.executemany("INSERT INTO species VALUES (?,?,?,?,?,?)", [(3, 2, "Psocodea", "", "o", "3,2,1"), (2, 1, "Insecta", "", "c", "2,1"), (1, 0, "root", "", "r", "1")])
    c.commit()
    c.close()
    monkeypatch.setenv("MTASM_TAXA_DB", str(db))
    assert taxon._ancestors("psocodea") == ["Insecta", "root"]
    assert taxon._ancestors("nothing") == []


# ------------------------------------------------------------------ A4
def _unassigned(i, n):
    c = PathCand(id=f"u{i}", seq="A" * n, length=n)
    r = Replicon(id=c.id, best=c, role="unassigned_circle")
    return r


def test_tiny_unassigned_circles_dropped():
    rs = paths.RepliconSet(unassigned=[_unassigned(1, 60), _unassigned(2, 99), _unassigned(3, 100), _unassigned(4, 800)])
    d = dc.decide(rs, Params(), has_reads=True)
    assert [r.id for r in d.excluded] == ["u3", "u4"] and d.dropped_tiny == 2


# ------------------------------------------------------------------ A5
@pytest.mark.parametrize("kw,exp", [
    (dict(p=Params(escalate_depth=0.0)), "escalation_off"),
    (dict(assembler="flye"), "assembler:flye"),
    (dict(terminal="not_found"), "terminal:not_found"),
    (dict(rec=None), "no_recruit"),
    (dict(lvl=2), "max_steps:2"),
    (dict(rec={"subsampled": True}), "subsampled"),
    (dict(info={"frac": 1.0}), "full_input_used"),
])
def test_skip_reason(kw, exp):
    a = dict(p=Params(), info={"frac": 0.1}, rec={"subsampled": False}, terminal=None, assembler="sdbg", lvl=0,
             run=SimpleNamespace(over_budget=lambda: False))
    a.update(kw)
    assert pl._skip_reason(a["p"], a["info"], a["rec"], a["terminal"], a["assembler"], a["lvl"], a["run"]) == exp


# ------------------------------------------------------------------ Opus review fixes (guard basis, coverage, thin ancestor)
def _pf(q, alen, nm):
    return SimpleNamespace(qname=q, alen=alen, nmatch=alen - nm, identity=1 - nm / alen, tags={"NM": nm})


def _guard(monkeypatch, old, new):
    calls = []

    def fake_map(refs, reads, p, workdir=None, **k):
        calls.append(list(refs.values())[0])
        return {"ref": old if len(calls) == 1 else new}
    monkeypatch.setattr(polish.circ, "map_reads", fake_map)
    monkeypatch.setattr(polish.circ, "ext_seq", lambda s, pad: s)
    ok = polish._guard_ok("OLDSEQ", "NEWSEQ", [_pf("r%d" % i, 1000, 5) for i in range(10)], [("r%d" % i, "A") for i in range(10)], 0, Params())
    return ok, calls


def test_guard_maps_same_reads_to_old_and_new(monkeypatch):
    mk = lambda nm, n=10, al=1000: [_pf("r%d" % i, al, nm) for i in range(n)]
    ok, calls = _guard(monkeypatch, mk(5), mk(5))
    assert ok and calls == ["OLDSEQ", "NEWSEQ"]               # both sides are a fresh mapping of the same reads
    assert _guard(monkeypatch, mk(5), mk(8))[0] is False       # worse agreement
    assert _guard(monkeypatch, mk(5), mk(2))[0] is True


def test_guard_same_filter_both_sides(monkeypatch):
    base = [_pf("r%d" % i, 1000, 2) for i in range(20)]
    out = [_pf("x", 1000, 80)]
    # an outlier read on the old side only must not make the old look worse than the new (same filter on both)
    assert _guard(monkeypatch, base + out, base)[0] is True
    assert _guard(monkeypatch, base, base + out)[0] is True


def test_guard_rejects_empty_or_short_new_alignment(monkeypatch):
    mk = lambda al, n=10: [_pf("r%d" % i, al, 1) for i in range(n)]
    assert _guard(monkeypatch, mk(1000), [])[0] is False
    assert _guard(monkeypatch, mk(1000), mk(940))[0] is False      # < 0.95 x old aligned length
    assert _guard(monkeypatch, mk(1000), [_pf("r%d" % i, 960, 0) for i in range(10)])[0] is True


def test_taxon_no_ancestor_with_min_acc_is_absent(tmp_path, monkeypatch):
    _faa(tmp_path, ["Metazoa;Arthropoda;Chelicerata", "Metazoa;Annelida;Polychaeta"])
    monkeypatch.setenv("MTASM_DB", str(tmp_path))
    taxon._resolve.cache_clear()
    monkeypatch.setattr(taxon, "MIN_ACC", 10**6)
    monkeypatch.setattr(taxon, "_ancestors", lambda t: ["Insecta", "Arthropoda", "Metazoa"])
    assert taxon.resolve_taxon(Params(taxon="Psocodea")) == ("absent", "Psocodea")
    assert taxon.taxon_warnings(Params(taxon="Psocodea")) == ["taxon_absent_in_db"]
