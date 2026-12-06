"""S8: reads front end (sample / seed / recruit) and pipeline.run_reads (DESIGN 5.2, 7, 8, 11)."""
import json
import random
from types import SimpleNamespace
import pytest
from mtasm.cli import main
from mtasm.config import Params
from mtasm.pipeline import run_reads
from mtasm.reads import recruit as rc, sample as smp, seed as sd

P = Params()


def _fq(path, n, L=200, seed=3, prefix="r"):
    rng = random.Random(seed)
    with open(path, "w") as f:
        for i in range(n):
            s = "".join(rng.choice("ACGT") for _ in range(L))
            f.write(f"@{prefix}{i} x\n{s}\n+\n{'I' * L}\n")
    return path


# ------------------------------------------------------------------------------------------------ sample
def test_sample_passthrough_below_limit(tmp_path):
    fq = _fq(tmp_path / "a.fq", 100)
    info = smp.sample([fq], tmp_path / "s", P)
    assert info["sampled"] is False and info["path"] == str(fq) and info["exact"] and info["est_bases"] == 100 * 200


def test_sample_random_not_prefix_and_deterministic(tmp_path):
    fq = _fq(tmp_path / "a.fq", 2000)
    q = Params(max_input_bases=100_000)         # keep ~25 % of 400 kb
    i1 = smp.sample([fq], tmp_path / "s1", q)
    i2 = smp.sample([fq], tmp_path / "s2", q)
    names = [l[1:].split()[0] for l in open(i1["path"]) if l.startswith("@r")]
    assert i1["sampled"] and 0.15 < len(names) / 2000 < 0.35
    assert open(i1["path"]).read() == open(i2["path"]).read()
    idx = sorted(int(n[1:]) for n in names)
    assert idx[-1] > 1500 and idx[0] < 200 and idx != list(range(len(idx)))     # spread over the whole file (not a prefix)
    q2 = Params(max_input_bases=100_000, seed=2)
    names2 = {l[1:].split()[0] for l in open(smp.sample([fq], tmp_path / "s3", q2)["path"]) if l.startswith("@r")}
    assert names2 != set(names)


def test_sample_independent_of_read_order(tmp_path):
    fq = _fq(tmp_path / "a.fq", 600)
    lines = open(fq).read().split("\n")[:-1]
    recs = ["\n".join(lines[i:i + 4]) for i in range(0, len(lines), 4)]
    random.Random(1).shuffle(recs)
    (tmp_path / "b.fq").write_text("\n".join(recs) + "\n")
    q = Params(max_input_bases=50_000)
    a = {l[1:].split()[0] for l in open(smp.sample([fq], tmp_path / "s1", q)["path"]) if l.startswith("@r")}
    b = {l[1:].split()[0] for l in open(smp.sample([tmp_path / "b.fq"], tmp_path / "s2", q)["path"]) if l.startswith("@r")}
    assert a == b


def test_estimate_extrapolates_from_probe(tmp_path):
    fq = _fq(tmp_path / "a.fq", 3000)           # ~ 0.7 MB
    q = Params(size_probe_bytes=100_000)
    est, exact = smp.estimate_bases(fq, q)
    assert not exact and abs(est - 600_000) / 600_000 < 0.05


# ------------------------------------------------------------------------------------------------ recruit
def _paf(**kw):
    d = dict(qname="r", qlen=10000, qstart=0, qend=10000, strand="+", tname="u", tlen=17000, tstart=5000, tend=15000,
             nmatch=9900, alen=10000, mapq=60, tags={"dv": 0.01})
    d.update(kw)
    return SimpleNamespace(**d, identity=d["nmatch"] / d["alen"], qcov=(d["qend"] - d["qstart"]) / d["qlen"])


def test_recruit_filter_block_identity_cover():
    assert rc.passes(_paf(), 17000, P)
    assert not rc.passes(_paf(alen=900, nmatch=890, qend=900, qlen=900, tend=5900), 17000, P)          # block < 1000
    assert not rc.passes(_paf(tags={"dv": 0.2}), 17000, P)                                               # identity < 0.9
    part = dict(qstart=2000, qend=6000, qlen=10000, alen=4000, nmatch=3960)
    assert not rc.passes(_paf(**part), 17000, P)                                                          # read < 80 % and not at an end
    assert rc.passes(_paf(**part, tstart=100, tend=4100), 17000, P)                                       # alignment reaches a seed end
    assert rc.passes(_paf(**part, tstart=12000, tend=16900), 17000, P)


def test_recruit_short_seed_rule():
    a = _paf(alen=700, nmatch=690, qstart=0, qend=700, qlen=700, tstart=0, tend=700, tlen=800)
    assert not rc.passes(a, 800, Params(recruit_short_frac=1.0))      # 0.8 x 800 = 640 <= 700 only when frac < 1
    assert rc.passes(a, 800, P)                                         # min(1000, 0.8 x 800 = 640) = 640
    assert not rc.passes(_paf(alen=600, nmatch=590, qend=600, qlen=600, tstart=0, tend=600, tlen=800), 800, P)


def test_normalise_depth():
    ids = {f"r{i}": 10000 for i in range(100)}                         # 1 Mb
    kept, depth, sub = rc.normalise(ids, 10_000, P)                     # depth 100 > 50 -> ~30
    assert sub and depth == 100 and 20 <= len(kept) * 10000 / 10_000 <= 40
    kept2, depth2, sub2 = rc.normalise(ids, 40_000, P)                  # depth 25: unchanged
    assert not sub2 and len(kept2) == 100


# ------------------------------------------------------------------------------------------------ seed
def test_select_unitigs_and_gfa(tmp_path):
    g = tmp_path / "x.gfa"
    g.write_text("H\tVN:Z:1.0\nS\tu1\t" + "A" * 1200 + "\tKC:i:4000\nS\tu2\t" + "C" * 1200 + "\tKC:i:1000\nS\tu3\t" + "G" * 600 + "\tKC:i:700\nL\tu1\t+\tu2\t+\t0M\n")
    uts = sd.parse_gfa_unitigs(g)
    assert [(n, len(s), kc) for n, s, kc in uts] == [("u1", 1200, 4000), ("u2", 1200, 1000), ("u3", 600, 700)]
    assert [n for n, _, _ in sd.select_unitigs(uts, 1000, 3.0)] == ["u1"]
    assert [n for n, _, _ in sd.select_unitigs(uts, 500, 0.8)] == ["u1", "u2", "u3"]


# ------------------------------------------------------------------------------------------------ pipeline
def _fixture_reads(fixtures_dir, n):
    return str(fixtures_dir / n / "reads.fq")


def test_pipeline_fixture_a_complete(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    assert run_reads([_fixture_reads(fixtures_dir, "a")], out, Params(threads=2), prefix="a", annotate="fast") == 0
    st = json.loads((out / "status.json").read_text())
    assert st["status"] == "complete" and st["kind"] == "circles" and st["evidence"]["taxon_unchecked"] is True
    assert {"sample", "seed", "recruit", "core"} <= set(st["stages"]) and st["param_hash"]
    truth = json.loads((fixtures_dir / "a" / "truth.json").read_text())["molecules"][0]["length"]
    fa = (out / "a_mt_circles.fasta").read_text().split("\n")
    assert fa[0].startswith(">a_mt_circle_1 circular=yes length=") and "gene_completeness=pcg13/13,rrna2/2" in fa[0]
    L = sum(len(l) for l in fa[1:])
    assert abs(L - truth) <= 10
    assert (out / "mt_circles" / "a_mt_circle_1.fasta").exists()
    for f in ("candidates.tsv", "summary.txt", "variants.tsv"):
        assert (out / f).exists()
    assert (out / "work" / "core" / ".done").exists()


def test_pipeline_fixture_f_three_rings(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    assert run_reads([_fixture_reads(fixtures_dir, "f")], out, Params(threads=2), prefix="f", annotate="fast") == 0
    st = json.loads((out / "status.json").read_text())
    assert st["status"] == "complete"
    assert len([l for l in (out / "f_mt_circles.fasta").read_text().split("\n") if l.startswith(">")]) == 3


def test_keep_work_off_cleans_and_export_still_works(fixtures_dir, tmp_path):
    from mtasm.pipeline import run_export
    out = tmp_path / "o"
    inp = _fixture_reads(fixtures_dir, "a")
    assert run_reads([inp], out, Params(threads=2), prefix="a", annotate="fast") == 0
    st = json.loads((out / "status.json").read_text())
    assert st["work_cleaned"]["files"] >= 1 and (out / "work" / "CLEANUP.log").exists()
    assert (out / "work" / "recruit" / "rec.fq").exists() and (out / "work" / "core" / "result.json").exists()
    assert run_export(out, annotate="fast", prefix="a2") == 0
    assert run_reads([inp], out, Params(threads=2), resume=True, prefix="a", annotate="fast") == 0      # default --keep 1: nothing recomputed
    assert all(v.get("skipped") for v in json.loads((out / "status.json").read_text())["stages"].values())
    out0 = tmp_path / "o0"                                                              # --keep 0: invalidated stages are recomputed
    assert run_reads([inp], out0, Params(threads=2), prefix="a", keep=0, annotate="fast") == 0
    assert run_reads([inp], out0, Params(threads=2), resume=True, prefix="a", annotate="fast") == 0
    s0 = json.loads((out0 / "status.json").read_text())["stages"]
    assert not s0["recruit"].get("skipped") and not s0["seed"].get("skipped")
    out2 = tmp_path / "o2"                                                              # --keep-work == --keep 2
    assert run_reads([inp], out2, Params(threads=2), prefix="a", keep_work=True, annotate="fast") == 0
    assert "work_cleaned" not in json.loads((out2 / "status.json").read_text()) and (out2 / "work/recruit/rec.fq").exists()


def test_pipeline_resume_skips_done_stages(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    inp = _fixture_reads(fixtures_dir, "a")
    assert run_reads([inp], out, Params(threads=2), prefix="a", annotate="fast") == 0                     # default --keep 1: bulk pruned, resume still skips
    assert json.loads((out / "status.json").read_text())["work_cleaned"]["files"] >= 1
    first = (out / "a_mt_circles.fasta").read_text()
    assert run_reads([inp], out, Params(threads=2), resume=True, prefix="a", annotate="fast") == 0
    st = json.loads((out / "status.json").read_text())
    assert all(v.get("skipped") for v in st["stages"].values()), st["stages"]
    assert (out / "a_mt_circles.fasta").read_text() == first
    assert run_reads([inp], out, Params(threads=2, polish_rounds=1), resume=True, prefix="a", annotate="fast") == 0      # Step 6: core-only param
    st = json.loads((out / "status.json").read_text())
    assert {k for k, v in st["stages"].items() if not v.get("skipped")} == {"core"}, st["stages"]
    assert run_reads([inp], out, Params(threads=2, polish_rounds=1, seed=2), resume=True, prefix="a", annotate="fast") == 0   # sample param: nothing reused
    st = json.loads((out / "status.json").read_text())
    assert not any(v.get("skipped") for v in st["stages"].values())


def test_pipeline_no_mt_is_clean_not_found(tmp_path):
    rng = random.Random(5)
    fq = tmp_path / "bg.fq"
    with open(fq, "w") as f:
        for i in range(60):
            s = "".join(rng.choice("ACGT") for _ in range(5000))
            f.write(f"@b{i}\n{s}\n+\n{'I' * 5000}\n")
    out = tmp_path / "o"
    assert run_reads([str(fq)], out, Params(threads=2), annotate="fast") == 0
    st = json.loads((out / "status.json").read_text())
    assert st["status"] == "not_found" and st["kind"] == "none"


def test_cli_reads_wired(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    assert main(["reads", "-i", _fixture_reads(fixtures_dir, "a"), "-o", str(out), "-t", "2", "--prefix", "zz"]) == 0
    assert (out / "zz_mt_circles.fasta").exists()
    assert main(["reads", "-i", str(tmp_path / "missing.fq"), "-o", str(tmp_path / "o2")]) == 2


def test_pipeline_max_cpu_sec_resource_limit(fixtures_dir, tmp_path):
    out = tmp_path / "o"
    assert run_reads([_fixture_reads(fixtures_dir, "a")], out, Params(threads=2, max_cpu_sec=0.001), annotate="fast") == 0
    assert json.loads((out / "status.json").read_text())["status"] == "resource_limit"


def test_seed_foreign_only_path(tmp_path, monkeypatch):
    from mtasm.model import TaxonVote
    gfa = tmp_path / "sa.utg.gfa"
    def fake_run(cmd, **kw):
        (tmp_path / "w").mkdir(exist_ok=True)
        (tmp_path / "w" / "sa.utg.gfa").write_text("S\tu1\t" + "ACGT" * 400 + "\tKC:i:9000\n")
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(sd.tools, "run", fake_run)
    monkeypatch.setattr(sd, "_hit_ids", lambda *a, **k: {"u1"})
    monkeypatch.setattr(sd.taxon, "taxon_vote", lambda *a, **k: {"u1": TaxonVote("out", 0, 5, 5, "Arthropoda")})
    r = sd.seed_syncasm(str(tmp_path / "x.fq"), Params(taxon="Annelida"), tmp_path / "w")
    assert r.status == "foreign_only" and r.groups == {"Arthropoda": 5}
