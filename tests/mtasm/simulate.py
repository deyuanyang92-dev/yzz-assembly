"""Synthetic fixtures (a)-(j) for mtasm (DESIGN 10.1). Deterministic: same seed -> identical bytes.

Real gene sequences (13 PCG + 2 rRNA) come from truth/ERR12760787 (OZ026631.1, curated gbf) so diamond/nhmmer can
hit them. Spacers/control regions/background are seeded random. Reads: HiFi-like, 8-20 kb, 0.1% errors,
uniform strand, plus 5x nuclear-like random background.

CLI: python simulate.py OUTDIR [--seed 1] [--only a,b]
Fixture dir: reads.fq, molecules.fa (truth molecules), contigs.fa (B-side contigs if any), truth.json
"""
from __future__ import annotations
import os
import argparse
import json
import random
import zlib
from pathlib import Path

BENCH = Path(os.environ.get("MTASM_BENCH", "hifimt_bench"))
TRUTH_FA = BENCH / "data/truth/ERR12760787.truth.fa"
TRUTH_GB = BENCH / "data/truth/ERR12760787.truth.annot/05.curated/OZ026631.1.gbf"
FLYE_GFA = BENCH / "runs/himt/ERR13725949/0.5_23/work/himt/flye_output/assembly_graph.gfa"
FOREIGN_NODE = "edge_34"

COMP = str.maketrans("ACGT", "TGCA")
BG_LEN = 100_000
BG_DEPTH = 5.0
READ_LEN = (8000, 20000)
ERR = 0.001
PCG_ORDER = None  # filled by load_genes
PROT_START = {"COX3": 6722, "ND4": 13354}
GAP_LEN = 1200      # fixture (e): coverage gap in a circular mt


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def rand_seq(rng: random.Random, n: int, gc: float = 0.42) -> str:
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=w, k=n))


def fixture_rng(name: str, seed: int) -> random.Random:
    return random.Random(zlib.crc32(name.encode()) * 1000003 + seed)


# ---------------------------------------------------------------- real genes
def load_genes():
    """[(gene, seq_on_molecule_orientation(+ as in truth), strand)] sorted by truth start, non-overlapping."""
    from Bio import SeqIO
    rec = next(SeqIO.parse(str(TRUTH_GB), "genbank"))
    fa = next(SeqIO.parse(str(TRUTH_FA), "fasta"))
    seq = str(fa.seq).upper()
    feats = []
    for f in rec.features:
        if f.type in ("CDS", "rRNA") and "gene" in f.qualifiers:
            loc = f.location
            assert loc is not None and loc.start is not None and loc.end is not None
            ls, le = int(loc.start), int(loc.end)
            feats.append((ls, le, f.qualifiers["gene"][0], loc.strand or 1))
    # COX3 / ND4: curated CDS is truncated at the N-terminus (reference frameshift/stop); use the protein-evidence
    # start (diamond vs KT726962, 0-based) so the full-length gene is in the fixtures (REVIEW_mtasm_S0S3_opus 2(2)).
    feats = [(PROT_START[g] if g in PROT_START else s, e, g, st) for s, e, g, st in feats]
    feats.sort()
    out, last = [], -1
    for s, e, g, st in feats:
        s = max(s, last)
        if e - s < 100:
            continue
        out.append((g, seq[s:e], st))
        last = e
    names = [g for g, _, _ in out]
    assert len(out) == 15 and len(set(names)) == 15, names
    return out


def build_mt(rng, genes, cr_len=2500, spacer=(20, 120), leading_cr=False):
    """Concatenate spacer+gene...; control region random at the end. Returns (seq, [dict gene])."""
    parts, ann, pos = [], [], 0
    for g, s, st in genes:
        sp = rand_seq(rng, rng.randint(*spacer))
        parts.append(sp); pos += len(sp)
        ann.append({"gene": g, "start": pos, "end": pos + len(s), "strand": st})
        parts.append(s); pos += len(s)
    cr = rand_seq(rng, cr_len)
    parts.append(cr)
    return "".join(parts), ann, (pos, pos + cr_len)


def insert_block(seq, ann, at, block):
    nann = []
    for a in ann:
        b = dict(a)
        if b["start"] >= at:
            b["start"] += len(block); b["end"] += len(block)
        nann.append(b)
    return seq[:at] + block + seq[at:], nann


def drop_genes(seq, ann, names):
    """Remove the named gene segments from the molecule (keeps others, shifts coords)."""
    keep = sorted([a for a in ann if a["gene"] in names], key=lambda a: -a["start"])
    for a in keep:
        L = a["end"] - a["start"]
        seq = seq[:a["start"]] + seq[a["end"]:]
        for b in ann:
            if b["start"] >= a["end"]:
                b["start"] -= L; b["end"] -= L
    return seq, [a for a in ann if a["gene"] not in names]


def mutate(rng, s, n_snv):
    s = list(s)
    for i in rng.sample(range(len(s)), n_snv):
        s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    return "".join(s)


# ---------------------------------------------------------------- reads
def add_errors(rng, s, err=ERR):
    exp = len(s) * err
    k = int(exp) + (1 if rng.random() < exp - int(exp) else 0)
    if k == 0:
        return s
    s = list(s)
    for i in sorted(rng.sample(range(len(s)), k), reverse=True):
        t = rng.random()
        if t < 1 / 3:
            s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
        elif t < 2 / 3:
            s.insert(i, rng.choice("ACGT"))
        else:
            del s[i]
    return "".join(s)


def sample_reads(rng, mol, circular, depth, tag, anchored=0.0, exclude=None):
    """Reads until total bases >= depth*len. anchored>0: fraction of reads that start/end exactly at the
    molecule end (linear only)."""
    L = len(mol)
    target = depth * L
    got, reads = 0, []
    while got < target:
        rl = rng.randint(*READ_LEN)
        if circular:
            start = rng.randrange(L)
            if exclude and any(start < xe + k * L and start + rl > xs + k * L for k in (0, 1) for xs, xe in [exclude]):
                continue            # read touches the coverage gap: dropped (fixture e)
            ext = mol * (rl // L + 2)
            seq = ext[start:start + rl]
        else:
            rl = min(rl, L)
            if anchored and rng.random() < anchored:
                start = 0 if rng.random() < 0.5 else L - rl
            else:
                start = rng.randint(0, L - rl)
            seq = mol[start:start + rl]
        strand = "+" if rng.random() < 0.5 else "-"
        if strand == "-":
            seq = revcomp(seq)
        seq = add_errors(rng, seq)
        got += len(seq)
        reads.append((f"mol={tag} pos={start} strand={strand} len={len(seq)}", seq))
    return reads


def background(rng_seed_name, seed):
    rng = fixture_rng("background:" + rng_seed_name, seed)
    return rand_seq(rng, BG_LEN, gc=0.38)


# ---------------------------------------------------------------- fixtures
def _mol(id_, seq, ann, circular, depth, role, **kw):
    d = {"id": id_, "length": len(seq), "genes": ann, "circular": circular, "depth": depth,
         "role": role, "seq": seq}
    d.update(kw)
    return d


def fixture(name: str, seed: int = 1) -> dict:
    """Return dict(name, molecules=[...], contigs=[(id,seq)...], notes). Reads are generated in write_fixture."""
    genes = load_genes()
    rng = fixture_rng(name, seed)
    base_rng = fixture_rng("base", seed)          # same mt backbone in all fixtures
    mt, ann, cr = build_mt(base_rng, genes)
    mols, contigs, notes = [], [], {}
    if name == "a":
        mols = [_mol("mt", mt, ann, True, 30, "circle")]
    elif name == "b":
        r1 = rand_seq(rng, 2400)
        r2 = mutate(rng, r1, 2)                    # 99.9% identical near-repeat
        p1 = ann[2]["end"] + 5
        p2 = ann[9]["end"] + 5
        s, a = insert_block(mt, ann, p2, r2)       # later position first (keeps p1 valid)
        s, a = insert_block(s, a, p1, r1)
        mols = [_mol("mt", s, a, True, 30, "circle", repeat=[p1, p1 + 2400, p2 + 2400, p2 + 4800])]
        notes["repeat_len"] = 2400
    elif name == "c":
        n = int(len(mt) * 1.6)
        mols = [_mol("mt", mt, ann, True, 30, "circle")]
        contigs = [("tandem_1.6x", (mt * 2)[:n])]
        notes["copies"] = 1.6
    elif name == "d":
        fseq = None
        with open(FLYE_GFA) as f:
            for line in f:
                x = line.split("\t")
                if x[0] == "S" and x[1] == FOREIGN_NODE:
                    fseq = x[2].upper(); break
        assert fseq, "foreign node missing"
        mols = [_mol("foreign", fseq, [], True, 56, "foreign")]
    elif name == "e":
        # broken mt: full circular molecule, reads touching a >=1 kb window are dropped (coverage gap), so read
        # ends scatter around the gap instead of piling up at one point (unlike linear fixture h).
        gs = ann[6]["end"] + 10
        gap = [gs, gs + GAP_LEN]
        mols = [_mol("mt", mt, ann, True, 25, "broken", gap=gap)]
        notes["gap"] = gap
    elif name == "f":
        groups = [genes[0:7], genes[7:12], genes[12:15]]
        targets, depths = [8000, 6000, 3000], [40, 80, 15]
        crseq = rand_seq(rng, 1200)
        for i, (grp, tl, dp) in enumerate(zip(groups, targets, depths), 1):
            s, a, _ = build_mt(rng, grp, cr_len=0)
            s, a = s + crseq, a
            if len(s) < tl:
                s += rand_seq(rng, tl - len(s))
            mols.append(_mol(f"circ{i}", s, a, True, dp, "circle", control_region=[0, 0]))
        # fix control-region coordinates (CR sits before padding)
        for m in mols:
            idx = m["seq"].find(crseq)
            m["control_region"] = [idx, idx + 1200]
        mini = crseq + rand_seq(rng, 800)
        mols.append(_mol("minicircle", mini, [], True, 30, "minicircle", control_region=[0, 1200]))
    elif name == "g":
        snv_pos = sorted(rng.sample(range(2000, len(mt) - 2000), 3))
        hs = list(mt)
        for p in snv_pos:
            hs[p] = rng.choice([c for c in "ACGT" if c != mt[p]])
        h_snv = "".join(hs)
        dstart = ann[5]["end"] + 100
        h_del = mt[:dstart] + mt[dstart + 300:]
        mols = [_mol("mt", mt, ann, True, 30, "circle",
                     variants={"snv_pos": snv_pos, "snv_freq": 0.20, "del": [dstart, dstart + 300], "del_freq": 0.25})]
        notes["haplotypes"] = {"ref": 0.55, "snv": 0.20, "del": 0.25}
        notes["hap_seqs"] = {"ref": mt, "snv": h_snv, "del": h_del}
    elif name == "h":
        tir = rand_seq(rng, 200)
        core = mt[:14600]
        lin = tir + core + revcomp(tir)
        ca = [a for a in ann if a["end"] <= 14600]
        for a in ca:
            a["start"] += 200; a["end"] += 200
        mols = [_mol("linear", lin, ca, False, 30, "linear_molecule", tir=200)]
    elif name == "i":
        s, a = drop_genes(mt, [dict(x) for x in ann], {"ATP8", "ND4L"})
        mols = [_mol("mt", s, a, True, 30, "circle")]
    elif name == "j":
        plas = rand_seq(rng, 5000)
        mols = [_mol("mt", mt, ann, True, 30, "circle"), _mol("plasmid", plas, [], True, 200, "unassigned_circle")]
    else:
        raise KeyError(name)
    return {"name": name, "molecules": mols, "contigs": contigs, "notes": notes}


ALL = list("abcdefghij")


def write_fixture(outdir, name: str, seed: int = 1) -> Path:
    fx = fixture(name, seed)
    d = Path(outdir) / name
    d.mkdir(parents=True, exist_ok=True)
    rng = fixture_rng("reads:" + name, seed)
    reads = []
    if name == "g":
        hs = fx["notes"]["hap_seqs"]
        for hn, frac in fx["notes"]["haplotypes"].items():
            reads += sample_reads(rng, hs[hn], True, 30 * frac, f"mt:{hn}")
    else:
        for m in fx["molecules"]:
            anch = 0.6 if m["role"] == "linear_molecule" else 0.0
            reads += sample_reads(rng, m["seq"], m["circular"], m["depth"], m["id"], anchored=anch,
                                  exclude=tuple(m["gap"]) if m.get("gap") else None)
    reads += sample_reads(rng, background(name, seed), False, BG_DEPTH, "bg")
    rng.shuffle(reads)
    with open(d / "reads.fq", "w") as f:
        for i, (h, s) in enumerate(reads):
            f.write(f"@{name}_r{i} {h}\n{s}\n+\n{'I' * len(s)}\n")
    with open(d / "molecules.fa", "w") as f:
        for m in fx["molecules"]:
            f.write(f">{m['id']}\n{m['seq']}\n")
    if fx["contigs"]:
        with open(d / "contigs.fa", "w") as f:
            for i, s in fx["contigs"]:
                f.write(f">{i}\n{s}\n")
    truth = {"name": name, "seed": seed, "n_reads": len(reads),
             "molecules": [{k: v for k, v in m.items() if k != "seq"} for m in fx["molecules"]],
             "contigs": [(i, len(s)) for i, s in fx["contigs"]],
             "notes": {k: v for k, v in fx["notes"].items() if k != "hap_seqs"}}
    (d / "truth.json").write_text(json.dumps(truth, indent=1, sort_keys=True))
    return d


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--only", default=",".join(ALL))
    a = ap.parse_args(argv)
    for n in a.only.split(","):
        write_fixture(a.outdir, n, a.seed)
        print("wrote", n)


if __name__ == "__main__":
    main()
