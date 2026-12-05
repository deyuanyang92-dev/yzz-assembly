"""Annotation of one sequence for export (DESIGN 8): annotate(fasta, mode) -> (gb, gff, genes).

mode "mitom": the user's Mitom tool (`mitom run`, conda env mitotools / PATH). Any failure falls back to "fast" and the
fallback is recorded in the result (.mode = mode actually used, .note = why).
mode "fast":  core/genes.py (diamond blastx on ann.dmnd + nhmmer rRNA HMMs); no tRNAs. Gene boundaries are the
alignment extents (not start/stop curated), see docs/IMPL_mtasm.md S9.
genes: list of dicts {gene, type, contig, start (1-based), end, strand (+/-), partial (no|5prime|3prime|both), nt, aa, qcov}
extracted from the shipped .gb with MitoFinder's rule (CDS / rRNA, name = /gene else /product, split at "_").
"""
from __future__ import annotations
import re
import shutil
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, BeforePosition, AfterPosition
from Bio.SeqRecord import SeqRecord

from .. import tools
from ..config import Params, ExportParams
from ..core import genes as cg
from ..io.fastx import read_fastx, write_fasta

_PRODUCT = {"ATP6": "ATP synthase F0 subunit 6", "ATP8": "ATP synthase F0 subunit 8", "COX1": "cytochrome c oxidase subunit I",
            "COX2": "cytochrome c oxidase subunit II", "COX3": "cytochrome c oxidase subunit III", "CYTB": "cytochrome b",
            "ND1": "NADH dehydrogenase subunit 1", "ND2": "NADH dehydrogenase subunit 2", "ND3": "NADH dehydrogenase subunit 3",
            "ND4": "NADH dehydrogenase subunit 4", "ND4L": "NADH dehydrogenase subunit 4L", "ND5": "NADH dehydrogenase subunit 5",
            "ND6": "NADH dehydrogenase subunit 6", "rrnL": "16S ribosomal RNA", "rrnS": "12S ribosomal RNA"}


class AnnotResult(tuple):
    """(gb, gff, genes) plus .mode (used), .requested, .note, .tbl, .seq_changed."""
    def __new__(cls, gb, gff, genes, mode, requested, note="", tbl=None, seq_changed=False):
        o = super().__new__(cls, (gb, gff, genes))
        o.mode, o.requested, o.note, o.tbl, o.seq_changed = mode, requested, note, tbl, seq_changed
        return o

    def info(self) -> dict:
        return {"requested": self.requested, "used": self.mode, "note": self.note, "n_genes": len(self[2]),
                "seq_changed": self.seq_changed}


def clade_for(taxon: str | None, xp: ExportParams) -> str:
    if taxon:
        for tok in re.split(r"[;,\s]+", taxon.lower()):
            if tok in xp.mitom_clade_map:
                return xp.mitom_clade_map[tok]
    return xp.mitom_default_clade


# ------------------------------------------------------------------------------------------------ gb -> genes / gff
def feature_name(f: SeqFeature) -> str | None:
    """MitoFinder rule: /gene else /product, whitespace removed, cut at the first "_"."""
    q = f.qualifiers
    n = q["gene"][0] if "gene" in q else (q["product"][0] if "product" in q else None)
    if n is None:
        return None
    n = "".join(n.split()).split("_")[0]
    return cg.canon_gene(n) or n


def _partial_flags(f: SeqFeature) -> tuple[bool, bool]:
    loc = f.location
    lo, hi = loc.parts[0].start, loc.parts[-1].end
    if f.location.strand == -1:
        lo, hi = loc.parts[-1].start, loc.parts[0].end
        return isinstance(hi, AfterPosition), isinstance(lo, BeforePosition)      # (5', 3')
    return isinstance(lo, BeforePosition), isinstance(hi, AfterPosition)


def genes_from_gb(gb, qcov: dict | None = None) -> list[dict]:
    """CDS and rRNA features of every record in gb, as MitoFinder's extract rule would write them."""
    out = []
    for rec in SeqIO.parse(str(gb), "genbank"):
        for f in rec.features:
            if not (f.type.lower() == "cds" or f.type == "rRNA"):
                continue
            name = feature_name(f)
            if name is None:
                continue
            p5, p3 = _partial_flags(f)
            part = "both" if p5 and p3 else "5prime" if p5 else "3prime" if p3 else "no"
            out.append({"gene": name, "type": "CDS" if f.type.lower() == "cds" else "rRNA", "contig": rec.id,
                        "start": int(f.location.start) + 1, "end": int(f.location.end),
                        "strand": "-" if f.location.strand == -1 else "+", "partial": part,
                        "nt": str(f.extract(rec.seq)), "aa": (f.qualifiers.get("translation") or [""])[0],
                        "qcov": (qcov or {}).get((rec.id, name))})
    return out


def write_gff(gb, gff) -> Path:
    lines = ["##gff-version 3"]
    for rec in SeqIO.parse(str(gb), "genbank"):
        lines.append(f"##sequence-region {rec.id} 1 {len(rec.seq)}")
        for i, f in enumerate(rec.features, 1):
            if f.type == "source":
                continue
            nm = (f.qualifiers.get("gene") or f.qualifiers.get("product") or [f.type])[0]
            st = "-" if f.location.strand == -1 else "+"
            parts = f.location.parts if f.type.lower() == "cds" else [f.location]
            for j, pt in enumerate(parts):
                at = f"ID={f.type}_{i}_{j + 1};Name={nm}"
                if "product" in f.qualifiers:
                    at += ";product=" + f.qualifiers["product"][0].replace(";", ",")
                lines.append("\t".join(str(x) for x in (rec.id, "mtasm", f.type, int(pt.start) + 1, int(pt.end), ".", st,
                                                       "0" if f.type.lower() == "cds" else ".", at)))
    Path(gff).write_text("\n".join(lines) + "\n")
    return Path(gff)


def write_tbl(gb, tbl) -> Path:
    """Minimal NCBI feature table of the gb (only used when Mitom did not supply its own)."""
    out = []
    for rec in SeqIO.parse(str(gb), "genbank"):
        out.append(f">Feature {rec.id}")
        for f in rec.features:
            if f.type == "source":
                continue
            st = f.location.strand == -1
            a, b = int(f.location.start) + 1, int(f.location.end)
            p5, p3 = _partial_flags(f)
            sa, sb = ("<" if (p5 and not st) or (p3 and st) else "") + str(a), (">" if (p3 and not st) or (p5 and st) else "") + str(b)
            out.append(f"{sb if st else sa}\t{sa if st else sb}\t{f.type}")
            for k, v in f.qualifiers.items():
                if k not in ("translation", "transl_except", "note"):
                    out.append(f"\t\t\t{k}\t{v[0]}")
    Path(tbl).write_text("\n".join(out) + "\n")
    return Path(tbl)


# ------------------------------------------------------------------------------------------------ fast mode
def _build_gb(rec_id: str, seq: str, hits, topology: str, p: Params, xp: ExportParams, gb: Path) -> dict:
    """GenBank from GeneHit list (0-based half-open on seq). Returns {(rec_id, gene): qcov}."""
    L = len(seq)
    sr = SeqRecord(Seq(seq), id=rec_id, name=rec_id[:16], description="mtasm fast annotation",
                   annotations={"molecule_type": "DNA", "topology": topology, "organelle": "mitochondrion"})
    sr.features.append(SeqFeature(FeatureLocation(0, L, strand=1), type="source",
                                  qualifiers={"organelle": ["mitochondrion"], "mol_type": ["genomic DNA"]}))
    qc = {}
    edge = 0 if topology == "circular" else xp.partial_edge
    for h in sorted(hits, key=lambda h: h.start):
        s, e, st = h.start, h.end, (1 if h.strand >= 0 else -1)
        is_cds = h.gene in p.pcg_names
        if is_cds:
            e = e - ((e - s) % 3) if st == 1 else e
            s = s + ((e - s) % 3) if st == -1 else s
        lo = BeforePosition(s) if (edge and s <= edge) else s
        hi = AfterPosition(e) if (edge and e >= L - edge) else e
        loc = FeatureLocation(lo, hi, strand=st)
        q = {"gene": [h.gene]}
        gf = SeqFeature(loc, type="gene", qualifiers={"gene": [h.gene]})
        if is_cds:
            nt = Seq(seq[s:e]).reverse_complement() if st == -1 else Seq(seq[s:e])
            q.update(product=[_PRODUCT[h.gene]], transl_table=[str(p.gencode)], codon_start=["1"],
                     translation=[str(nt.translate(table=p.gencode)).rstrip("*").replace("*", "X")])
            cf = SeqFeature(loc, type="CDS", qualifiers=q)
        else:
            q.update(product=[_PRODUCT.get(h.gene, h.gene)])
            cf = SeqFeature(loc, type="rRNA", qualifiers=q)
        sr.features += [gf, cf]
        qc[(rec_id, h.gene)] = round(h.qcov, 3)
    SeqIO.write(sr, str(gb), "genbank")
    return qc


def _fast(fasta: Path, outdir: Path, p: Params, xp: ExportParams, topology: str) -> tuple[Path, dict]:
    recs = list(read_fastx(str(fasta)))
    if len(recs) != 1:
        raise ValueError(f"annotate() takes one record, got {len(recs)}")
    r = recs[0]
    wd = outdir / "fast"
    wd.mkdir(parents=True, exist_ok=True)
    hits = cg.locate_pcg(fasta, p, wd) + cg.locate_rrna(fasta, p, wd)
    gb = outdir / f"{r.name}.gb"
    return gb, _build_gb(r.name, r.seq.upper(), hits, topology, p, xp, gb)


# ------------------------------------------------------------------------------------------------ mitom mode
def _mitom(fasta: Path, outdir: Path, p: Params, xp: ExportParams, topology: str) -> tuple[Path, Path | None]:
    exe = tools.find("mitom")
    if exe is None:
        raise tools.ToolError("mitom not found")
    mo = outdir / "mitom"
    if mo.exists():
        shutil.rmtree(mo)
    # numpy / sklearn imports inside mitom spin ~50 BLAS threads (measured +22 CPU s per call, same wall): pin them to 1
    tools.run(["env", "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1", exe, "run", "-i", fasta, "-o", mo, "--clade", clade_for(p.taxon, xp), "--genetic_code", p.gencode,
               "--threads", max(1, p.threads), "--plot", "no", "--topology", topology],
              log=outdir / "mitom.log", timeout=xp.mitom_timeout)
    gbs = sorted((mo / "final_annotation").glob("*.gb"))
    if len(gbs) != 1:
        raise tools.ToolError(f"mitom produced {len(gbs)} GenBank files")
    gb = outdir / gbs[0].name
    shutil.copyfile(gbs[0], gb)
    tbls = sorted((mo / "ncbi_submission").glob("*.tbl"))
    tbl = None
    if tbls:
        tbl = outdir / tbls[0].name
        shutil.copyfile(tbls[0], tbl)
    return gb, tbl


def annotate(fasta, mode: str = "mitom", *, outdir=None, p: Params | None = None, xp: ExportParams | None = None,
             topology: str = "circular") -> AnnotResult:
    """Annotate the single record of fasta. Returns (gb, gff, genes) with .mode / .note (see module doc)."""
    p, xp = p or Params(), xp or ExportParams()
    fasta = Path(fasta)
    outdir = Path(outdir) if outdir else fasta.parent
    outdir.mkdir(parents=True, exist_ok=True)
    rec = next(iter(read_fastx(str(fasta))))
    note, used, tbl, qcov = "", mode, None, {}
    gb = None
    if mode == "mitom":
        try:
            gb, tbl = _mitom(fasta, outdir, p, xp, topology)
            if not genes_from_gb(gb):
                raise ValueError("mitom annotation holds no CDS / rRNA")
        except Exception as e:                       # tool missing / failed / empty: fast fallback, said in the result
            note = f"mitom failed ({type(e).__name__}: {str(e)[:200]}); fell back to fast"
            used, gb, tbl = "fast", None, None
    elif mode != "fast":
        raise ValueError(f"unknown annotate mode {mode}")
    if gb is None:
        gb, qcov = _fast(fasta, outdir, p, xp, topology)
    out_rec = next(SeqIO.parse(str(gb), "genbank"))
    changed = str(out_rec.seq).upper() != rec.seq.upper()
    if changed:
        note = (note + "; " if note else "") + "annotation sequence differs from the input (reoriented / edited by the annotator)"
    gff = write_gff(gb, gb.with_suffix(".gff"))
    if tbl is None:
        tbl = write_tbl(gb, gb.with_suffix(".tbl"))
    return AnnotResult(gb, gff, genes_from_gb(gb, qcov), used, mode, note, tbl, changed)
