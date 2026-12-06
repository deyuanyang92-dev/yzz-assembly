"""Annotation of one sequence for export (DESIGN 8): annotate(fasta, mode) -> (gb, gff, genes).

mode "auto" (default): "mitom" when the tool is found, else "fast" (recorded in .note).
mode "mitom": the user's Mitom tool (`mitom run`, conda env mitotools / PATH). A failing unit falls back to "fast" and the
fallback is recorded in the result (.mode = mode actually used, .note = why); a missing tool is a CLI / preflight error.
mode "fast":  core/genes.py (diamond blastx on ann.dmnd + nhmmer rRNA HMMs); no tRNAs. Gene boundaries are the
alignment extents (not start/stop curated), see docs/IMPL_mtasm.md S9.
genes: list of dicts {gene, type, contig, start (1-based), end, strand (+/-), parts, flags, partial (no|5prime|3prime|both), nt, aa, qcov}
extracted from the shipped .gb with MitoFinder's rule (CDS / rRNA, name = /gene else /product, split at "_").

Coordinates: start / end are forward-strand, 1-based. A feature that crosses the origin of a circular record has start > end
(COX1 join(901..1000,1..200) on L=1000 -> start=901 end=200); `parts` is the GenBank location string (join(901..1000,1..200),
complement(...)). flags: tokens from "mtasm-flag:<x>" /note qualifiers (internal_stop, frame_conflict_at_origin).
"""
from __future__ import annotations
import functools
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, BeforePosition, AfterPosition
from Bio.SeqRecord import SeqRecord

from .. import tools
from ..config import Params, ExportParams
from .. import genes as cg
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


def clade_for(taxon: str | None, xp: ExportParams) -> str | None:
    """Mitom --clade for a user-given taxon; None (= let mitom decide, --clade auto) when no taxon or no map hit."""
    if taxon:
        for tok in re.split(r"[;,\s]+", taxon.lower()):
            if tok in xp.mitom_clade_map:
                return xp.mitom_clade_map[tok]
    return None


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


def _fwd_parts(f: SeqFeature) -> list:
    """Parts in forward-strand order of the transcript's coordinates (+: transcription order; -: reversed)."""
    ps = list(f.location.parts)
    return ps[::-1] if f.location.strand == -1 else ps


def _wraps(f: SeqFeature) -> bool:
    """True when the feature crosses the origin: its forward-ordered parts are not monotonic in coordinates."""
    fp = _fwd_parts(f)
    return any(int(fp[i].start) < int(fp[i - 1].start) for i in range(1, len(fp)))


def feature_span(f: SeqFeature) -> tuple[int, int]:
    """(start, end) 1-based forward. Crossing the origin: start > end (start of the first forward part, end of the last)."""
    fp = _fwd_parts(f)
    if _wraps(f):
        return int(fp[0].start) + 1, int(fp[-1].end)
    return min(int(p.start) for p in fp) + 1, max(int(p.end) for p in fp)


def loc_string(f: SeqFeature) -> str:
    """GenBank location string, forward parts, e.g. join(901..1000,1..200) / complement(join(..))."""
    segs = [f"{int(p.start) + 1}..{int(p.end)}" for p in _fwd_parts(f)]
    s = segs[0] if len(segs) == 1 else "join(" + ",".join(segs) + ")"
    return f"complement({s})" if f.location.strand == -1 else s


_FLAG = re.compile(r"mtasm-flag:(\w+)")


def _flags(f: SeqFeature) -> list[str]:
    out = []
    for n in f.qualifiers.get("note", []):
        out += _FLAG.findall(n)
    return out


def genes_from_gb(gb, meta: list | None = None) -> list[dict]:
    """CDS and rRNA features of every record in gb, as MitoFinder's extract rule would write them.
    meta: optional per-feature extras (list of dicts, e.g. {"qcov": ..}) in the order of the CDS / rRNA features of the file
    (not keyed by gene name: two copies of one gene keep their own values)."""
    out = []
    k = -1
    for rec in SeqIO.parse(str(gb), "genbank"):
        for f in rec.features:
            if not (f.type.lower() == "cds" or f.type == "rRNA"):
                continue
            k += 1
            name = feature_name(f)
            if name is None:
                continue
            p5, p3 = _partial_flags(f)
            part = "both" if p5 and p3 else "5prime" if p5 else "3prime" if p3 else "no"
            st, en = feature_span(f)
            m = meta[k] if meta and k < len(meta) else {}
            out.append({"gene": name, "type": "CDS" if f.type.lower() == "cds" else "rRNA", "contig": rec.id,
                        "start": st, "end": en, "parts": loc_string(f),
                        "strand": "-" if f.location.strand == -1 else "+", "partial": part, "flags": _flags(f),
                        "nt": str(f.extract(rec.seq)), "aa": (f.qualifiers.get("translation") or [""])[0],
                        "qcov": m.get("qcov")})
    return out


def _gff_attr(d: dict) -> str:
    return ";".join(f"{k}={str(v).replace(';', ',').replace('=', ':')}" for k, v in d.items() if v not in (None, ""))


def write_gff(gb, gff) -> Path:
    """GFF3: one gene row per feature (end > L when it crosses the origin), CDS / rRNA / tRNA... rows as its children
    (several parts share one ID, phase accumulated along the transcript), Is_circular region row for circular records."""
    lines = ["##gff-version 3"]
    for rec in SeqIO.parse(str(gb), "genbank"):
        L = len(rec.seq)
        lines.append(f"##sequence-region {rec.id} 1 {L}")
        if str(rec.annotations.get("topology", "")).lower() == "circular":
            lines.append("\t".join((rec.id, "mtasm", "region", "1", str(L), ".", "+", ".", f"ID=region_{rec.id};Is_circular=true")))
        n = 0
        for f in rec.features:
            if f.type in ("source", "gene"):
                continue
            n += 1
            st = "-" if f.location.strand == -1 else "+"
            nm = (f.qualifiers.get("gene") or f.qualifiers.get("product") or [f.type])[0]
            gid = f"gene_{n}"
            a, b = feature_span(f)
            if a > b:
                b += L
            lines.append("\t".join((rec.id, "mtasm", "gene", str(a), str(b), ".", st, ".", _gff_attr({"ID": gid, "Name": nm}))))
            cid = f"{f.type}_{n}"
            is_cds = f.type.lower() == "cds"
            cs = int((f.qualifiers.get("codon_start") or ["1"])[0]) - 1
            cum = 0
            for pt in f.location.parts:                                    # transcription order
                ph = str((3 - ((cum - cs) % 3)) % 3) if is_cds else "."
                cum += int(pt.end) - int(pt.start)
                at = {"ID": cid, "Parent": gid, "Name": nm, "product": (f.qualifiers.get("product") or [""])[0]}
                s0, e0 = int(pt.start) + 1, int(pt.end)
                if feature_span(f)[0] > feature_span(f)[1] and s0 < a:     # piece after the origin: canonical end > L, inside its parent
                    s0, e0 = s0 + L, e0 + L
                lines.append("\t".join((rec.id, "mtasm", f.type, str(s0), str(e0), ".", st, ph, _gff_attr(at))))
    Path(gff).write_text("\n".join(lines) + "\n")
    return Path(gff)


FAST_TBL_NOTE = "[mtasm fast annotation: not curated, not for NCBI submission]"


def write_tbl(gb, tbl, fast: bool = False) -> Path:
    """NCBI feature table of the gb (only used when Mitom did not supply its own). Parts of a join: one row each in transcription
    order (minus strand: high -> low); every qualifier value on its own line except /translation; partial: '<' on the first
    coordinate = 5' end incomplete, '>' on the last = 3' end incomplete, whatever the strand."""
    out = [f"# {FAST_TBL_NOTE}"] if fast else []
    for rec in SeqIO.parse(str(gb), "genbank"):
        out.append(f">Feature {rec.id}")
        for f in rec.features:
            if f.type == "source":
                continue
            minus = f.location.strand == -1
            p5, p3 = _partial_flags(f)
            ps = list(f.location.parts)
            for i, pt in enumerate(ps):
                a, b = int(pt.start) + 1, int(pt.end)
                x, y = (b, a) if minus else (a, b)
                xs = ("<" if p5 and i == 0 else "") + str(x)
                ys = (">" if p3 and i == len(ps) - 1 else "") + str(y)
                out.append(f"{xs}\t{ys}" + (f"\t{f.type}" if i == 0 else ""))
            for k, vals in f.qualifiers.items():
                if k == "translation":
                    continue
                for v in vals:
                    out.append(f"\t\t\t{k}\t{v}")
    Path(tbl).write_text("\n".join(out) + "\n")
    return Path(tbl)


# ------------------------------------------------------------------------------------------------ fast mode
def _origin_items(hits, L: int, p: Params, join: bool = True) -> list[dict]:
    """Hits -> items {gene, strand, segs [(s, e)] forward, qcov, merged}. Circular records: a hit touching the end of the sequence and a
    same-gene same-strand hit touching its start are one gene crossing the origin (joined; no refinement: that is Mitom's job)."""
    items = [{"gene": h.gene, "strand": 1 if h.strand >= 0 else -1, "segs": [(h.start, h.end)], "qcov": h.qcov, "merged": False}
             for h in sorted(hits, key=lambda h: h.start)]
    used: set = set()
    for i, a in enumerate(items if join else []):
        if i in used or a["merged"]:
            continue
        gap = p.pcg_join_gap if a["gene"] in p.pcg_names else p.rrna_join_gap
        if a["segs"][0][1] < L - gap:                        # a must be the hit that reaches the end of the record
            continue
        for j, b in enumerate(items):
            if j == i or j in used or b["gene"] != a["gene"] or b["strand"] != a["strand"] or b["segs"][0][0] > gap:
                continue
            if b["segs"][0][0] >= a["segs"][0][0]:
                continue
            # bridge the origin: stretch both pieces to the record ends so no bases (and no frame shift) are lost
            a["segs"], a["qcov"], a["merged"] = [(a["segs"][0][0], L), (0, b["segs"][0][1])], max(a["qcov"], b["qcov"]), True
            used.add(j)
            break
    return [it for k, it in enumerate(items) if k not in used]


def _build_gb(rec_id: str, seq: str, hits, topology: str, p: Params, xp: ExportParams, gb: Path) -> list[dict]:
    """GenBank from GeneHit list (0-based half-open on seq). Returns one {"qcov": x} per CDS / rRNA feature, in file order."""
    L = len(seq)
    sr = SeqRecord(Seq(seq), id=rec_id, name=rec_id[:16], description="mtasm fast annotation",
                   annotations={"molecule_type": "DNA", "topology": topology, "organelle": "mitochondrion"})
    sr.features.append(SeqFeature(FeatureLocation(0, L, strand=1), type="source",
                                  qualifiers={"organelle": ["mitochondrion"], "mol_type": ["genomic DNA"]}))
    meta = []
    circ = topology == "circular"
    edge = 0 if circ else xp.partial_edge
    for it in _origin_items(hits, L, p, join=circ):
        st, segs, g = it["strand"], list(it["segs"]), it["gene"]
        is_cds = g in p.pcg_names
        if is_cds:
            t = sum(e - s for s, e in segs) % 3
            if st == 1:
                segs[-1] = (segs[-1][0], segs[-1][1] - t)
            else:
                segs[0] = (segs[0][0] + t, segs[0][1])
        if len(segs) == 1:
            s0, e0 = segs[0]
            lo = BeforePosition(s0) if (edge and s0 <= edge) else s0
            hi = AfterPosition(e0) if (edge and e0 >= L - edge) else e0
            loc = FeatureLocation(lo, hi, strand=st)
        else:
            ordered = segs if st == 1 else segs[::-1]                       # transcription order
            loc = CompoundLocation([FeatureLocation(s0, e0, strand=st) for s0, e0 in ordered])
        gf = SeqFeature(loc, type="gene", qualifiers={"gene": [g]})
        q = {"gene": [g]}
        if is_cds:
            nt = loc.extract(Seq(seq))
            prot = str(nt.translate(table=p.gencode))
            if prot.endswith("*"):
                prot = prot[:-1]
            stops = [i + 1 for i, c in enumerate(prot) if c == "*"]
            q.update(product=[_PRODUCT[g]], transl_table=[str(p.gencode)], codon_start=["1"])
            if stops:                                                     # never rewrite a stop as X: no /translation, flagged
                notes = [f"mtasm-flag:internal_stop internal stop codon(s) at aa {','.join(map(str, stops[:5]))}: not curated (fast mode)"]
                if it["merged"]:
                    notes.append("mtasm-flag:frame_conflict_at_origin frame across the origin join not consistent")
                q["note"] = notes
            else:
                q["translation"] = [prot]
            cf = SeqFeature(loc, type="CDS", qualifiers=q)
        else:
            q.update(product=[_PRODUCT.get(g, g)])
            cf = SeqFeature(loc, type="rRNA", qualifiers=q)
        sr.features += [gf, cf]
        meta.append({"qcov": round(it["qcov"], 3)})
    SeqIO.write(sr, str(gb), "genbank")
    return meta


def _fast(fasta: Path, outdir: Path, p: Params, xp: ExportParams, topology: str) -> tuple[Path, list[dict]]:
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
@functools.lru_cache(maxsize=None)
def _mitom_has_layout(exe: str) -> bool:
    """Whether `mitom run` knows --output_layout (newer Mitom: default grouped; older ones only write the classic layout)."""
    try:
        r = subprocess.run([exe, "run", "-h"], capture_output=True, text=True, timeout=180,
                           env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
        return "--output_layout" in (r.stdout + r.stderr)
    except Exception:
        return False


def _first(paths: list[Path]) -> Path | None:
    return sorted(paths)[0] if paths else None


def _mitom(fasta: Path, outdir: Path, p: Params, xp: ExportParams, topology: str) -> tuple[Path, Path | None, Path | None]:
    exe = tools.find("mitom")
    if exe is None:
        raise tools.ToolError("mitom not found")
    mo = outdir / "mitom"
    if mo.exists():
        shutil.rmtree(mo)
    # numpy / sklearn imports inside mitom spin ~50 BLAS threads (measured +22 CPU s per call, same wall): pin them to 1
    cmd = ["env", "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1", exe, "run", "-i", fasta, "-o", mo,
           "--threads", max(1, p.threads), "--plot", "no", "--topology", topology]
    if _mitom_has_layout(exe):
        cmd += ["--output_layout", "classic"]
    clade = clade_for(p.taxon, xp)                               # only what the user gave; otherwise mitom decides (auto)
    if clade:
        cmd += ["--clade", clade]
    if getattr(p, "gencode_user", None):
        cmd += ["--genetic_code", p.gencode_user]
    tools.run(cmd, log=outdir / "mitom.log", timeout=xp.mitom_timeout)
    gbs = list((mo / "final_annotation").glob("*.gb")) or [g for g in (mo / "annotation").glob("*.gb") if g.name != "all_records.gb"]
    if len(gbs) != 1:
        raise tools.ToolError(f"mitom produced {len(gbs)} GenBank files")
    gb = outdir / gbs[0].name
    shutil.copyfile(gbs[0], gb)
    tsrc = _first(list((mo / "ncbi_submission").glob("*.tbl")) + list((mo / "submission").glob("*/*.tbl")))
    tbl = None
    if tsrc:
        tbl = outdir / tsrc.name
        shutil.copyfile(tsrc, tbl)
    gsrc = _first(list(mo.glob("**/features/*.gff3")))
    gff = None
    if gsrc:
        gff = gb.with_suffix(".gff")
        shutil.copyfile(gsrc, gff)
    return gb, tbl, gff


def annotate(fasta, mode: str = "auto", *, outdir=None, p: Params | None = None, xp: ExportParams | None = None,
             topology: str = "circular") -> AnnotResult:
    """Annotate the single record of fasta. Returns (gb, gff, genes) with .mode / .note (see module doc)."""
    p, xp = p or Params(), xp or ExportParams()
    fasta = Path(fasta)
    outdir = Path(outdir) if outdir else fasta.parent
    outdir.mkdir(parents=True, exist_ok=True)
    rec = next(iter(read_fastx(str(fasta))))
    requested, note, used, tbl, gff, meta = mode, "", mode, None, None, None
    gb = None
    if mode == "auto":
        if tools.find("mitom"):
            used = "mitom"
        else:
            used, note = "fast", "auto: mitom not found, used fast (coordinates uncurated, no tRNA)"
            print(f"mtasm: INFO: {note}", file=sys.stderr, flush=True)
    elif mode not in ("mitom", "fast"):
        raise ValueError(f"unknown annotate mode {mode}")
    if used == "mitom":
        try:
            gb, tbl, gff = _mitom(fasta, outdir, p, xp, topology)
            if not genes_from_gb(gb):
                raise ValueError("mitom annotation holds no CDS / rRNA")
        except Exception as e:                       # tool failed / empty: fast fallback, said in the result and on stderr
            note = f"mitom failed ({type(e).__name__}: {str(e)[:200]}); fell back to fast"
            print(f"mtasm: WARNING: {rec.name}: {note}", file=sys.stderr, flush=True)
            used, gb, tbl, gff = "fast", None, None, None
    if gb is None:
        gb, meta = _fast(fasta, outdir, p, xp, topology)
    out_rec = next(SeqIO.parse(str(gb), "genbank"))
    changed = str(out_rec.seq).upper() != rec.seq.upper()
    if changed:
        note = (note + "; " if note else "") + "annotation sequence differs from the input (reoriented / edited by the annotator)"
    if gff is None:
        gff = write_gff(gb, gb.with_suffix(".gff"))
    if tbl is None:
        tbl = write_tbl(gb, gb.with_suffix(".tbl"), fast=(used == "fast"))
    return AnnotResult(gb, gff, genes_from_gb(gb, meta), used, requested, note, tbl, changed)
