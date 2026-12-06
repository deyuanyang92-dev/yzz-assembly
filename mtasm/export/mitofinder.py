"""mtgenes/ output in MitoFinder's layout (DESIGN 5 "mtgenes", 8).

  {prefix}_final_genes_NT.fasta / _AA.fasta   >{prefix}@COX1          (MitoFinder names, no extras in the header)
  genes/COX1.fasta ...                        >{prefix}@COX1 contig=.. start=.. end=.. strand=.. parts=.. partial=no|5prime|3prime|both flags=..
                                              (start > end: the gene crosses the origin of the circular record; parts = GenBank location)
  {prefix}_mtDNA_contig[_N].fasta/.gb/.gff    annotated partial contigs (_N only when more than one)
  linear/{prefix}_mt_linear[_N].*             complete linear molecules (reason=linear_molecule)
  {prefix}.infos                              per contig: Initial contig name / Length / GC / Circularization (+ reason)
  gene_sources.tsv                            every gene copy seen, which one was written and why (last columns: parts, flags)

Unit = dict(name, seq, annot (AnnotResult), depth, reason, circular, kind: circle|contig|linear, orig_id, gc_text).
"""
from __future__ import annotations
import shutil
from pathlib import Path

from ..config import Params, ExportParams
from ..io.fastx import write_fasta

ORDER = ("COX1", "COX2", "COX3", "ATP6", "ATP8", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", "rrnL", "rrnS")


def gc_percent(seq: str) -> float:
    s = seq.upper()
    return 100.0 * (s.count("G") + s.count("C")) / len(s) if s else 0.0


def select_genes(units: list[dict]) -> tuple[list[dict], list[dict]]:
    """Non-redundant gene set over the units' gene copies (DESIGN 5 mtgenes).

    One copy of a gene: written as @GENE. Several: a non-partial copy beats partial ones; then higher qcov (fast mode; in Mitom mode
    qcov is absent so longer nt); then deeper unit. If no copy is complete, every copy is kept as @GENE_part1.._partN (unit order),
    as MitoFinder without --merge would not join pieces from different contigs. Returns (written, all copies with the decision)."""
    by: dict = {}
    for u in units:
        for g in u["annot"][2]:
            c = dict(g, unit=u["name"], depth=u["depth"])
            by.setdefault(g["gene"], []).append(c)
    written, allc = [], []
    for name in sorted(by, key=lambda n: (ORDER.index(n) if n in ORDER else 99, n)):
        cs = by[name]
        if len(cs) == 1:
            cs[0]["decision"], cs[0]["label"] = "written", name
            written.append(cs[0])
        else:
            comp = [c for c in cs if c["partial"] == "no"]
            if comp:
                best = max(comp, key=lambda c: (c["qcov"] or 0, len(c["nt"]), c["depth"]))
                best["decision"], best["label"] = "written", name
                written.append(best)
                for c in cs:
                    if c is not best:
                        c["decision"] = "dropped_redundant"
            else:
                for i, c in enumerate(cs, 1):
                    c["decision"], c["label"] = "written_part", f"{name}_part{i}"
                    written.append(c)
        allc += cs
    return written, allc


def _wrap(s: str, w: int) -> str:
    return s if not w else "\n".join(s[i:i + w] for i in range(0, len(s), w))


def write_mtgenes(outdir, prefix: str, units: list[dict], p: Params, xp: ExportParams) -> dict:
    """Write everything under outdir/mtgenes. Returns {"files": [...], "genes": [labels], "n_units": n}."""
    mg = Path(outdir) / "mtgenes"
    if mg.exists():
        shutil.rmtree(mg)
    (mg / "genes").mkdir(parents=True)
    files: list[str] = []
    # ---- per-unit sequence / annotation files
    contigs = [u for u in units if u["kind"] != "linear" and u["kind"] != "circle"]
    linears = [u for u in units if u["kind"] == "linear"]
    for grp, stem, sub in ((contigs, f"{prefix}_mtDNA_contig", mg), (linears, f"{prefix}_mt_linear", mg / "linear")):
        for i, u in enumerate(grp, 1):
            suf = f"_{i}" if len(grp) > 1 else ""
            sub.mkdir(exist_ok=True)
            base = sub / f"{stem}{suf}"
            hdr = (f"{stem}{suf} reason={u['reason'] or '-'} length={len(u['seq'])} depth={u['depth']} "
                   f"gene_completeness={u['gc_text']} orig={u['orig_id']}")
            write_fasta(str(base) + ".fasta", [(hdr, u["seq"])], width=80)
            shutil.copyfile(u["annot"][0], str(base) + ".gb")
            shutil.copyfile(u["annot"][1], str(base) + ".gff")
            files += [str(base) + e for e in (".fasta", ".gb", ".gff")]
            u["mtgenes_stem"] = str(base)
    # ---- gene sets
    srcs = [u for u in units if u["kind"] != "circle"] or [u for u in units if u["kind"] == "circle"]
    written, allc = select_genes(srcs)
    nt, aa = [], []
    per_gene: dict = {}
    for c in written:
        nt.append((f"{prefix}@{c['label']}", c["nt"]))
        if c["aa"] and "internal_stop" not in c.get("flags", []):          # fast mode: genes with internal stops stay out of the AA file
            aa.append((f"{prefix}@{c['label']}", c["aa"]))
        h = (f"{prefix}@{c['label']} contig={c['contig']} start={c['start']} end={c['end']} strand={c['strand']} "
             f"parts={c.get('parts', '')} partial={c['partial']} flags={','.join(c.get('flags', [])) or '-'} source={c['unit']}")
        per_gene.setdefault(c["gene"], []).append((h, c["nt"]))
    write_fasta(mg / f"{prefix}_final_genes_NT.fasta", nt, width=0)
    write_fasta(mg / f"{prefix}_final_genes_AA.fasta", aa, width=0)
    files += [str(mg / f"{prefix}_final_genes_NT.fasta"), str(mg / f"{prefix}_final_genes_AA.fasta")]
    for g, recs in per_gene.items():
        write_fasta(mg / "genes" / f"{g}.fasta", recs, width=xp.gene_file_width)
        files.append(str(mg / "genes" / f"{g}.fasta"))
    with open(mg / "gene_sources.tsv", "w") as f:
        f.write("gene\tunit\tcontig\tstart\tend\tstrand\tpartial\tqcov\tdecision\tparts\tflags\n")
        for c in allc:
            f.write("\t".join(str(x) for x in (c["gene"], c["unit"], c["contig"], c["start"], c["end"], c["strand"],
                                              c["partial"], c["qcov"], c["decision"], c.get("parts", ""), ",".join(c.get("flags", [])) or "-")) + "\n")
    # ---- .infos (all exported units; MitoFinder fields, circularization carries the reason)
    with open(mg / f"{prefix}.infos", "w") as f:
        for k, u in enumerate(units, 1):
            f.write(f"Statistics for contig {k}:\n\n" if len(units) > 1 else "Statistics for final sequence:\n")
            f.write(f"Initial contig name: {u['orig_id']}\n")
            f.write(f"Length: {len(u['seq'])}\n")
            f.write(f"GC content: {gc_percent(u['seq']):.2f}%\n")
            f.write("Circularization: " + ("Yes" if u["circular"] else f"Not found ({u['reason'] or 'unknown'})") + "\n")
            f.write(f"Kind: {u['kind']}\nDepth: {u['depth']}\n\n")
    files.append(str(mg / f"{prefix}.infos"))
    return {"files": files, "genes": [c["label"] for c in written], "n_units": len(units)}
