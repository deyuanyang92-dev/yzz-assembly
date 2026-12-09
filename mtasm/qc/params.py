"""QcParams: every threshold of mtasm qc (DESIGN_asmqc 8). Separate from config.Params on purpose (adding fields there would change
the stage hash groups and invalidate resume keys); qc results are not yet resumable (verdict step is later)."""
from __future__ import annotations
from dataclasses import dataclass


@dataclass
class QcParams:
    min_total_bp: int = 1000            # total candidate length below this = no_output
    # S: structure
    overlap_min: int = 50               # qc_overlap_min (circ.terminal_overlap overlap_min)
    overlap_id: float = 0.98            # qc_overlap_id (circ.terminal_overlap overlap_identity; core default 0.99)
    overlap_recheck: bool = True        # HIGH-2: global (minimap2) recheck of self-overlap candidates the window identity rejects
    overlap_recheck_pad: int = 200      # bp added around the overlap / fused-hit region
    len_min: int = 5_000                # main mt outside [len_min, len_max] -> warning length_atypical
    len_max: int = 60_000
    # T: genes / taxon
    vote_min_genes: int = 3             # qc_vote_min_genes
    foreign_in_frac: float = 0.2        # qc_foreign_in_frac
    mixed_in_frac: float = 0.5          # qc_mixed_in_frac
    contaminant_pident: float = 99.0    # qc_contaminant_pident
    pcg_incomplete: float = 0.5         # qc_pcg_incomplete
    rescue_masked: bool = True          # masked second diamond round (short PCGs hidden by range-culling)
    pcg_warn: float = 0.85              # qc_pcg_warn
    numt_pident: float = 60.0           # qc_numt_pident (median over genes)
    numt_min_pcg: int = 3               # fewer distinct PCGs than this = "scattered" hits (numt_like when median pident is low)
    gencode_ambiguous: float = 0.7      # DESIGN 4.2 step 3
    fused_len_factor: float = 1.5       # PCG hit on a library record > this x the gene median length = suspect fused record (HIGH-1); 0 = off
    fused_min_ov: int = 150             # another PCG must overlap the suspect span by >= this (bp) in the -k fused_k re-search
    fused_k: int = 5
    taxon_min_acc: int = 5              # --taxon with fewer library accessions climbs to the first ancestor with >= this (MED-4); 1 = off
    pcg_missing_core: int = 3           # >= this many expected PCGs missing (ignoring pcg_missing_ignore) = pcg_missing (MED-5)
    pcg_missing_ignore: tuple = ("ATP8", "ND4L")
    hint_min_pident: float = 85.0       # taxon_mismatch_or_contamination hint: all candidates foreign, one group, median pident >= this
    # sequence classes
    redundant_min_aln: int = 1000       # DESIGN_mtasm_v1 5.5: >= 1 kb at >= 95 % identity to mt_main
    redundant_id: float = 0.95
    extra_dominant: float = 2.0         # extra sequences longer in total than this x mt_main
    extra_depth_lo: float = 0.1         # mt_extra depth_ratio window (only when depth is known)
    extra_depth_hi: float = 10.0
