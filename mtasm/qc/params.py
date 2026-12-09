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
    # sequence classes
    redundant_min_aln: int = 1000       # DESIGN_mtasm_v1 5.5: >= 1 kb at >= 95 % identity to mt_main
    redundant_id: float = 0.95
    extra_dominant: float = 2.0         # extra sequences longer in total than this x mt_main
    extra_depth_lo: float = 0.1         # mt_extra depth_ratio window (only when depth is known)
    extra_depth_hi: float = 10.0
