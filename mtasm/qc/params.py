"""QcParams: every threshold of mtasm qc (DESIGN_asmqc 8). Separate from config.Params on purpose (adding fields there would change
the stage hash groups and invalidate resume keys). qc sub-stage resume keys use QC_STAGE_FIELDS (run.py)."""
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
    # R: reads (DESIGN_asmqc 3, 8). Sampling: fixed-seed hash sample of at most qc_max_bases, split into nested levels
    # qc_start_bases * qc_escalate^k; mapping stops at the first level where every run's mt_main reaches qc_target_depth.
    qc_start_bases: float = 250e6
    qc_max_bases: float = 2e9
    qc_escalate: float = 4.0
    qc_target_depth: float = 20.0
    qc_min_depth: float = 5.0           # median depth below this = unchecked_low_depth (no R check on that sequence)
    min_aln_len: int = 1000             # read alignments shorter than this are ignored
    min_read_id: float = 0.90           # alignments below this identity are counted as divergent reads only
    zero_gap_min: int = 50              # zero-coverage run (bp) = zero_cov_gap ...
    zero_gap_med: float = 10.0          # ... only when the median depth is at least this
    zero_gap_low_min: int = 200         # 5x <= median &lt; zero_gap_med: a zero-coverage run &gt;= this = gap_unchecked_depth (unverified)
    low_cov_frac: float = 0.2           # low_cov_region: depth < frac x median over >= low_cov_len bp (warning)
    low_cov_len: int = 500
    high_cov_frac: float = 3.0          # high_cov_region: depth > frac x median over >= high_cov_len bp (warning)
    high_cov_len: int = 1000
    divergence_warn: float = 0.02       # median read divergence above this = high_read_divergence (warning)
    junction_med: float = 10.0          # circular_unsupported / uncrossed_join only when the median depth is at least this; below it
                                        # (median >= qc_min_depth) they become circular_unchecked_depth / join_unchecked_depth (unverified)
    indel_min: int = 20                 # cs indels >= this (bp) are clustered
    indel_merge: int = 10               # cluster: positions within +-this ...
    indel_len_tol: float = 0.1          # ... and lengths within +-this fraction
    indel_support: int = 3              # support >= max(indel_support, indel_frac x cover) with cover >= indel_cover
    indel_frac: float = 0.5
    indel_cover: int = 6
    repeat_ref_frac: float = 0.2        # tandem indel with >= max(indel_support, this x cover) reference-allele reads = repeat_length_variable
    tandem_contain: float = 0.5         # k-mer containment of the indel sequence in its flanks for "tandem"
    bp_support: int = 3                 # breakpoint: non-terminal clips >= bp_clip, support >= max(bp_support, bp_frac x cover)
    bp_frac: float = 0.3
    bp_clip: int = 300
    bp_merge: int = 20
    low_band_frac: float = 0.6          # 5-20x: indel / breakpoint support fraction becomes this
    edit_density: float = 1.0           # consensus edit events per kb above this = consensus_errors (warning)
    cross_flank: int = 100              # uncrossed_join: no read covers pos +- this (depth > 0 there; misassembly at median >= junction_med)
    frame_group: int = 30               # indel events in one PCG within this (bp) of each other are one frame edit, flagged when net delta % 3 != 0
    linear_overhang: int = 100          # read running this far past a linear end = overhang read
    linear_cross: int = 3               # linear_broken: overhang reads >= max(linear_cross, linear_cross_frac x reads at that end)
    linear_cross_frac: float = 0.3
    linear_pile_win: int = 50           # read ends within +-this of the sequence end form the end pile-up
    linear_pile_min: int = 3            # pile-up >= max(linear_pile_min, end_pileup_frac x median depth) at both ends = linear_molecule


# fields per qc sub-stage (resume keys, DESIGN_asmqc 6.3); fields not listed only affect readqc.analyze / the verdict (always rerun)
QC_STAGE_FIELDS = {
    "genes": ("vote_min_genes", "contaminant_pident", "foreign_in_frac", "mixed_in_frac", "gencode_ambiguous", "numt_min_pcg", "rescue_masked",
              "fused_len_factor", "fused_min_ov", "fused_k", "taxon_min_acc"),
    "struct": ("overlap_min", "overlap_id", "overlap_recheck", "overlap_recheck_pad"),
    "sample": ("qc_start_bases", "qc_max_bases", "qc_escalate"),
    "map": ("qc_start_bases", "qc_max_bases", "qc_escalate"),
}


def qc_stage_params(qp: "QcParams", stage: str) -> dict:
    return {k: getattr(qp, k) for k in QC_STAGE_FIELDS[stage]}
