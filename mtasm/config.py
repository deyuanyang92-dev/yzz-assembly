"""All thresholds live here (DESIGN_mtasm_v1_opus.md). Written into status.json."""
from __future__ import annotations
import dataclasses
import hashlib
import json
from dataclasses import dataclass, field


@dataclass
class Params:
    # --- platform ---
    platform: str = "HIFI"          # HIFI | ONT
    seed: int = 1                   # fixed random seed (sampling)
    threads: int = 4
    taxon: str | None = None        # optional (D4)
    gencode: int = 5                # invertebrate mt table used for diamond / translation
    gencode_user: int | None = None # export only: --gencode as the user gave it (None = not given: Mitom decides with its own auto)

    # --- sampling / recruit (5.2) ---
    max_input_bases: int = 1_000_000_000
    max_depth: float = 50.0
    target_depth: float = 30.0
    min_depth: float = 5.0
    norm_mode: str = "local"              # local = bait-window depth; global = legacy whole-bait fraction
    norm_end_keep: int = 2000              # local mode: preserve reads touching this much of a linear bait end
    norm_end_cap_mult: float = 2.0          # local mode: cap retained depth at each linear bait end
    norm_window: int = 100
    norm_end_depth_window: int = 500
    # P1 auto escalation (PLAN_beat_himt 8.2, R2): a sampled run (frac < 1) resamples the SAME fixed-seed hash sample at escalate_mult x the size
    # (superset of the previous sample) when (E1) the recruited mt depth is < escalate_pre_depth (0 = min_depth) before the core, (E2) the core result
    # is not clean_complete and has repeat_unspanned / repeat_masked_broken / low_depth or a main molecule below min_depth, or (E3) the seed is
    # foreign_only / not_found (resample, rerun the seed on the larger sample, recruit from scratch). New reads are recruited and merged, the core
    # is rerun. escalate_depth <= 0 = escalation off (--no-escalate); otherwise its value no longer matters (kept as the on/off switch).
    escalate_depth: float = 25.0
    escalate_pre_depth: float = 0.0         # E1: recruited depth below which the core is skipped and the sample is escalated at once; 0 = min_depth
    syncasm_escalate_max_bases: int = 4_000_000_000   # E3: cap of the bases syncasm sees on the escalated sample (memory); no subset fallback there
    escalate_mult: float = 4.0
    escalate_steps: int = 2
    max_input_bases_cap: int = 8_000_000_000
    recruit_rounds: int = 3
    recruit_min_block: int = 1000
    recruit_min_identity: float = 0.9
    recruit_cover_frac: float = 0.8
    recruit_end_slack: int = 200
    recruit_w: int = 50                     # minimap2 -w for the recruit pass (DESIGN 5.2)
    recruit_short_frac: float = 0.8         # short-seed rule: aligned block >= min(recruit_min_block, frac * seed length)
    # LC2 (t16d) read-walking: when the next sDBG bait does not grow (<= recruit_walk_ratio x the current bait) or the
    # recruit depth is < recruit_walk_depth, the next bait is the seed bait + the recruited reads; repeated until no new
    # read, at most recruit_walk_rounds rounds in total (0 = off, the legacy sDBG-only growth).
    recruit_walk_rounds: int = 6
    recruit_walk_ratio: float = 1.2
    recruit_walk_depth: float = 8.0
    # integ_r1: "short" (default) = walk when the sDBG gives no next bait AND depth < recruit_walk_depth, or when the next
    # bait does not grow AND the largest bait so far is < recruit_walk_short_bp (stuck on a fragment, spike/q22 3x);
    # "nobait" = the first clause only; "spec" = the original t16d OR rule (ran away from near-full 13 kb baits on
    # ERR13725951_4g / ERR14209174).  recruit_walk_max_bp: stop the walk and keep the previous round when the walk bait
    # estimate exceeds this (runaway into nuclear repeats; 0 = off).
    recruit_walk_trigger: str = "short"
    recruit_walk_short_bp: int = 8000
    recruit_walk_max_bp: int = 60_000

    # --- S8 front end: sample / seed ---
    size_probe_bytes: int = 64 * 1024 * 1024    # first N bytes (uncompressed) used to extrapolate the input size
    syncasm_k: int = 1001
    syncasm_c: int = 2
    syncasm_threads: int = 0                # S10: 0 = auto (1 thread for small inputs, p.threads once the reads file >= syncasm_auto_bytes); 1 = old behaviour (S9: 1 thread saves CPU on small data)
    syncasm_auto_bytes: int = 4_000_000_000
    annotate_partial: bool = False          # export: annotate partial / linear replicons even when the run has no circle (False = skip, saves ~80% CPU on failed samples)
    syncasm_max_bases: int = 1_000_000_000   # seed: syncasm sees a fixed-seed hash subset of at most this many bases (memory 6-8 GB -> ~2 GB); foreign_only / 0 seeds fall back to the full sample; 0 = off
    sample_backend: str = "c"               # S11: "c" = decompressor | mtasm_sample (C), output identical to "python"; "python" = S10 path (sample_workers); c falls back to python when no compiler / not plain FASTQ
    sample_decomp: str = "auto"             # S11 c backend: auto (rapidgzip if installed and threads>=4, else isal, pigz, gzip) | rapidgzip | isal | pigz | gzip
    sample_rgz_threads: int = 16            # S11: rapidgzip -P cap (-P 16 --chunk-size 1024: RSS <= 1.3 GB on the S11 files; see SAMPLER_opus.md)
    syncasm_fallback_gb: float = 1.5        # seed: foreign_only / not_found on the subset re-runs syncasm on a hash subset of at most this many Gb (superset of the first subset; caps peak RSS); 0 = no cap (full reads)
    sample_workers: int = -1                # S10: parallel fixed-seed sampler (pigz -dc + worker pool, output identical to serial); -1 auto (min(threads,24)), 0 = old serial python path
    seed_min_len: int = 1000                # strong seed unitig: length >= this and KC/l >= seed_min_kc_per_bp
    seed_min_kc_per_bp: float = 3.0
    weak_min_len: int = 500                 # weak seed (only when no strong bait at all): length / KC/l / any in-taxon hit
    weak_min_kc_per_bp: float = 1.0
    seed_foreign_retry: bool = False        # R1-A: strong seeds all foreign -> try weak seeds (minus foreign-like unitigs) on the final round before foreign_only. Default OFF (PLAN 10.2 a: 3x gain is a 2 kb partial only, CPU x27 when triggered, NUMT FP risk); opt in with --seed-foreign-retry
    seed_retry_min_kc_per_bp: float = 2.5   # R1-A retry band: unitig KC/l >= this (= syncasm_c + 0.5; 0 = every weak unitig, the first T13 behaviour)
    seed_foreign_cand_cov: float = 0.5      # R1-A: weak unitig dropped when >= this fraction of it aligns (asm20) to a foreign unitig
    protein_seed_bases: int = 200_000_000   # --seed protein: fixed-seed subsample diamond-searched directly
    protein_seed_max_reads: int = 500       # hit reads kept as bait in --seed protein

    # --- syncmer / sDBG (5.3) ---
    sync_k: int = 25
    sync_s: int = 11
    sync_delta: float = 0.10        # universe sparsification of closed syncmers: ~1 per 75 bp (Opus S4 review M1; 0.25/(24,48,96) = preset HIFI_SPARSE)
    sdbg_ell: tuple = (8, 16, 32)   # tuple spans ~0.6 / 1.2 / 2.4 kb at delta 0.10
    min_abs: int = 2
    rel_min: float = 0.05           # global count floor vs D: only guards systematic errors, must not delete low-copy rings (M3)
    tip_len_mult: int = 3
    tip_rel: float = 0.3
    bubble_rel: float = 0.2         # depth-ratio gate of the OLD bubble rule (only used when bubble_collapse_homologous=False)
    bubble_collapse_homologous: bool = True   # S9 review A: equal-length homologous / SNV-type arms collapse at any depth ratio (False = old ratio gate)
    bubble_len_tol_abs: int = 50    # bubble arms must differ by <= max(this bp, bubble_len_tol_rel * longer arm)
    bubble_len_tol_rel: float = 0.10
    bubble_arm_min_shared: float = 0.5  # R7 H1: graph bubble arms are alleles only if their 15-mer containment >= this (real
                                        # heteroplasmic arms: 0.97-0.99; unrelated chromosomes ~0) and no dropped arm carries a
                                        # gene the kept arm lacks; 0 = R6 behaviour (length + depth flow only)
    sdbg_depth_top_bp: int = 8000   # D = median count of the top-N nodes, N = round(this * syncmer density per bp), in tuple-count units
    sdbg_depth_top_min: int = 30    # lower bound of N
    bubble_min_shared: float = 0.3      # S4b F2: keep an equal-length bubble if the arms' interior syncmer Jaccard is below this (different molecules); 0 = off
    bubble_min_interior: int = 3        # F2: only judged when the strong arm has >= this many interior syncmers
    sdbg_harvest: bool = True           # S4b F1: harvest rings per scale (False = old all-or-nothing refine)
    sdbg_harvest_min_reads: int = 3     # F1: a harvested ring needs >= max(min_count, this) supporting reads
    sdbg_dup_jaccard: float = 0.8       # F1: two rings are duplicates if their syncmer Jaccard >= this and length differs <= sdbg_dup_len_tol
    sdbg_dup_len_tol: float = 0.02
    sdbg_harvest_cover: float = 0.95    # F1: leftover hub is dropped if >= this fraction of its syncmers lie in harvested rings
    sdbg_rounds: int = 5            # max tip/bubble clean-up rounds
    sdbg_scale_keep_frac: float = 0.9   # accept a larger ell only if >= this fraction of the parent's syncmers survive in the children (S4b F4)
    sdbg_inherit_min_count: bool = True # partial3 B: a graph rebuilt at a larger ell (refine / harvest / thread) keeps min_count >=
                                        # its parent's (D drops with ell; Echinopora: 4 -> 2 re-admitted error arms). False = old
    sdbg_ec: str = "hifiasm"            # hifiasm --write-ec before sDBG only; "off" is the byte-for-byte legacy path
    ec_min_reads: int = 3               # minimum corrected reads worth assembling
    ec_min_keep_frac: float = 0.9       # fall back to raw reads if EC drops too many records or bases

    # --- candidate arbitration (D-arb) ---
    arb_sources: str = "sdbg,seed,flye"
    arb_span_min: int = 2
    arb_consist_min: float = 0.90
    arb_span_cap: int = 5
    arb_max_tries: int = 3
    # LC3 (t16d): recruit depth < arb_meta_depth -> extra candidate source "flyem" (flye --meta --min-overlap 1000); 0 = off
    arb_meta_depth: float = 8.0
    # LC5 (t16d): an indel (<= arb_indel_max bp) where candidates differ, spanned by >= arb_indel_min_span reads of which
    # < arb_indel_support agree with the candidate, counts against it (rank after PCG / demote); arb_indel_min_span 0 = off
    arb_indel_max: int = 20
    arb_indel_min_span: int = 3
    arb_indel_support: float = 0.5
    # integ_r1: rank unsupported frame-breaking indels inside a PCG hit before the other unsupported indels (q22 10x: seed
    # ND5 +C vs flye TATAT in a non-coding STR, both indel_bad 1); False = t16d ranking
    arb_indel_cds_first: bool = True
    # L6 extra replicons: an extra non-vetoed sDBG candidate is dropped as a copy of the main (rotation / reverse
    # complement / EC-vs-raw near-identical version) when >= extra_dup_contain of its canonical k-mers (k = extra_dup_k,
    # min of forward / reverse complement) occur in main + already accepted extras.  k = 15 (not 31): a 1 % point-mutant
    # copy keeps 0.99**15 = 0.86 of its 15-mers but only 0.99**31 = 0.73 of its 31-mers; a 20 % divergent haplotype keeps
    # ~0.8**15 = 0.04, unrelated chromosomes ~0.  extra_dup_contain = 0 disables the dedup (round-2 L6 behaviour).
    extra_dup_k: int = 15
    extra_dup_contain: float = 0.8

    # --- mt identification (5.4, 6.2) ---
    gene_min_node_len: int = 300
    diamond_evalue: float = 1e-10
    diamond_F: int = 15
    diamond_threads: int = 0                # S10: 0 = auto (1 thread for queries < diamond_auto_bytes, p.threads above); 1 = old behaviour
    diamond_auto_bytes: int = 5_000_000
    diamond_extra: tuple = ()               # e.g. ("--sensitive",): finds short PCGs (ND4L) in whole molecules; slower
    taxon_in_frac: float = 0.5      # majority vote
    max_mt_len: int = 60_000
    numt_gene_frac: float = 0.3
    numt_flank: int = 10_000
    numt_rule: str = "strict"           # R7 H2: strict = NUMT exclusion needs known depth (both > 0, < 0.5 x circle), a gene-free
                                        # flank >= numt_flank AND gene fraction < numt_gene_frac, never over linear_molecule;
                                        # "r6" = R6 rule (sparse genes OR long flank, unknown depth allowed)
    # R1-B (PLAN_beat_himt 7.3, core/foreign.py): foreign-organism mt pieces next to a complete ring are excluded (reason foreign_mt)
    foreign_extra: bool = True          # False = pre-R1-B behaviour (no foreign_mt exclusion, no relaxed redundancy)
    foreign_f1_max: float = 0.05        # F1: fraction of X with nucleotide homology (asm20 + megablast pident >= foreign_f1_min_pid) to the main ring(s) must be below this
    foreign_min_pcg: int = 2            # F2: X has blastx sites for at least this many distinct main-ring PCG genes
    foreign_aa_max: float = 0.70        # F2: median aa identity of X's blastx sites to the main-ring proteins must be below this
    foreign_blastp_evalue: float = 1e-3 # F2: diamond blastx --frameshift 15 --ultra-sensitive of the full X vs the main-ring PCG proteins (e-value)
    foreign_gc_diff: float = 8.0        # F3a: |GC(X) - GC(main)| in percentage points
    foreign_depth_ratio: float = 0.5    # F3b: depth(X) / depth(main) below this (both known)
    foreign_in_frac: float = 0.2        # F3c: taxon vote in_frac of X below this (needs --taxon)
    foreign_blastn_evalue: float = 1e-5 # F1: default (mega)blastn e-value (NOT -task blastn; skipped with a note when blastn is not installed)
    foreign_f1_min_pid: float = 80.0    # F1: only blastn blocks with pident >= this (percent) count as nucleotide homology
    foreign_main_depth_frac: float = 0.5   # a circle at >= this x the deepest circle's depth is a main ring; shallower circles are tested as X
    redundant_ext_cov: float = 0.95     # R1-B c3 (R3 9.1): a partial covered at >= this by another sequence Z ...
    redundant_zero_identity: float = 0.85  # ... with reads, depth(Z) > 0 and depth(Y) == 0 (no read from Y) follows Z at identity >= this
    redundant_ext_identity: float = 0.98   # ... with depth(Y) > 0 (and <= depth(Z)), or without reads, needs identity >= this (P3 value)
    min_thread: int = 2
    conflict_frac: float = 0.3      # S5: a second partner with w >= this * best (and >= min_thread) makes the pairing ambiguous
    thread_min_rel_depth: float = 0.25   # S5: unitigs below this fraction of the base depth are ignored as leftovers (noise)
    thread_max_steps_mult: int = 4  # S5: closed-walk step cap = this * sum(copy) + 10
    gene_coord_tol: int = 30        # unit-test tolerance for gene coordinates (bp)
    subproc_version_timeout: int = 30   # s, tool --version probes

    # --- circularity (5.6) ---
    overlap_min: int = 50
    overlap_max: int = 999              # R6: only bounds the H4 inverted_terminal (ITR) scan; terminal_overlap has no upper bound
    overlap_identity: float = 0.99
    tandem_min_copies: float = 1.3
    tandem_identity: float = 0.99
    span_anchor: int = 500
    span_min_reads: int = 2
    clip_conflict_frac: float = 0.3
    rotate_pad: int = 5000
    end_pileup_min: int = 3
    end_pileup_frac: float = 0.2
    end_pileup_window: int = 50
    repcheck_flank: int = 500
    repcheck_abs: int = 50
    repcheck_rel: float = 0.02
    repcheck_min_reads: int = 2         # S6: reads spanning repeat + flanks needed to judge it
    # S6 candidate / mapping / evidence
    map_preset: str = "map-hifi"
    cand_min_len: int = 1000            # linear candidates shorter than this are ignored
    anchor_k: int = 21                  # self-overlap anchor k-mer
    anchor_step: int = 7                # prefix anchor spacing (bp)
    anchor_span: int = 1000             # anchors are taken from the first this-many bp
    anchor_min_votes: int = 3
    self_shift_merge: int = 8           # shifts within this many bp vote together
    ident_window: int = 100             # identity of an overlap: windows of this size, each may shift by +-ident_slack
    ident_slack: int = 3
    ident_indel_penalty: bool = True    # R7 H4: each bp of window shift counts as one edit (False = R6: shifts were free)
    graph_ring_trim: str = "loop_overlap"   # R7 H3: re-circularise a single-segment graph ring only when its self-loop has a
                                            # non-zero overlap (assembler claimed one) or there is no loop; "always" = R6
    lowc_min_distinct4: float = 0.4     # distinct 4-mers / min(256, n-3) below this = low complexity
    hint_min_overlap: int = 20          # weak self-overlap that still counts as a circularisation hint
    hint_min_identity: float = 0.90
    clip_min: int = 300                 # unaligned read tail that counts as clipped / overhanging
    clip_window: int = 50               # a clipped alignment end this close to the junction is a junction clip
    end_zone: int = 200                 # linear ends: reads whose alignment starts within this of the end are considered
    end_cross_frac: float = 0.1         # linear_molecule: reads running past an end (outside the pile-up) must be <= this * pile-up
    terminal_align_window: int = 1000   # linear dead-end extension: alignment must touch this terminal interval
    terminal_lowcx_run: int = 200       # stop after this many continuously low-complexity extension bases
    terminal_min_overhang: int = 20     # T16e S1: shortest registered read tail that votes in the terminal extension
    terminal_ext_rounds: int = 3        # T16e S3: extend -> re-map rounds for a linear dead end (until unchanged)

    # --- S9 linear joining (review E) ---
    join_min_len: int = 1000            # fragments shorter than this are not joined
    join_overlap_max: int = 2000        # dovetail searched in the last / first this-many bp
    join_k: int = 21
    join_min_votes: int = 3             # k-mer votes on the winning diagonal

    # --- heterogeneity (5.5) ---
    het_min: float = 0.05
    het_min_reads: int = 3
    sv_min_len: int = 50
    sv_isoform_freq: float = 0.20   # DESIGN value (S9 review S6-1: not tuned to a fixture; a 15% SV is a variant, not an isoform)
    het_window: int = 10            # S6: deletion breakpoints within this many bp (and het_sv_len_tol of the length) are one SV
    het_sv_len_tol: float = 0.1
    depth_min_mapq: int = 1         # S6: positions where most reads have mapq below this are shared between candidates and ignored for depth

    # --- polish (5.7) ---
    polish_rounds: int = 2
    polish_min_cov: int = 3
    polish_min_frac: float = 0.6
    polish_homopolymer_frac: float = 0.7
    polish_compete: bool = True             # A1 (T16a): polish each replicon with the reads assigned to it by competitive mapping to all replicons
    polish_outlier_floor: float = 0.01      # R1: assigned reads with divergence > median + max(this, polish_outlier_mad * MAD) are not used to polish
    polish_outlier_mad: float = 3.0
    polish_hp_min_run: int = 3              # S7: an indel inside a run of >= this many identical bases is homopolymer-type
    # polish_hp (2026-12-10, ERR14209174 C10 run next to the AT repeat): see core/polish.py module doc
    polish_outlier_metric: str = "de"       # outlier-filter divergence: "de" = gap-compressed (minimap2 de; one indel = one event), "nm" = NM / block (old)
    polish_hp_run_vote: bool = True         # homopolymer indels decided per run by the read-deduplicated run-length majority (False: old per-position 0.7 rule)
    polish_hp_run_frac: float = 0.5         # run vote: the top run length needs > this fraction of the reads spanning the run (and >= polish_min_cov reads)
    polish_min_kept_frac: float = 0.5       # polish_all: no edit where the outlier filter kept < this fraction of the assigned reads covering the site (0 = off)

    # --- canon (5.8) / decide (5.9), S7 ---
    canon_skip_clean: bool = True           # S9 CPU: skip pass 2 when pass 1 saw one clean COX1 hit (no frameshift split)
    canon_passes: int = 2                   # canon is run this many times (2nd pass on the rotated sequence)
    canon_stable_tol: int = 0               # start shift (bp) tolerated in the verification search after pass 2; above -> canon=unstable
    dimer_min_period: int = 1000            # tandem self-repeat of >= this period at tandem_identity-ish is a dimer suspect
    dimer_identity: float = 0.98

    # --- contigs (6) ---
    screen_min: int = 5_000
    screen_max: int = 60_000
    redundant_identity: float = 0.99
    redundant_cov: float = 0.95
    redundant_linear: bool = True       # partial3 A: a linear mt candidate contained (redundant_cov / redundant_identity) in a longer,
                                        # deeper linear candidate that is kept is redundant too (S9 F only checked rings). False = old
    redundant_end_slack: int = 50       # REVIEW_partial3_impl MED-2: an alignment ending <= this many bp from a linear host end lets
                                        # a query flank <= overlap_max run off that end; also the gap allowed at a +/- fold-back junction
    unres_reason_passthrough: bool = True   # partial3 A: unresolved_part candidates carry the thread failure reason (no_unique_start,
                                            # multi_cycle, ...; repeat_conflict when repeats failed to pair). False = always repeat_conflict
    # repeat span (DESIGN_repeat_span_opus.md, sdbg/bridge.py). repeat_mask="off" = old behaviour (also skips the ITR span count, core/paths.itr_check_on)
    repeat_mask: str = "auto"               # off | auto (masked rerun only when a component >= cand_min_len did not ring) | always
    lowcx_max_3mers: int = 7                # a syncmer k-mer with <= this many distinct 3-mers is low complexity (masked)
    repeat_tandem: bool = False             # second tier: also mask in-read tandem hashes (3.3; off by default)
    repeat_tandem_unit_max: int = 200       # ... repeated at gaps <= this (bp)
    repeat_tandem_min_copies: int = 3       # ... >= this many times in one read
    repeat_tandem_min_reads: int = 2        # ... in >= this many reads
    repfill: bool = True                    # fill the repeat of a masked-sketch ring with the median spanning read (3.4)
    repfill_min_len: int = 100              # desert (run of lowcx syncmers) minimum extent (bp)
    repfill_flank: int = 400                # unique 25-mer anchors within this many bp on each side of a desert
    repeat_het_min_bp: int = 50             # repeat_len_heterogeneous: max - min spanning length > max(this,
    repeat_het_frac: float = 0.1            #   this * median)
    linear_solver: bool = True              # P2: open-path solver for linear mt with an ITR (sdbg/linear.py); False = old behaviour (unresolved)
    itr_max: int = 3000                     # P2: overlap_max of the ITR test in the linear branch only (bp)
    itr_span_check: bool = True             # H4 linear replicons with an ITR: count reads anchored inside running to each end (diagnosis only)
    minicircle_shared_len: int = 1000
    minicircle_shared_identity: float = 0.95
    minicircle_depth_range: tuple = (0.1, 10.0)

    # --- databases / models (S3) ---
    db_dir: str = "db"   # ann.dmnd, metasm.dmnd; env MTASM_DB overrides
    rrna_hmm_dir: str = "models/rrna_hmm"                      # <Phylum>.rrnL.hmm / rrnS.hmm; env MTASM_RRNA_HMM
    rrna_default_phylum: str = "Annelida"   # used when --taxon is not a phylum in the library
    rrna_evalue: float = 1e-5
    rrna_min_cover: float = 0.4             # fraction of HMM columns (Mitom MIN_COVER)
    rrna_order_tol: int = 10                # bp-columns of HMM-order slack when chaining rRNA fragments
    rrna_join_gap: int = 300                # bp between hit fragments of one rRNA gene
    pcg_join_gap: int = 300                 # bp between diamond fragments of one PCG (frameshift / intron)
    pcg_min_qcov: float = 0.2               # drop hits covering < this fraction of the reference protein
    pcg_rescue_masked: bool = True          # 2nd diamond round on a node with PCGs masked (N) to recover genes hidden by range-culling
    taxon_depth_index: int = 4              # lineage token (0-based, i.e. the 5th token; NOT a fixed rank) reported as best_taxon, report only

    # --- gene sets ---
    n_pcg: int = 13
    n_rrna: int = 2
    pcg_names: tuple = ("ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1",
                        "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6")
    rrna_names: tuple = ("rrnL", "rrnS")

    # --- resources ---
    max_cpu_sec: float | None = None
    tool_timeout: int = 3600

    def as_dict(self) -> dict:
        return dataclasses.asdict(self)

    def hash(self) -> str:
        """Hash of every field: the run-level status.json 'param_hash' (unchanged meaning)."""
        s = json.dumps(self.as_dict(), sort_keys=True, default=str)
        return hashlib.sha1(s.encode()).hexdigest()[:12]

    def stage_hash(self, stage: str) -> str:
        """Step 6: hash of the fields that stage consumes (STAGE_FIELDS[stage]), so --resume reruns only the stages a changed
        parameter can affect. An unknown stage name falls back to the full hash (never under-hashes)."""
        names = STAGE_FIELDS.get(stage)
        if names is None:
            return self.hash()
        d = self.as_dict()
        s = json.dumps({"stage_hash_v": STAGE_HASH_VERSION, "stage": stage, **{k: d[k] for k in sorted(names)}},
                       sort_keys=True, default=str)
        return hashlib.sha1(s.encode()).hexdigest()[:12]

    def stage_hashes(self) -> dict:
        return {s: self.stage_hash(s) for s in STAGE_ORDER}


# ---------------------------------------------------------------------------------------------------------------------
# Step 6 (R7): per-stage parameter hashes. Each stage's .done holds the hash of the fields in STAGE_FIELDS[stage] only.
#
# Rule: a stage's set = the fields read by the code that stage runs (its OWN set) + the sets of every stage upstream of it
# (cumulative along sample -> seed -> recruit -> flye -> core). Upstream changes already reach a downstream stage through its
# input-file stats (Stage.done compares size + mtime), but the cumulative rule also covers the cases where that link is weak:
# core run after a terminal seed / recruit state has no input files, and a rewritten file of the same size within the same
# second has the same stat. Erring towards too many fields only costs a rerun; a missing field silently reuses a stale result.
# Which code each stage runs (pipeline.py):
#   sample  : reads/sample.py, reads/fastsample.py
#   seed    : reads/seed.py (syncasm / protein seed) -> core/genes.py (diamond, nhmmer), core/taxon.py
#   recruit : reads/recruit.py (minimap2 rounds) + the early-stop check (pipeline.run_reads.check): sdbg/graph.py, sdbg/thread.py,
#             copynum.py, core/paths.py (candidates_from_sdbg, annotate_cands) -> core/circ.py, core/repcheck.py, core/genes.py
#   flye    : asm/flye.py (only with --assembler flye)
#   core    : everything that builds result.json: sdbg, thread, paths, circ, repcheck, graphcand, contigs/*, decide, polish,
#             canon, pipeline._core / _core_graph (also the core stage of 'mtasm contigs', which has no upstream stage)
# Export (writer, annot, mitofinder, status) is not a cached stage: it is redone on every run / mtasm export.
# tests/mtasm/test_stage_hash.py scans mtasm/ (AST) and fails when a module reads a field that is not in the set of every
# stage that runs it, or when a Params field is in no set and not in NO_RESULT_FIELDS.
# ---------------------------------------------------------------------------------------------------------------------
STAGE_HASH_VERSION = 1
STAGE_ORDER = ("sample", "seed", "recruit", "flye", "core")

_GENE_FIELDS = frozenset({        # core/genes.py + core/taxon.py: used by seed, recruit (check) and core
    "db_dir", "diamond_F", "diamond_evalue", "diamond_extra", "diamond_threads", "diamond_auto_bytes", "gencode", "taxon",
    "n_pcg", "n_rrna", "pcg_names", "rrna_names", "pcg_join_gap", "pcg_min_qcov", "pcg_rescue_masked",
    "rrna_default_phylum", "rrna_evalue", "rrna_hmm_dir", "rrna_join_gap", "rrna_min_cover", "rrna_order_tol",
    "taxon_depth_index", "taxon_in_frac"})

STAGE_OWN_FIELDS: dict = {
    # fixed-seed sampler: target size, random seed, size probe. Backend / decompressor / workers write identical output
    # (test_s11_sampler, test_sample_salt) and are in NO_RESULT_FIELDS, so changing -t never resamples.
    "sample": frozenset({"max_input_bases", "seed", "size_probe_bytes"}),
    # threads / syncasm_threads / syncasm_auto_bytes / diamond_threads: syncasm's multi-thread output is not verified to be
    # identical to 1 thread, so the thread choice is hashed from seed on (conservative).
    "seed": frozenset({"syncasm_k", "syncasm_c", "syncasm_threads", "syncasm_auto_bytes", "syncasm_max_bases", "syncasm_fallback_gb", "threads",
                       "seed_min_len", "seed_min_kc_per_bp", "weak_min_len", "weak_min_kc_per_bp",
                       "seed_foreign_retry", "seed_foreign_cand_cov", "seed_retry_min_kc_per_bp", "protein_seed_bases", "protein_seed_max_reads"}) | _GENE_FIELDS,
    "recruit": frozenset({
        # reads/recruit.py
        "map_preset", "recruit_w", "recruit_rounds", "recruit_min_block", "recruit_min_identity", "recruit_cover_frac",
        "recruit_end_slack", "recruit_short_frac", "max_depth", "target_depth", "min_depth",
        "recruit_walk_rounds", "recruit_walk_ratio", "recruit_walk_depth", "recruit_walk_trigger", "recruit_walk_short_bp", "recruit_walk_max_bp",
        "norm_mode", "norm_end_keep", "norm_end_cap_mult", "norm_window", "norm_end_depth_window",
        # P1 escalation (pipeline.run_reads, reads/recruit.py recruit_more)
        "escalate_depth", "escalate_pre_depth", "escalate_mult", "escalate_steps", "max_input_bases_cap", "syncasm_escalate_max_bases",
        # early-stop check: a closed ring >= screen_min in the sDBG of the recruited reads; else next bait from candidates
        "screen_min",
        # sdbg/graph.py
        "sync_k", "sync_s", "sync_delta", "sdbg_ell", "min_abs", "rel_min", "tip_len_mult", "tip_rel", "bubble_rel",
        "bubble_collapse_homologous", "bubble_len_tol_abs", "bubble_len_tol_rel", "sdbg_depth_top_bp", "sdbg_depth_top_min",
        "bubble_min_shared", "bubble_min_interior", "sdbg_harvest", "sdbg_harvest_min_reads", "sdbg_dup_jaccard",
        "sdbg_dup_len_tol", "sdbg_harvest_cover", "sdbg_rounds", "sdbg_scale_keep_frac", "sdbg_inherit_min_count",
        # sdbg/thread.py, copynum.py
        "min_thread", "conflict_frac", "thread_min_rel_depth", "thread_max_steps_mult",
        # core/paths.py
        "gene_min_node_len", "cand_min_len", "depth_min_mapq", "het_min", "het_min_reads", "het_sv_len_tol", "het_window",
        "sv_isoform_freq", "sv_min_len", "join_k", "join_min_len", "join_min_votes", "join_overlap_max",
        "minicircle_depth_range", "minicircle_shared_identity", "minicircle_shared_len", "redundant_cov", "redundant_identity",
        "redundant_linear", "redundant_end_slack", "unres_reason_passthrough",
        # sdbg/bridge.py (repeat span) + the ITR span check in paths.replicons
        "repeat_mask", "lowcx_max_3mers", "repeat_tandem", "repeat_tandem_unit_max", "repeat_tandem_min_copies",
        "repeat_tandem_min_reads", "repfill", "repfill_min_len", "repfill_flank", "repeat_het_min_bp", "repeat_het_frac",
        "itr_span_check", "linear_solver", "itr_max",
        # core/circ.py (all of it: paths calls into circ)
        "overlap_min", "overlap_max", "overlap_identity", "tandem_min_copies", "tandem_identity", "span_anchor",
        "span_min_reads", "clip_conflict_frac", "rotate_pad", "end_pileup_min", "end_pileup_frac", "end_pileup_window",
        "anchor_k", "anchor_step", "anchor_span", "anchor_min_votes", "self_shift_merge", "ident_window", "ident_slack",
        "ident_indel_penalty", "lowc_min_distinct4", "hint_min_overlap", "hint_min_identity", "clip_min", "clip_window",
        "terminal_align_window", "terminal_lowcx_run", "terminal_min_overhang", "terminal_ext_rounds",
        "end_zone", "end_cross_frac",
        # core/repcheck.py
        "repcheck_flank", "repcheck_abs", "repcheck_rel", "repcheck_min_reads"}),
    # asm/flye.py: --pacbio-hifi / --nano-hq
    "flye": frozenset({"platform"}),
    "core": frozenset({
        # core/graphcand.py (graph path) + core/screen.py, contigs/load.py
        "bubble_arm_min_shared", "graph_ring_trim", "screen_max",
        # core/decide.py
        "max_mt_len", "numt_gene_frac", "numt_flank", "numt_rule", "dimer_min_period", "dimer_identity",
        # core/foreign.py (R1-B)
        "foreign_extra", "foreign_f1_max", "foreign_min_pcg", "foreign_aa_max", "foreign_blastp_evalue", "foreign_gc_diff",
        "foreign_depth_ratio", "foreign_in_frac", "foreign_blastn_evalue", "foreign_main_depth_frac", "redundant_ext_cov",
        "redundant_ext_identity", "redundant_zero_identity", "foreign_f1_min_pid",
        # core/polish.py
        "polish_rounds", "polish_min_cov", "polish_min_frac", "polish_homopolymer_frac", "polish_hp_min_run",
        "polish_compete", "polish_outlier_floor", "polish_outlier_mad", "polish_outlier_metric", "polish_hp_run_vote",
        "polish_hp_run_frac", "polish_min_kept_frac",
        # core/canon.py
        "canon_skip_clean", "canon_passes", "canon_stable_tol"}),
}

# D-err is run immediately before the core sDBG.  D-arb is wholly owned by
# core; listing the fields explicitly also keeps the AST stage-hash audit
# honest when new callers are added.
STAGE_OWN_FIELDS["core"] = STAGE_OWN_FIELDS["core"] | frozenset({
    "sdbg_ec", "ec_min_reads", "ec_min_keep_frac", "arb_sources", "arb_span_min",
    "arb_consist_min", "arb_span_cap", "arb_max_tries", "extra_dup_k", "extra_dup_contain",
    "arb_meta_depth", "arb_indel_max", "arb_indel_min_span", "arb_indel_support", "arb_indel_cds_first"})

# Fields in no stage hash, with the reason they cannot change a cached stage's result.
NO_RESULT_FIELDS: dict = {
    "sample_backend": "sampler implementation; output identical by design (test_s11_sampler)",
    "sample_decomp": "decompressor choice; same bytes",
    "sample_rgz_threads": "rapidgzip thread cap; same bytes",
    "sample_workers": "parallel sampler; output identical to serial (S10)",
    "tool_timeout": "a timeout fails the run (status=error), it never yields a different cached result",
    "subproc_version_timeout": "tool --version probes for status.json only",
    "max_cpu_sec": "budget; when exceeded the core hash gets the '|resource_limit' terminal suffix (pipeline.run_reads)",
    "annotate_partial": "export only; export is not cached and reruns every time",
    "gencode_user": "export only: passed to Mitom --genetic_code when the user gave --gencode (stage code reads Params.gencode)",
    "gene_coord_tol": "unit-test tolerance (tests/mtasm/test_genes_taxon.py); not read by mtasm",
}

# Fields a stage reads but that cannot change that stage's output (they are hashed from a later stage on).
STAGE_EXEMPT: dict = {
    "sample": {"threads": "only picks decompressor threads / sampler workers; output identical (S10, S11)"},
}


def _cumulative() -> dict:
    out, acc = {}, frozenset()
    for s in STAGE_ORDER:
        acc = acc | STAGE_OWN_FIELDS[s]
        out[s] = acc
    return out


STAGE_FIELDS: dict = _cumulative()


@dataclass
class ExportParams:
    """S9 export thresholds (kept apart from Params so the core stage hash does not change)."""
    partial_edge: int = 3                   # a gene within this many bp of a LINEAR record end is partial=5prime|3prime
    mitom_timeout: int = 1800               # s per Mitom call; on timeout / failure annotate() falls back to fast
    mitom_default_clade: str = "Animal"     # Mitom --clade when the taxon is not in mitom_clade_map
    mitom_clade_map: dict = field(default_factory=lambda: {
        "chordata": "Chordata", "arthropoda": "Arthropoda", "echinodermata": "Echinodermata",
        "annelida": "Annelida-segmented-worms", "bryozoa": "Bryozoa", "mollusca": "Mollusca", "nematoda": "Nematoda",
        "nemertea": "Nemertea-ribbon-worms", "porifera": "Porifera-sponges", "cnidaria": "Cnidaria",
        "platyhelminthes": "Platyhelminthes-flatworms", "chaetognatha": "Chaetognatha-arrow-worms"})
    gene_file_width: int = 80               # FASTA line width of mtgenes/genes/*.fasta (0 = one line)
    # status.json exit codes (DESIGN 7): every clean terminal state returns 0
    exit_codes: dict = field(default_factory=lambda: {
        "complete": 0, "complete_with_partial": 0, "partial": 0, "foreign_only": 0, "numt_only": 0,
        "not_found": 0, "resource_limit": 0, "error": 3})
    kind_of_status: dict = field(default_factory=lambda: {
        "complete": "circles", "complete_with_partial": "circles+genes", "partial": "genes", "foreign_only": "none",
        "numt_only": "none", "not_found": "none", "resource_limit": "none", "error": "none"})

    def as_dict(self) -> dict:
        return dataclasses.asdict(self)


def preset(platform: str = "HIFI") -> Params:
    """Platform presets (HIFI default; ONT: HPC-oriented k, more polish rounds)."""
    platform = platform.upper()
    if platform == "HIFI":
        return Params()
    if platform == "HIFI_SPARSE":      # the pre-review coarse sketch
        return Params(sync_delta=0.25, sdbg_ell=(24, 48, 96))
    if platform == "ONT":
        return Params(platform="ONT", sync_k=21, polish_rounds=4, polish_outlier_floor=0.05,   # ONT reads are ~90-95 % identical, edits are many
                      polish_outlier_metric="nm", polish_hp_run_vote=False,   # polish_hp: validated on HiFi only; ONT homopolymer calls are biased
                      recruit_min_identity=0.8, rel_min=0.2, map_preset="map-ont",
                      overlap_identity=0.95, tandem_identity=0.95)   # R6: ONT end overlaps / tandem copies are ~95 %, not 99 %
    raise ValueError(f"unknown platform {platform}")
