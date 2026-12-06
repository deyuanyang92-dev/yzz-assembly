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

    # --- sampling / recruit (5.2) ---
    max_input_bases: int = 1_000_000_000
    max_depth: float = 50.0
    target_depth: float = 30.0
    min_depth: float = 5.0
    recruit_rounds: int = 3
    recruit_min_block: int = 1000
    recruit_min_identity: float = 0.9
    recruit_cover_frac: float = 0.8
    recruit_end_slack: int = 200
    recruit_w: int = 50                     # minimap2 -w for the recruit pass (DESIGN 5.2)
    recruit_short_frac: float = 0.8         # short-seed rule: aligned block >= min(recruit_min_block, frac * seed length)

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
    sample_workers: int = -1                # S10: parallel fixed-seed sampler (pigz -dc + worker pool, output identical to serial); -1 auto (min(threads,24)), 0 = old serial python path
    seed_min_len: int = 1000                # strong seed unitig: length >= this and KC/l >= seed_min_kc_per_bp
    seed_min_kc_per_bp: float = 3.0
    weak_min_len: int = 500                 # weak seed (only when no strong bait at all): length / KC/l / any in-taxon hit
    weak_min_kc_per_bp: float = 1.0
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

    # --- mt identification (5.4, 6.2) ---
    gene_min_node_len: int = 300
    diamond_evalue: float = 1e-10
    diamond_F: int = 15
    diamond_threads: int = 0                # S10: 0 = auto (1 thread for queries < diamond_auto_bytes, p.threads above); 1 = old behaviour
    diamond_auto_bytes: int = 5_000_000
    diamond_extra: tuple = ()               # e.g. ("--sensitive",): finds short PCGs (ND4L) in whole molecules; slower
    taxon_in_frac: float = 0.5      # majority vote
    max_mt_len: int = 60_000
    min_mt_len: int = 5_000
    numt_gene_frac: float = 0.3
    numt_flank: int = 10_000
    numt_rule: str = "strict"           # R7 H2: strict = NUMT exclusion needs known depth (both > 0, < 0.5 x circle), a gene-free
                                        # flank >= numt_flank AND gene fraction < numt_gene_frac, never over linear_molecule;
                                        # "r6" = R6 rule (sparse genes OR long flank, unknown depth allowed)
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
    self_repeat_len: int = 1000
    self_repeat_identity: float = 0.98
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
    polish_hp_min_run: int = 3              # S7: an indel inside a run of >= this many identical bases is homopolymer-type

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
        s = json.dumps(self.as_dict(), sort_keys=True, default=str)
        return hashlib.sha1(s.encode()).hexdigest()[:12]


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
        return Params(platform="ONT", sync_k=21, polish_rounds=4,
                      recruit_min_identity=0.8, rel_min=0.2, map_preset="map-ont",
                      overlap_identity=0.95, tandem_identity=0.95)   # R6: ONT end overlaps / tandem copies are ~95 %, not 99 %
    raise ValueError(f"unknown platform {platform}")
