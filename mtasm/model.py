"""Data structures (DESIGN 5.1). All JSON-serialisable via dataclasses.asdict."""
from __future__ import annotations
from dataclasses import dataclass, field

# sdbg/bridge.py (DESIGN_repeat_span_opus.md 3.5): a low-complexity repeat (desert) the masked graph did not close.
# repeat_unspanned: < span_min_reads reads cross it; repeat_masked_broken: reads cross it but the masked graph lost the link.
BRIDGE_REASONS = ("repeat_unspanned", "repeat_masked_broken")


@dataclass
class GeneHit:
    gene: str
    node: str
    start: int
    end: int
    strand: int          # +1 / -1
    score: float
    qcov: float
    source: str          # diamond | nhmmer | mitom
    nfrag: int = 1       # diamond fragments merged into this hit (>1: frameshift / split gene)


@dataclass
class TaxonVote:
    verdict: str         # in | out | neutral
    n_in: float = 0.0    # votes (length-weighted) for the requested taxon
    n_out: float = 0.0
    n_total: float = 0.0
    best_taxon: str | None = None


@dataclass
class Node:
    id: str
    seq: str
    length: int
    depth: float = 1.0
    depth_src: str = "none"   # tag the depth came from (dp, rd, SC, KC, RC, none)
    circ_flag: bool = False
    genes: list = field(default_factory=list)
    taxon: TaxonVote | None = None
    role: str = "unknown"     # mt | nuc | foreign | numt | unknown
    copy: int = 0


@dataclass
class Edge:
    u: str
    us: int              # 1 = '+', 0 = '-'
    v: str
    vs: int
    overlap: int = 0


@dataclass
class AsmGraph:
    nodes: dict = field(default_factory=dict)
    edges: list = field(default_factory=list)
    source: str = "gfa"      # sdbg | gfa | fasta
    has_reads: bool = False
    paths: list = field(default_factory=list)   # GFA P lines [(name, [(seg, '+'|'-'), ...])] (io.gfa.parse_gfa); not circ_paths


@dataclass
class CircEvidence:
    graph: bool = False        # E1: graph ring / terminal overlap / tandem
    span_reads: int | None = None   # E2: reads anchored >= span_anchor on both sides of a junction (None: no reads)
    method: str = ""           # graph | overlap | tandem | annotated | ""
    conflict: bool = False
    circular: str = "no"       # yes | unverified | hint | annotated | no   (DESIGN 5.6 verdict of this replicon)
    clipped: int = 0           # reads clipped at the junction (E2 conflict evidence)
    overlap: int = 0           # self-overlap length (bp) seen, strict or weak
    identity: float = 0.0
    period: int = 0            # tandem period (bp), 0 if none
    copies: float = 0.0
    inverted_terminal: int = 0  # H4 (DESIGN_GFA §7.2.2): inverted terminal repeat length (bp) of a linear replicon, diagnosis only
    itr_span: dict = field(default_factory=dict)  # itr_span_check: reads anchored inside the ITR running to each end (diagnosis only)


@dataclass
class PathCand:
    id: str = ""
    seq: str = ""
    length: int = 0
    steps: list = field(default_factory=list)       # [(node, strand)]
    circular_graph: bool = False
    kind: str = "ring"         # ring | resolved | tandem | overlap | joined | linear | unresolved_part
    genes: list = field(default_factory=list)
    uniq_genes: int = 0
    dup_genes: int = 0
    walk_support: int = 0
    depth: float = 0.0
    rel_copy: float = 0.0
    repeats: list = field(default_factory=list)     # [(start, end)] copy>=2 regions on seq (for repcheck)
    expected_len: int = 0      # copy-implied length (tie-break 4), 0 = unknown
    source: str = ""           # sdbg | contig
    reason: str = ""           # preset partial reason (unresolved_part: thread failure reason, repeat_conflict with unres_reason_passthrough off; circ_unverified for unjoined fragments)
    segs: list = field(default_factory=list)       # [(node_key "<tag>.<uid>", '+'|'-')] graph segments of the path (GFA export); steps is unchanged
    repeat_fill: list = field(default_factory=list)  # sdbg/bridge.py repfill / repeat_unspanned records (empty: no desert handled)


@dataclass
class Replicon:
    id: str = ""
    best: PathCand | None = None
    isoforms: list = field(default_factory=list)
    circ: CircEvidence = field(default_factory=CircEvidence)
    repcheck: str = "unchecked"   # ok | none | conflict | unresolved | unchecked
    verdict: str = ""             # circle | partial | excluded (preliminary in S6; decide.py in S7 is final)
    reason: str = ""
    role: str = "mt"              # mt | minicircle | unassigned_circle
    shared_with: str = ""
    gene_completeness: dict = field(default_factory=dict)
    variants: list = field(default_factory=list)
    end_pileup: tuple | None = None
    depth: float = 0.0
    rel_copy: float = 0.0
    foreign: dict = field(default_factory=dict)   # R1-B: F1-F3 evidence of a foreign_mt exclusion (core/foreign.py), else {}
    s6_reason: str | None = None  # Phase 1 #3: S6 evidence (reason, role) snapshot taken by the first decide(); later decide()
    s6_role: str | None = None    # calls start from it, so a decision never feeds on an earlier decision's output


@dataclass
class Walk:
    read: str
    steps: list = field(default_factory=list)
