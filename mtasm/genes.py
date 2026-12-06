"""Public path of the gene locator (Phase 2): `from mtasm import genes` -> locate_pcg, locate_rrna, locate_genes, summarize,
canon_gene, db_dir, rrna_dir, run_diamond, pick_phylum ... The implementation stays in mtasm/core/genes.py (old path, still
valid). This module replaces itself in sys.modules with mtasm.core.genes, so both names are the very same module object:
a monkeypatch of genes.locate_pcg through either name is seen by every caller."""
import sys

from mtasm.core import genes as _genes

sys.modules[__name__] = _genes
