"""Unified inverted-terminal-repeat (ITR) extent (PLAN_beat_himt_20261209 section 8.3).

One pure function shared by the P2 linear solver (sdbg/linear.py), circ.linear_class and bench/accuracy.py. The implementation lives in
mtasm.seqov (layer-neutral: sdbg never imports core, test_layering); this module re-exports the same object, so
`from mtasm.core.itr import itr_extent` works everywhere (bench/accuracy.py imports it from here)."""
from mtasm.seqov import itr_extent  # noqa: F401

__all__ = ["itr_extent"]
