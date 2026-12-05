"""Compat shim: the data model moved to mtasm.model (breaks the io/sdbg -> core import cycle, DESIGN 7.3.2)."""
from mtasm.model import *  # noqa: F401,F403
from mtasm.model import (AsmGraph, CircEvidence, Edge, GeneHit, Node, PathCand,  # noqa: F401
                         Replicon, TaxonVote, Walk)

__all__ = ["AsmGraph", "CircEvidence", "Edge", "GeneHit", "Node", "PathCand", "Replicon", "TaxonVote", "Walk"]
