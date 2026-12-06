"""mtasm.core: assembly core. Light re-exports (standard library only, DESIGN_GFA_AND_GRAPH Step 5 table):
`from mtasm.core import Params, PathCand, estimate_copy, propagate_copy`."""
from mtasm.config import Params
from mtasm.model import PathCand
from mtasm.copynum import estimate_copy, propagate_copy

__all__ = ["Params", "PathCand", "estimate_copy", "propagate_copy"]
