"""Compat shim: copy-number functions moved to mtasm.copynum (DESIGN 7.3.2)."""
from mtasm.copynum import *  # noqa: F401,F403
from mtasm.copynum import (COPY_MAX_ARRANGE, COPY_MIN_SEED_LEN, COPY_SEED_TOL, COPY_TOL,  # noqa: F401
                           CopyResult, cp6_verdict, estimate_copy, propagate_copy, weighted_median)

__all__ = ["COPY_MAX_ARRANGE", "COPY_MIN_SEED_LEN", "COPY_SEED_TOL", "COPY_TOL", "CopyResult",
           "cp6_verdict", "estimate_copy", "propagate_copy", "weighted_median"]
