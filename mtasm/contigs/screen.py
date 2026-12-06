"""Old import path of mtasm.core.screen (Phase 2). This module replaces itself in sys.modules with mtasm.core.screen, so
`from mtasm.contigs import screen` / `import mtasm.contigs.screen` give the very same module object: monkeypatching
screen.SCREEN_MAX_BASES etc. through either name affects the functions."""
import sys

from mtasm.core import screen as _screen

sys.modules[__name__] = _screen
