#!/usr/bin/env python3
# Drop the page cache of the given files (same mechanism as vmtouch -e; no root needed). Usage: python3 -I evict_cache.py FILE...
import os, sys
for p in sys.argv[1:]:
    fd = os.open(p, os.O_RDONLY)
    try:
        os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
    finally:
        os.close(fd)
