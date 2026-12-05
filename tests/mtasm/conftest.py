import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pytest


@pytest.fixture(scope="session")
def fixtures_dir(tmp_path_factory):
    """All synthetic fixtures (a)-(j), generated once per session with seed 1."""
    import simulate
    d = tmp_path_factory.mktemp("fx")
    for n in simulate.ALL:
        simulate.write_fixture(d, n, 1)
    return d
