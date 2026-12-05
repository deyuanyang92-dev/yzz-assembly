# mtasm

Mitochondrial genome assembler / extractor for PacBio HiFi reads (YZZ Team).

```bash
python -m mtasm --help
```

## Configuration

Paths to external data are read from environment variables:

| variable | meaning |
|---|---|
| `MTASM_DB` | directory with the protein databases (`ann.dmnd`, `metasm.dmnd`) |
| `MTASM_RRNA_HMM` | directory with rRNA HMM models |
| `MTASM_BENCH` | benchmark data root, used only by the real-data tests |

## Tests

```bash
pytest -q tests/mtasm
```

Tests that need benchmark data are skipped or fail when `MTASM_BENCH` is not set.
