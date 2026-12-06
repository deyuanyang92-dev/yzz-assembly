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

## Changes

- **Step 6 (R7, per-stage params hash)**: each cached stage (sample / seed / recruit / flye / core) hashes only the
  parameters it and its upstream stages consume (`mtasm/config.py` `STAGE_FIELDS`, table in
  `docs/R7_step6_stage_table.md`), so e.g. a changed `polish_rounds` reruns only core on `--resume`. `status.json` keeps
  the full `param_hash` and adds `stage_hashes`. **This makes `--resume` of existing run directories rerun all stages once.**
  Removed unused params `min_mt_len`, `self_repeat_len`, `self_repeat_identity`.

## Tests

```bash
pytest -q tests/mtasm
```

Tests that need benchmark data are skipped or fail when `MTASM_BENCH` is not set.
