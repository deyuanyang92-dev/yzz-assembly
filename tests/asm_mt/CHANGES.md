# tests/asm_mt changes 2026-12-03 (S0)
Backups: inventory.tsv.bak_20261203, files.tsv.bak_20261203, gca_paths.tsv.bak_20261203 (gca_paths.tsv unchanged).
- inventory.tsv: n_contig/has_fai backfilled from fai/*.fai (116 of 140 zero rows filled; has_fai yes=174, no=24). Dropped pathA column. Rows 198 (GCF_000326865.2 not present in inventory; no duplicate rows). longest_contig, n_10_25kb, genome_Mb NOT backfilled (outside scope).
- files.tsv: removed 141 rows pointing to A dir (size 4096, AnnelidaphylogenyCZK-250503) and 1 GCF_000326865.2 row (B path); 340 -> 198 rows.
- Assemblies still without fai: 24 (list: nofai.txt). Design said 25; difference = the GCF duplicate.
- gca_paths.tsv: untouched (col 2 empty, as noted in design).
