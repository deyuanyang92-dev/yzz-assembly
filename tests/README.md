# mtasm tests

Some tests need external data. Without it they are skipped (not errors).

| variable | meaning |
|---|---|
| MTASM_BENCH | benchmark data directory (contains data/, dev/proto2, ...). Tests marked `needs_bench` are skipped if unset or missing. |
| MTASM_DB | directory containing the diamond DB `ann.dmnd` (and metasm.dmnd). Tests marked `needs_db` are skipped if `ann.dmnd` is absent. |
| MTASM_RRNA_HMM | directory of rRNA HMMs (<Phylum>.rrnL.hmm / rrnS.hmm), e.g. from a Mitom checkout (models/rrna_hmm). |

Full run:

    MTASM_BENCH=<bench> MTASM_DB=<bench>/dev/pdb MTASM_RRNA_HMM=<Mitom>/models/rrna_hmm pytest -q

Bare `pytest -q` must give 0 failed and 0 errors. The full run takes about 11 minutes.

Development machine (cody) values, as requested for this step (spec conflict noted in docs/ADVERSARIAL_R2_stepB.md):

    MTASM_BENCH=/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench
    MTASM_DB=$MTASM_BENCH/dev/pdb
    MTASM_RRNA_HMM=/media/cody/18T_R1/yzz/Mitom/models/rrna_hmm
