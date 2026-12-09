# ISSUES, integ/beat-himt T15 regression (2026-12-09)

Recorded by the executor; none of these was fixed here (no code changed). Run root: ceshi_eval/runs_integ_20261209 (OUT). E = /media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/ceshi_eval.

| id | symptom | command / evidence | log |
|---|---|---|---|
| I-1 | negctrl_N3: syncasm segfault (exit -11), mtasm status error, rc=3 | regress.sh negctrl N3 (see OUT/regress.sh) | OUT/negctrl_N3/work/out/work/seed/syncasm.log |
| I-2 | negctrl_N1 (--taxon Psocodea, mixed with Annelida chromosomes): status foreign_only, foreign_groups Annelida 5145, both real chromosomes lost | regress.sh negctrl N1 | OUT/negctrl_N1/run.log, status.json |
| I-3 | bench/accuracy.py find_outputs does not see work/out/mtgenes/linear/*_mt_linear.fasta, so ERR6897437/438 (status complete, circular=no) score no_output | scoring with tools_stopgap/mtasm_integ; stopgap dir tools_stopgap/mtasm_integ_lin (header " circular=no" appended) gives rows appended as mtasm_integ_lin in bench/accuracy_report.tsv | E/runs_integ_20261209/accuracy.log, acc_integ_lin.log |
| I-4 | spike_ridgeia: 3x foreign_only (E1 seed_foreign_only), 5x partial (broken, no_unique_start), 10x partial (broken), 30x partial (repeat_conflict); none strict | regress.sh spike_*; E/accuracy_spike.tsv, E/truth/truth_spike.tsv (stopgap truth) | OUT/spike_*/run.log |
| I-5 | CPU: spike_3x_full 9105.8 s (recruit stage 8530 s), spike_10x 1503 s (recruit 1450 s); 3x_full ended partial (broken, dead_end) after escalation 1 to 4 Gb | E/spike_ridgeia/make_3x_full_stopgap.sh builds the input (18.63x of OZ461320 pool, seed 2003/3003) | OUT/spike_3x_full/run.log, time.txt |
| I-6 | non-escalated CPU / escalate4 above 1.05: ERR6897437 1.069, ERR6412040 1.092, ERR8575393 1.234, ERR12760787 1.075, ERR14209174 1.074. Caveat: load average 13-21 during this batch vs 6-7 for escalate4 (6 jobs x 12 threads in parallel), so contention is not excluded | time.txt in each run dir vs runs_regress/escalate4 | OUT/<run>/time.txt |
| I-7 | ERR12760787: S-id N (identity 0.9988) and S-order N for integ, while mtasm_old S-order Y on the same sequence; suggests annotation or start-rotation sensitivity | bench/accuracy_report.tsv rows ERR12760787 | accuracy_work/annot |
| I-8 | ERR13245300 (Echinopora): S-order N (mtasm_old N, oatk Y) | accuracy_report.tsv | accuracy_work/annot |
| I-9 | ERR14209174: S-id N, identity 0.99374 (masked 0.99719); HiMT 0.99482 also N; probable truth-sequence question | accuracy_report.tsv | |
| I-10 | spike_3x_full depth was checked by spike reads only (43 spike reads, 18.59x, -0.2%); full-library minimap2 check too slow, killed | E/spike_ridgeia/work/spike3x_full_check.tsv | |
| I-11 | ERR13725951_4g: partial, one 13,620 bp contig at depth 28; identity to the Ridgeia mt not verified (the mapping check returned nothing usable) | OUT/ERR13725951_4g | run.log |
| I-12 | Not run: Patella spike, --seed-foreign-retry 3x_retry, rotation-invariance cmp_rot, spike 4x (outside the listed batch) | | |
