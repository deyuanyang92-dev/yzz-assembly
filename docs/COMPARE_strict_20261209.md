# COMPARE strict accuracy, 2026-12-09 (integ/beat-himt aacdb4f)

Source: bench/accuracy_report.tsv (bench/accuracy.py --annotate; truth ceshi_eval/truth/truth_table.tsv). Y = pass, N = fail, - = not evaluable (no output). Tool dirs: ceshi_eval/runs_integ_20261209/tools_stopgap (stopgap symlinks). mtasm_old = runs/mtasm, with the 5 runs of rerun_20261209_latest taking precedence. mtasm_integ_lin = stopgap scoring of the linear molecule in work/out/mtgenes/linear (ERR6897437/438 only; accuracy.py misses that path, ISSUES I-3).

## 1. Per sample x tool

| run | species | tool | status_self | circ | S-id | S-cov | S-len | S-gap | S-topo | S-order | S-genes | S-taxon | S-clean | strict | nt_id | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ERR14209174 | Littorina_saxatilis | himt | complete | yes | N | Y | Y | Y | Y | Y | Y | Y | Y | N | 0.99482 | 59827.2 |
| ERR14209174 | Littorina_saxatilis | oatk | output | no | N | N | N | Y | N | Y | Y | Y | Y | N | 0.99724 | 17058.9 |
| ERR14209174 | Littorina_saxatilis | oatk_c30 | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | NA |
| ERR14209174 | Littorina_saxatilis | mitohifi | complete | yes | N | Y | Y | Y | Y | Y | Y | Y | Y | N | 0.99078 | 21725.6 |
| ERR14209174 | Littorina_saxatilis | mtasm_old | partial | NA | N | N | N | N | N | N | N | Y | N | N | NA | 2133.4 |
| ERR14209174 | Littorina_saxatilis | mtasm_integ | complete | yes | N | Y | Y | Y | Y | Y | Y | Y | Y | N | 0.99374 | 2284.0 |
| ERR13725949 | Ridgeia_piscesae | himt | complete | yes | - | - | - | - | - | - | - | N | - | N | NA | 913.5 |
| ERR13725949 | Ridgeia_piscesae | oatk | complete | yes | - | - | - | - | - | - | - | N | - | N | NA | 229.2 |
| ERR13725949 | Ridgeia_piscesae | oatk_c30 | no_output | NA | - | - | - | - | - | - | - | Y | - | Y | NA | NA |
| ERR13725949 | Ridgeia_piscesae | mitohifi | no_output | NA | - | - | - | - | - | - | - | Y | - | Y | NA | 227.8 |
| ERR13725949 | Ridgeia_piscesae | mtasm_old | foreign_only | NA | - | - | - | - | - | - | - | Y | - | Y | NA | 207.7 |
| ERR13725949 | Ridgeia_piscesae | mtasm_integ | foreign_only | NA | - | - | - | - | - | - | - | Y | - | Y | NA | 586.5 |
| ERR6897437 | Haliclystus_octoradiatus | himt | output | no | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 1.0 | 3653.6 |
| ERR6897437 | Haliclystus_octoradiatus | oatk | output | no | Y | N | N | Y | N | N | Y | Y | Y | N | 1.0 | 768.0 |
| ERR6897437 | Haliclystus_octoradiatus | oatk_c30 | output | no | Y | N | N | Y | N | Y | Y | Y | Y | N | 1.0 | 985.4 |
| ERR6897437 | Haliclystus_octoradiatus | mitohifi | output | no | N | Y | N | Y | N | N | N | Y | Y | N | 0.81868 | 1215.2 |
| ERR6897437 | Haliclystus_octoradiatus | mtasm_old | partial | NA | N | N | N | N | N | N | N | Y | N | N | NA | 984.5 |
| ERR6897437 | Haliclystus_octoradiatus | mtasm_integ | complete | NA | N | N | N | N | N | N | N | Y | N | N | NA | 586.9 |
| ERR6897437 | Haliclystus_octoradiatus | mtasm_integ_lin | complete | no | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99989 | 586.9 |
| ERR6897438 | Haliclystus_octoradiatus | himt | output | no | Y | Y | N | N | N | Y | Y | Y | Y | N | 0.99978 | 19251.5 |
| ERR6897438 | Haliclystus_octoradiatus | oatk | output | no | Y | N | N | Y | N | N | N | Y | Y | N | 1.0 | 861.0 |
| ERR6897438 | Haliclystus_octoradiatus | oatk_c30 | output | no | Y | N | N | Y | N | Y | Y | Y | Y | N | 1.0 | 3559.4 |
| ERR6897438 | Haliclystus_octoradiatus | mitohifi | output | no | N | Y | N | Y | N | Y | Y | Y | Y | N | 0.98948 | 1344.9 |
| ERR6897438 | Haliclystus_octoradiatus | mtasm_old | partial | NA | N | N | N | N | N | N | N | Y | N | N | NA | 1145.9 |
| ERR6897438 | Haliclystus_octoradiatus | mtasm_integ | complete | NA | N | N | N | N | N | N | N | Y | N | N | NA | 655.0 |
| ERR6897438 | Haliclystus_octoradiatus | mtasm_integ_lin | complete | no | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99984 | 655.0 |
| ERR6412040 | Patella_pellucida | himt | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99993 | 7682.4 |
| ERR6412040 | Patella_pellucida | oatk | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99993 | 846.4 |
| ERR6412040 | Patella_pellucida | oatk_c30 | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | NA |
| ERR6412040 | Patella_pellucida | mitohifi | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 1.0 | 1182.5 |
| ERR6412040 | Patella_pellucida | mtasm_old | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99993 | 641.1 |
| ERR6412040 | Patella_pellucida | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99993 | 718.3 |
| ERR14835533 | Spirobrachia_grandis | himt | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99888 | 5011.3 |
| ERR14835533 | Spirobrachia_grandis | oatk | output | no | Y | Y | N | Y | N | N | Y | Y | Y | N | 0.99858 | 264.4 |
| ERR14835533 | Spirobrachia_grandis | oatk_c30 | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | NA |
| ERR14835533 | Spirobrachia_grandis | mitohifi | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99882 | 4342.5 |
| ERR14835533 | Spirobrachia_grandis | mtasm_old | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99888 | 328.4 |
| ERR14835533 | Spirobrachia_grandis | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99888 | 286.1 |
| ERR8575393 | Lepidonotus_clava | himt | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 5832.0 |
| ERR8575393 | Lepidonotus_clava | oatk | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 697.2 |
| ERR8575393 | Lepidonotus_clava | oatk_c30 | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | NA |
| ERR8575393 | Lepidonotus_clava | mitohifi | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | 2063.6 |
| ERR8575393 | Lepidonotus_clava | mtasm_old | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 420.9 |
| ERR8575393 | Lepidonotus_clava | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 490.0 |
| ERR12760787 | Hermodice_carunculata | himt | complete | yes | N | Y | Y | Y | Y | N | Y | Y | Y | N | 0.9988 | 1619.9 |
| ERR12760787 | Hermodice_carunculata | oatk | complete | yes | N | Y | Y | Y | Y | N | Y | Y | Y | N | 0.9988 | 670.4 |
| ERR12760787 | Hermodice_carunculata | oatk_c30 | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | NA |
| ERR12760787 | Hermodice_carunculata | mitohifi | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | 730.2 |
| ERR12760787 | Hermodice_carunculata | mtasm_old | complete | yes | N | Y | Y | Y | Y | Y | Y | Y | Y | N | 0.9988 | 441.2 |
| ERR12760787 | Hermodice_carunculata | mtasm_integ | complete | yes | N | Y | Y | Y | Y | N | Y | Y | Y | N | 0.9988 | 435.6 |
| ERR12319376 | Sabellastarte_sp | himt | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 6003.6 |
| ERR12319376 | Sabellastarte_sp | oatk | complete | yes | Y | Y | Y | Y | Y | N | Y | Y | Y | N | 0.99961 | 788.4 |
| ERR12319376 | Sabellastarte_sp | oatk_c30 | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | NA |
| ERR12319376 | Sabellastarte_sp | mitohifi | no_output | NA | N | N | N | N | N | N | N | Y | N | N | NA | 774.1 |
| ERR12319376 | Sabellastarte_sp | mtasm_old | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 475.9 |
| ERR12319376 | Sabellastarte_sp | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99961 | 465.5 |
| ERR13245300 | Echinopora_horrida | himt | complete | yes | Y | Y | Y | Y | Y | - | - | Y | N | N | 0.99967 | 2940.6 |
| ERR13245300 | Echinopora_horrida | oatk | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99967 | 2185.4 |
| ERR13245300 | Echinopora_horrida | oatk_c30 | complete | yes | Y | Y | Y | Y | Y | - | - | Y | Y | - | 0.99967 | 2703.3 |
| ERR13245300 | Echinopora_horrida | mitohifi | output | no | Y | N | N | N | N | N | N | Y | Y | N | 0.99857 | 4040.6 |
| ERR13245300 | Echinopora_horrida | mtasm_old | complete | yes | Y | Y | Y | Y | Y | N | Y | Y | Y | N | 0.99967 | 1933.6 |
| ERR13245300 | Echinopora_horrida | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | N | Y | Y | Y | N | 0.99967 | 962.4 |
| ERR13420773 | Asterina_phylactica | himt | complete | yes | Y | N | N | Y | Y | Y | Y | Y | Y | N | 0.99994 | 3232.7 |
| ERR13420773 | Asterina_phylactica | oatk | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99988 | 801.5 |
| ERR13420773 | Asterina_phylactica | oatk_c30 | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99988 | 4612.4 |
| ERR13420773 | Asterina_phylactica | mitohifi | complete | yes | N | Y | Y | Y | Y | Y | Y | Y | Y | N | 0.99891 | 1671.9 |
| ERR13420773 | Asterina_phylactica | mtasm_old | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99976 | 686.7 |
| ERR13420773 | Asterina_phylactica | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 0.99976 | 576.0 |
| ERR11641088 | Pione_sp | himt | complete | yes | Y | Y | N | Y | Y | Y | Y | Y | Y | N | 1.0 | 10768.2 |
| ERR11641088 | Pione_sp | oatk | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 1.0 | 115218.5 |
| ERR11641088 | Pione_sp | oatk_c30 | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 1.0 | 117083.3 |
| ERR11641088 | Pione_sp | mitohifi | complete | yes | N | Y | Y | Y | Y | Y | Y | Y | Y | N | 0.99708 | 18474.4 |
| ERR11641088 | Pione_sp | mtasm_old | complete_with_partial | yes | Y | Y | Y | Y | Y | Y | Y | Y | N | N | 1.0 | 1234.8 |
| ERR11641088 | Pione_sp | mtasm_integ | complete | yes | Y | Y | Y | Y | Y | Y | Y | Y | Y | Y | 1.0 | 803.2 |

## 2. Per tool summary

n_complete follows accuracy.py summarize (self-reported complete and topology yes/no; includes the HiMT/oatk false completion on ERR13725949). Strict rate = strict pass / 11 runs with a target (ERR13725949 is absent_in_run).

| tool | n_runs | n_complete (self complete, topo yes/no) | n_complete excl. absent-run | n_circular_raw (circ=yes) | strict pass /11 targets | complete rate /12 | strict rate /11 | false positives | CPU total s (runs with CPU) | CPU / HiMT (same runs) |
|---|---|---|---|---|---|---|---|---|---|---|
| himt | 12 | 10 | 9 | 10 | 5 | 83% | 45% | 1 | 126736 (n=12) | 1.000 |
| oatk | 12 | 8 | 7 | 8 | 5 | 67% | 45% | 1 | 140389 (n=12) | 1.108 |
| oatk_c30 | 12 | 3 | 3 | 3 | 2 | 25% | 18% | 0 | 128944 (n=5) | 3.236 |
| mitohifi | 12 | 5 | 5 | 5 | 2 | 42% | 18% | 0 | 57793 (n=12) | 0.456 |
| mtasm_old | 12 | 7 | 7 | 8 | 5 | 58% | 45% | 0 | 10634 (n=12) | 0.084 |
| mtasm_integ | 12 | 9 | 9 | 9 | 6 | 75% | 55% | 0 | 8850 (n=12) | 0.070 |
| mtasm_integ+lin (stopgap) | 12 | 11 | 11 | 9 | 8 | 92% | 73% | 0 | 8850 (n=12) | 0.070 |

## 3. CPU (user+sys, from time.txt; integ run with 6 parallel jobs x 12 threads, load average 13-21)

| run | himt CPU s | mtasm_old CPU s | mtasm_integ CPU s | integ / HiMT | integ / escalate4 | escalate4 CPU s | integ wall | integ peak RSS GB | integ status | reasons | escalation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ERR14209174 | 59827.2 | 2133.4 | 2284 | 0.038 | 1.074 | 2127.3 | 5:00.24 | 1.11 | complete | repeat_len_heterogeneous | core:repeat_unspanned |
| ERR13725949 | 913.5 | 207.7 | 586.5 | 0.642 | 0.939 | 624.4 | 2:13.35 | 4.57 | foreign_only | - | seed_foreign_only |
| ERR6897437 | 3653.6 | 984.5 | 586.9 | 0.161 | 1.069 | 548.9 | 1:49.23 | 1.03 | complete | - | - |
| ERR6897438 | 19251.5 | 1145.9 | 655.1 | 0.034 | 1.045 | 627 | 1:51.68 | 1.02 | complete | - | - |
| ERR6412040 | 7682.4 | 641.1 | 718.3 | 0.093 | 1.092 | 657.9 | 2:08.43 | 1.06 | complete | - | - |
| ERR14835533 | 5011.3 | 328.4 | 286.1 | 0.057 | 0.962 | 297.3 | 1:29.97 | 1.16 | complete | - | - |
| ERR8575393 | 5832 | 420.9 | 490 | 0.084 | 1.234 | 397.1 | 1:30.01 | 1.04 | complete | - | - |
| ERR12760787 | 1619.9 | 441.2 | 435.6 | 0.269 | 1.075 | 405.3 | 1:23.87 | 1.07 | complete | - | - |
| ERR12319376 | 6003.6 | 475.9 | 465.5 | 0.078 | 1.046 | 445.1 | 1:32.77 | 1.06 | complete | - | - |
| ERR13245300 | 2940.6 | 1933.6 | 962.4 | 0.327 | 1.035 | 930 | 2:25.11 | 1.07 | complete | - | - |
| ERR13420773 | 3232.7 | 686.7 | 576 | 0.178 | 1.008 | 571.5 | 1:54.23 | 1.01 | complete | - | - |
| ERR11641088 | 10768.2 | 1234.8 | 803.2 | 0.075 | 0.863 | 930.6 | 2:33.91 | 1.00 | complete | - | - |

## 4. mtasm_integ extra runs (not in the 12-run truth table)

| run | input | taxon / gencode | status | reasons | escalation | CPU s | wall | peak RSS GB | note |
|---|---|---|---|---|---|---|---|---|---|
| spike_3x | spike 3x (1 Gb) | Annelida/5 | foreign_only | - | seed_foreign_only | 101.9 | 1:01.74 | 1.06 | no mt output (foreign_only) |
| spike_5x | spike 5x | Annelida/5 | partial | broken,no_unique_start | - | 336.9 | 1:06.82 | 1.06 | no ring; genes-only |
| spike_10x | spike 10x | Annelida/5 | partial | broken | - | 1503.1 | 3:02.30 | 1.22 | recruit stage CPU 1450 s |
| spike_30x | spike 30x | Annelida/5 | partial | repeat_conflict | - | 294.2 | 1:25.46 | 1.06 | no ring; genes-only |
| spike_3x_full | 3x_full (ERR13725949 full + 18.6x spike, 1 Gb sees 3x) | Annelida/5 | partial | broken,dead_end | seed_foreign_only | 9105.8 | 14:25.55 | 4.57 | escalated 1->4 Gb; recruit stage CPU 8530 s; no ring |
| negctrl_N1 | N1 Liposcelis 2 circular chr mix | Psocodea/5 | foreign_only | - | - | 4.1 | 0:03.79 | 0.04 | both real chromosomes lost; foreign_only |
| negctrl_N3 | N3 Hydra 2 linear chr mix | Hydrozoa/4 | error | - | - | 1.7 | 0:01.74 | 0.03 | syncasm segfault (exit -11), rc=3 |
| negctrl_B1 | B1 Mytilus F+M mix | Mytilida/5 | partial | broken,dead_end,repeat_conflict | - | 35 | 0:24.40 | 0.24 | record only |
| ERR13725951_4g | ERR13725951_4g (Ridgeia sister run, 4 Gb) | Annelida/5 | partial | broken | - | 179.5 | 1:00.31 | 1.15 | no target mt expected? record only |

Spike strict scoring (truth_spike.tsv, ceshi_eval/accuracy_spike.tsv):

| run | status_self | strict | S-taxon | CPU s |
|---|---|---|---|---|
| spike_3x | foreign_only | N | Y | 101.9 |
| spike_5x | partial | N | Y | 336.9 |
| spike_10x | partial | N | Y | 1503.1 |
| spike_30x | partial | N | Y | 294.2 |
| spike_3x_full | partial | N | Y | 9105.8 |

## 5. KPI

| item | mtasm_integ | HiMT | verdict |
|---|---|---|---|
| complete rate (12 runs, accuracy.py as-is) | 9/12 | 10/12 (9/11 excl. absent-run) | not higher |
| complete rate with linear-output stopgap (Haliclystus x2 read from mtgenes/linear) | 11/12 | 10/12 | higher |
| raw circular count (circ=yes) | 9 | 10 (9 excl. absent-run) | not higher (KPI-1 requires >=) |
| strict accuracy (/11 targets) | 6/11 as-is; 8/11 stopgap | 5/11 | higher in both |
| false positives (12-run table: absent-run output or S-taxon=N) | 0 | 1 | 0 |
| negctrl N1 (2 real chromosomes must stay mt) | foreign_only (both lost) | n/a | FAIL (KPI-3) |
| negctrl N3 | crash rc=3 (syncasm exit -11) | n/a | FAIL |
| spike 5x/10x/30x complete + strict | partial / partial / partial | n/a | FAIL |
| spike 3x_full | escalated, partial, CPU 9106 s (recruit stage 8530 s vs HiMT 913.5 s on this input; limit 0.7 x HiMT) | n/a | FAIL |
| ERR13725949 CPU (limit 640 s) | 586.5 s | see section 3 | ok (limit 640 s) |
| Haliclystus 6897437/438 (status complete, circ=no, S-topo, ITR 866-916) | complete (circ=no); S-topo Y only in stopgap scoring (as-is: no_output) | see section 1 | ok under stopgap only |
| ERR14209174 complete, S-id | complete; S-id N (identity 0.99374 < 0.995; HiMT 0.99482 also N) | S-id N | S-id not met |
| every run CPU <= HiMT | yes (12/12) | - | ok |
| non-escalated CPU <= 1.05 x escalate4 | 5 runs above (ERR6897437 1.069, ERR6412040 1.092, ERR8575393 1.234, ERR12760787 1.075, ERR14209174 1.074); machine load 13-21 during run | - | not met (see ISSUES I-6) |
