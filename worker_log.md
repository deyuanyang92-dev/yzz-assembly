# worker_log: integ/beat-himt (PLAN_beat_himt 10.3 / 10.4)

Branch: integ/beat-himt (worktree .claude/worktrees/integ, from main 8206518). Not pushed; main untouched.

## Merge steps (all --no-ff)
1. feat/accuracy: no conflict.
2. feat/linear: conflict mtasm/core/itr.py (add/add) -> took linear version (seqov re-export). tests/mtasm/test_itr.py (accuracy) and test_linear_itr*.py (linear) are different files, no conflict; both kept and pass.
3. feat/foreign-extra: no textual conflict. Checked: config foreign_*/redundant_* in the decide STAGE set, pipeline keeps _is_linear canon branches and foreign_probe, test_stage_hash has core/foreign.py.
4. feat/escalate: no textual conflict (config, cli, pipeline auto-merged). Checked: escalate_*/max_input_bases_cap in recruit STAGE set, _core and _core_graph keep _is_linear + foreign_probe + escalation loop.
5. feat/seed-foreign-retry: conflicts mtasm/cli.py (kept both foreign_extra and seed_foreign_retry lines) and mtasm/reads/seed.py (signatures unified:
   seed_syncasm(reads, p, wd, final=True, fallback=True), seed(reads, p, wd, mode, final=True, fallback=True); subset round returns when status ok or near_full or not fallback).
   pipeline base seed: final=(_next_limit(p, info)==0); E3 _escalate_seed: final=True, fallback=False.
   seed_foreign_retry default False (config + cli store_true default False; --no-seed-foreign-retry kept).
   Tests: fake_seed signatures updated; new: base round final=False / E3 (True, False), escalation off -> final=True; test_default_off, test_default_params_no_retry.
6. T15a (decide.py): rs.linears with reason linear_molecule -> verdict "linear_molecule" (role mt), counted as main in status: complete / complete_with_partial / partial rules per 10.4; d.reasons only from verdict partial.
   Follow-ups: foreign.py Y candidates include verdict linear_molecule (behaviour kept); export/writer.py unit_names + partial group, export/qchook.py, export/status.py (n_linear, summary line) accept verdict linear_molecule (older result.json partial+linear_molecule still named _mt_linear).
   pipeline._mains / clean_complete already accepted verdict linear_molecule (from feat/escalate). Tests updated in test_s7, test_r7_adjudication; new test_decide_linear_molecule_counts_as_complete, test_linear_molecule_verdict_names_and_counts.

## Tests
Command: MTASM_BENCH=<hifimt_bench> MTASM_DB=<bench>/dev/pdb MTASM_RRNA_HMM=Mitom/models/rrna_hmm PYTHONPATH=<main>/bench pytest -q tests
Result: 670 passed, 6 skipped, 1 xfailed, 3 failed (888 s). The 3 failures are tests/test_mitohifi_collect.py: bench/tools/*.sh is untracked in the repo and absent from the worktree; with bench/tools copied from the main checkout all 3 pass (copy removed again).
Without env vars (bench data missing): 486-490 passed, 189 skipped.

## Notes / open points for Opus
- 10.4 says "foreign check never treats linear_molecule as X"; current foreign.apply tests every d.mt_partial (incl. linear_molecule) as X next to a main ring, and existing tests (test_apply_second_chromosome_is_kept) rely on it. Left unchanged (behaviour-preserving). Decide if linear_molecule should be excluded from X.
- Decision.kind stays "circles" for complete runs that contain linear_molecule (kind_of_status table unchanged); topology is in replicons[].circ, file name _mt_linear, status n_linear.
- Linear-only complete run annotates the linear unit only with --annotate-partial (writer: circles or p.annotate_partial); unchanged.
- Ridgeia CPU limit (<=640 s, 0.7 x HiMT; non-escalated <=1.05 x escalate4) is a T15 acceptance criterion only (PLAN 10.2 b / 10.5); no code or tracked doc carries the old 457 s number, nothing to change in the repo. T16-1..4 follow-ups not started.
- plan 10.3 step 2 "append accuracy-only test cases to linear's test_itr.py": not applicable, file names differ (accuracy: test_itr.py, linear: test_linear_itr.py).
