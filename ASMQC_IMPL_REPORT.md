# mtasm qc 实现报告（DESIGN_asmqc §10 第 1–2 步）

工作树：/media/cody/18T_R1/yzz/hifi-mt-wt/asmqc（未 commit）。

## 1. 改动的文件与函数
- mtasm/core/polish.py：新增 `Edit`、`vote_edits_cov`、`vote_edits`（从 `_round` 抽出的投票体）；`_round` 改为调用它，写回循环不变。
- mtasm/core/decide.py：新增纯函数 `numt_like(gene_frac, flank, depth_ratio, p, length)`；`numt_partial` 保留早期基因/环检查与 linear_molecule 否决，再调用它。
- mtasm/qc/（新）：__init__、refcmp.py（read_fa/align/gene_order/same_order 原样复制自 bench/metrics.py，新增 compare）、params.py（QcParams）、inputs.py、structqc.py、geneqc.py（含 _rescue）、verdict.py、run.py。
- mtasm/cli.py：新增 `qc` 子命令与 cmd_qc。
- tests/mtasm/test_qc_steps12.py（新，19 项）；tests/mtasm/test_stage_hash.py：MODULE_STAGES 加 "qc/geneqc.py": UNSTAGED（qc 不是缓存阶段）。

## 2. pytest
`392 passed, 108 skipped in 40.46s`
（MTASM_DB、MTASM_BENCH 已设）

## 3. 真实数据（12 样本，--db .../dev/pdb，输出在 scratchpad qcreal/<run>_v2/qc/）
| 项 | 期望 | 观测 |
|---|---|---|
| Ridgeia himt/oatk/oatk_c5 | 抓出 | suspect_foreign |
| Ridgeia mtasm/mitohifi | no_output | no_output |
| Spirobrachia oatk | 抓出 | suspect_misassembly（overlap_untrimmed） |
| Spirobrachia oatk_c5 | 抓出 | suspect_misassembly（concatemer） |
| Spirobrachia 其余 | pass | unverified（无读段，上限） |
| Pione himt（--taxon Porifera） | 抓出 | suspect_misassembly（overlap_untrimmed） |
| Pione mtasm 附加序列 | numt_like | extra_sequences；numt_like |
| Echinopora himt | edge_8 为主 | edge_8，extra_sequences_dominant |
| Echinopora mitohifi | 不完整 | 加 rescue 后只剩 genes_missing + frameshift（未再达 suspect_incomplete；加 rescue 前为 pcg_missing） |
| Echinopora mtasm | no_output | no_output |
| Patella/Asterina/Lepidonotus/Hermodice | pass 类 | unverified（无读段）；仅 Patella 有 frameshift_or_stop，Hermodice oatk 有 frameshift_or_stop；无 genes_missing |
| Sabellastarte 4 个工具 | – | 仍 genes_missing（COX2/ATP8 缺，疑为分歧大，未再查） |
每样本约 1.5–3 s。

注意：Pione 是海绵，必须用 --taxon Porifera；用 Annelida 会全部误判 foreign（用法问题，非代码）。

## 4. 与设计的偏差及原因
1. rescue 轮：设计未写。range-culling 使 ATP8/ND4L/COX2 被相邻长命中遮蔽，造成大量假 genes_missing；已仿 core locate_pcg 加一轮掩码重搜（QcParams.rescue_masked，默认开；只补该序列缺的基因）。
2. QcParams 独立于核心 Params；overlap_identity 用 0.98（核心 0.99）。
3. bench/metrics.py 未改（在工作树外且被 gitignore）；refcmp 为复制。
4. EXIT 映射放在 qc/verdict。
5. 未做 rRNA/nhmmer；run_diamond 未改；taxon_vote 未扩展。
6. 未实现「≥2 个致命问题 → fail」。无 mt_main 且无 foreign 时报 fail。
7. 未匹配基因的序列归为 redundant / non_mt（保守）。
8. numt_like 阈值沿用核心 strict 规则（深度未知永不判 numt）；qc 无读段时 numt 判定依赖 numt_like 之外的 pident/PCG 数规则（numt_pident 60、numt_min_pcg 3）。
9. 无读段时状态上限为 unverified（read_qc_unchecked）；--reads 仅接受并告警；无 resume/repcheck/GFA；第 3–5 步未做。
10. 单元测试中 vote_edits 只测空输入；polish 一致性依赖既有 polish 测试（全部通过）。
