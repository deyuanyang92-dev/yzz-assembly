# asmqc 第 1–2 步审查修复报告（Opus 实现，2026-12-09）

依据：/media/cody/18T_R1/yzz/hifi-mt/docs/REVIEW_asmqc12_opus.md
worktree：/media/cody/18T_R1/yzz/hifi-mt-wt/asmqc（分支 feat/asmqc；未 commit、未 push）

改动文件：mtasm/cli.py、mtasm/qc/{geneqc,params,run,structqc,verdict}.py、tests/mtasm/test_stage_hash.py；
新增 mtasm/qc/dbcheck.py、tests/mtasm/test_qc_fixes.py（17 项）。

## 1. 逐条改动

| 审查项 | 改动 |
|---|---|
| HIGH-1 融合记录（NC_062036.1\|cox1 含 COX2） | ① geneqc 融合守卫：命中 slen > 1.5× 该基因中位长时，对该区段（±200 bp）用 `-k 5` 重新 blastx（qc 自带 `run_region_rows`，因核心 `run_diamond` 写死 `-k 1`）；若同链另一 PCG 命中（sfrac ≥ 0.2）与之重叠 ≥ 150 bp，则用拆分后的命中取代可疑命中。② 新模块 qc/dbcheck.py：按基因 blastp（`-k 5`），某记录 ≥ 50 aa 且 ≥ 0.15 只被其他基因覆盖即判为融合；`write_clean` 输出剔除后的库；`long_factor` 参数默认 0（关）。③ 未改共享库 dev/pdb，另建 pdb_v2（见 §2）。 |
| HIGH-2 同聚物 indel 致端部重叠漏检 | structqc 新增 `global_overlap`：用 minimap2 asm20 将 seq[:ov+pad] 与 seq[L-ov-pad:] 做全局比对复核，可吸收 12 bp 级 indel；开关 `overlap_recheck`。核心 circ._overlap_aln 未动（缺陷见 TODO）。 |
| MED-1 / MED-1b / MED-2 救援 | 低 qcov 首轮命中可在遮蔽后救援（MED-1b）；主命中 PCG < 3 时不救援；救援命中不参与分类群投票，也不能把片段从 numt_like 抬出。 |
| MED-3 | 新类别 `mt_conflict`（与主 mt 冲突的非拷贝），与部分拷贝的 numt_like 区分。 |
| MED-4 | 投票只用主命中（非救援）；NUMT 判定先于外源判定；稀疏分类群（< 5 条登录号）上溯到第一个 ≥ 5 的祖先（normalise_taxon）；外源时给出 taxon_mismatch_or_contamination 提示。 |
| MED-6 | 顶层状态默认取最佳 run，`--exit-by best\|worst` 可选；非法值报 ValueError。 |
| LOW-1 / LOW-6 | main_key 修正；CLI 帮助文字更新。 |
| MED-5 | 采用方案 (a)，见 §5。 |

## 2. 新库 pdb_v2（未替换主库，由用户/主会话决定）

路径：/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/dev/pdb_v2
（ann.dmnd、ann.faa、cons.fna、pcg.fna、mk_small.sh 原样复制；metasm、meta 重建）

重建命令（diamond 2.1.8）：
```
# 1) 剔除记录（mtasm.qc.dbcheck.write_clean，src=dev/pdb，dst=dev/pdb_v2）
python3 -c "from mtasm.qc import dbcheck as d; [d.write_clean(f'SRC/{n}.faa', f'DST/{n}.faa', {'NC_062036.1|cox1|'}) for n in ('metasm','meta')]"
# 2) 建 dmnd
cd DST
/home/cody/miniforge3/envs/busco/bin/diamond makedb --in metasm.faa -d metasm --quiet
/home/cody/miniforge3/envs/busco/bin/diamond makedb --in meta.faa -d meta --quiet --threads 16
```
结果：metasm 8870 → 8869 条，meta 140779 → 140778 条，各少 1005 aa。

dbcheck 检查结果：
- metasm.faa：只标出 NC_062036.1|cox1（1005 aa，COX2 额外 232 aa / 0.231，same_cov 0.519）。
- meta.faa：只标出 NC_034006.1|atp8（Homoiodoris，55 aa，全被 ATP6 命中覆盖，same_cov 0），疑似标注错误，仅报告未删。
- **NC_062037.1|cox1**（Leptophyton benayahui，799 aa）也是融合记录（COX2 额外 240 aa / 0.30）：与 NC_062036.1|cox1 互相提供同基因覆盖，因此默认不被标出（互掩）。它不在 metasm 中，但**仍在 pdb_v2/meta.faa**；mtasm 代码目前不引用 meta.dmnd。是否删除由用户决定。
- 打开 long_factor 1.5 后，meta 标出 13 条：上述两条 cox1、atp8，另有 10 条 Spiralia cox2（267–451 aa，COX1 额外约 105–121 aa，same_cov 0）。推测是 `-k 5` 下长记录家族失去同基因覆盖造成的假象，未核实，因此 long_factor 默认关闭，只作可选项。

## 3. pytest

命令：`MTASM_BENCH=…/hifimt_bench MTASM_DB=$MTASM_BENCH/dev/pdb MTASM_RRNA_HMM=/media/cody/18T_R1/yzz/Mitom/models/rrna_hmm python3 -m pytest -q -p no:cacheprovider`

摘要行原文：

`510 passed, 6 skipped, 1 xfailed in 777.60s (0:12:57)`

（注：不设 MTASM_RRNA_HMM 时 test_genes_taxon ×2 和 test_s8_reads::test_pipeline_fixture_a_complete 因缺 rRNA 模型失败，与本改动无关。）

## 4. 期望 vs 实测

| 样本 | 期望 | 实测 |
|---|---|---|
| Sabellastarte | cox1 不再被融合记录拉低 | 12/13（缺 ATP8）；cox1 58.6 → 87.2 ✔ |
| Littorina | 13/13 | 13/13 ✔ |
| Lepidonotus oatk | 13/13 | 13/13 ✔ |
| Patella oatk_c5 | 检出端部重叠 | overlap_untrimmed，ov 2772，修剪后 14950，method global ✔（in_frac 0.704 → 0.79 旧库；pdb_v2 下 0.692） |
| Pione（Clionaidae） | 稀疏分类群上溯；片段仍 numt_like | 上溯到 Heteroscleromorpha；片段保持 numt_like ✔；contig_1 现为 2/13 |
| Echinopora himt | 不变 | 12/13，不变 ✔ |
| Echinopora MitoHiFi | 按 MED-5 降级 | 7/13 → suspect_incomplete（有意改变）✔ |
| ERR13420773 | 13/13 | 仅在 pdb_v2 下 13/13（库效应）✔ |
| Ridgeia | 仍为外源 | suspect_foreign，并附 taxon_mismatch_or_contamination 提示（Octocorallia，91.9）✔ |
| 顶层状态 | 按最佳 run | best-of-runs ✔ |

## 5. MED-5 决定：方案 (a)

规则：核心基因缺失 ≥ 3 个（不计 ATP8、ND4L）→ `pcg_missing`。理由：
1. 只看本组装自身，单工具输入即可判，不依赖同批其他组装；
2. 通过 best_acc 的谱系感知，已经考虑类群基因组成；
3. Echinopora MitoHiFi（7/13）变为 suspect_incomplete，符合设计 §7 的期望；
4. Haliclystus MitoHiFi 仍只是警告，不误杀；
5. 方案 (b) 的 `fewer_genes_than_peer`（与同批对照）留作后续工作。

## 6. 偏差

- Echinopora MitoHiFi 状态有意改变（见 §4）。
- 部分（非拷贝）片段归为 numt_like；只有与主 mt 冲突的才是 mt_conflict。
- 自动推断分类群（auto-taxon）推迟。
- 顶层状态改为 best-of-runs（旧行为用 `--exit-by worst`）。
- ERR13420773 只在 pdb_v2 下才是 13/13。
- Pione contig_1 现为 2/13。
- write_clean 输出的 FASTA 不折行。
- tests/mtasm/test_stage_hash.py：MODULE_STAGES 加入 `"qc/structqc.py": (UNSTAGED,)`（structqc 读 Params，需登记）。
- structqc.global_overlap 参数 `cp` 改名为 `p`（stage_hash 规则要求 Params 参数名为 p/params/P）。

## 7. TODO

- 核心 circ._overlap_aln 的窗口一致度算法吸收不了 12 bp indel（qc 已用全局比对复核兜底，核心待修）。
- LOW-5：ITR 长度被低估，未处理。
- 是否用 pdb_v2 替换 dev/pdb，由用户决定；NC_062037.1|cox1 是否从 meta.faa 删除，同上。
- dbcheck 对融合记录对的互掩问题：long_factor 可选，但会带来 Spiralia cox2 假阳性，需更好的判据。
