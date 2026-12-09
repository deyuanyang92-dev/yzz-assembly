# REPEATSPAN 实现报告（feat/repeat-span，2026-12-09）

设计：/media/cody/18T_R1/yzz/hifi-mt/docs/DESIGN_repeat_span_opus.md。工作树：/media/cody/18T_R1/yzz/hifi-mt-wt/repeatspan。初版提交 2121bad；审查修复（§7）在其后提交，未 push、未合并。

## 1. 改动

| 文件 | 内容 |
|---|---|
| mtasm/sdbg/bridge.py（新） | lowcx 判据（25-mer 内不同 3-mer ≤ lowcx_max_3mers=7，双链对称）、读段内串联第二档（mask_tandem，默认关）、mask_lowcx、find_deserts（环上用双倍序列，可跨原点）、span_reads（荒漠两侧 repfill_flank=400 bp 内的唯一 25-mer 锚点，每条读段取最内侧锚点）、median_span（下中位数，并列取最小读段号）、fill_repeats（用中位跨越读段替换重复；n_span < span_min_reads 时返回 cut）、end_probe / _unspanned_ends（掩蔽图死端是否冲进荒漠）、itr_end_span（线状 ITR 末端读段计数，只诊断）、rescue（auto 驱动） |
| mtasm/config.py | 新 Params：repeat_mask=auto、lowcx_max_3mers=7、repeat_tandem=False、repeat_tandem_unit_max=200、repeat_tandem_min_copies=3、repeat_tandem_min_reads=2、repfill=True、repfill_min_len=100、repfill_flank=400、repeat_het_min_bp=50、repeat_het_frac=0.1、itr_span_check=True；全部加入 STAGE_OWN_FIELDS["recruit"]（进 stage hash） |
| mtasm/sdbg/graph.py | assemble(..., sketches=None)：可传入掩蔽后的 sketch；不传时行为不变 |
| mtasm/model.py | PathCand.repeat_fill、CircEvidence.itr_span（默认空） |
| mtasm/core/decide.py | BRIDGE_REASONS（定义在 mtasm/model.py：repeat_unspanned、repeat_masked_broken）加入线状原因白名单 |
| mtasm/core/paths.py | candidates_from_sdbg：环用 fill_seq；repeat_unspanned 的环降为 unresolved_part（序列为切掉荒漠后的线状部分）；带诊断记录的非环结果原因改为 repeat_unspanned。replicons：itr_span_check 且有 ITR 时写 circ.itr_span |
| mtasm/pipeline.py | _core 在 thread 后调用 bridge.rescue（off 时不调用）；repeat_fill / repeat_unspanned 记录写入 variants.tsv（type=repeat_fill / repeat_unspanned，alt=len=min/med/max;one_sided=n[;heterogeneous]，reads=n_span）；有异质性时 reasons 加 repeat_len_heterogeneous；result.json 与 status.json evidence 加 repeat_span（非空时才写）；_rep_dict 只在非空时加 repeat_fill / itr_span |
| mtasm/cli.py | reads 子命令加 --repeat-mask {auto,off,always}、--no-repfill、--no-itr-span-check（off 同时关 ITR 计数） |
| tests/mtasm/test_stage_hash.py | sdbg/bridge.py 归入 CORE_ALGO |
| tests/mtasm/test_repeat_span.py（新） | 15 个单测 + 8 个 slow 模拟测试（见 §2、§7） |

auto 规则（§3.2）：基线有 ≥cand_min_len 的组分未成环才重跑；掩蔽结果须环总长严格更大，且每个基线环都能在掩蔽结果中按 sdbg_dup_len_tol + sdbg_dup_jaccard（去掉 lowcx hash 的 synset）匹配到，才采用。采用时保留基线环对象本身（序列逐碱基不变），只加入新环和掩蔽后的非环结果；repfill 只作用于新环。

开关：--repeat-mask off 不调用 rescue，也不做 ITR 计数（core/paths.itr_check_on）；实测 g4 rec.fq 上 main 与工作树 off 的 candidates.tsv、mt_circles.fasta、variants.tsv、graph/*.gfa、paths.tsv 逐字节一致（cmp）。repfill=False / itr_span_check=False 时不产生新键。例外：status.json 的 params 列表与 param_hash / recruit stage hash 因新字段而变，旧运行 --resume 会重算 recruit 及之后的阶段。

## 2. pytest

新增 tests/mtasm/test_repeat_span.py：
- 单测：lowcx 判据（参照实现、向量化一致、双链对称）；mask 统计与 hash 清除；荒漠检测（线状、跨原点、短于 repfill_min_len 不报）；中位数读段与并列规则；fill_repeats 选中位读段（含负链读段）与异质性；n_span 不足降级（cut、单侧计数）；rescue off / 不触发时原对象返回且不读读段；新参数进 recruit stage hash；itr_end_span。
- slow 模拟（随机 17 kb 基底 + sim.py 同型重复）：at 型 4 格 auto 成环且长度误差 ≤max(30, 10% 重复长)；mini 型 3 格 auto 环数 ≥ off 且基线环不变。

裸环境（无 MTASM_BENCH/DB）原样摘要行（审查修复后）：
```
345 passed, 186 skipped in 45.63s
```
（初版 rebase 前为 328 passed, 184 skipped；2121bad 已 rebase 到 main 23e6799，基数随之变化。）

三变量环境（MTASM_BENCH、MTASM_DB=…/hifimt_bench/dev/pdb、MTASM_RRNA_HMM=/media/cody/18T_R1/yzz/Mitom/models/rrna_hmm）原样摘要行（审查修复后，/tmp/claude-1000/s/062712067354/scratchpad/pytest_fix2.txt）：
```
524 passed, 6 skipped, 1 xfailed in 776.10s (0:12:56)
```
初版为 505 passed, 6 skipped, 1 xfailed in 752.08s。修复中途一次全量跑有 1 项失败（test_layering::test_core_imports_sdbg_only_lazily_in_paths：paths.py / decide.py 顶层 import 了 sdbg.bridge），已把 BRIDGE_REASONS 移到 mtasm/model.py、bridge_reason 改为函数内导入后重跑通过。
此前同一命令未设 MTASM_RRNA_HMM 时有 3 项失败（test_genes_taxon ×2、test_s8_reads），原因均为缺 rRNA HMM 路径（环境问题）；设 MTASM_RRNA_HMM=/media/cody/18T_R1/yzz/Mitom/models/rrna_hmm 后全部通过。

## 3. 真实数据（Littorina rec.fq，离线探针 /tmp/claude-1000/s/062712067354/scratchpad/rs_probe.py：assemble→thread→rescue→candidates→replicons→decide→polish）

对照：HiMT ERR14209174 final_mt.fa（17,508 bp），minimap2 2.x -x asm5 -c --cs。

| 样本 | 预期 | 实际 |
|---|---|---|
| g4（73 reads）auto | 单环 ≈17,515；\|polish 长 − 17,508\| ≤ 60；n_span ≥15；heterogeneous | status=complete，1 环；图长 17,511，polish 后 17,511（+3）；n_span=20，单侧 10，跨越长度 672/1218/1630，heterogeneous=true；masked_frac 0.34，ring_bp 0→17,885（掩蔽图），填充后 17,511 |
| g4 vs HiMT | identity / indel | 全长覆盖（两段，分在原点）：10,050 bp 段 identity 0.99751、7,472 bp 段 1.00000；总 17,497/17,522 = 0.99857；替换 0；插入 5 处 14 bp、缺失 5 处 11 bp，全部在 HiMT 3,694–4,637（TA 重复区 3,514–4,808 内） |
| g8（60 reads）auto | 同上，n_span ≥12 | complete，1 环；图长 17,520，polish 后 17,509（+1）；n_span=15，单侧 3，跨越长度 740/1227/1617，heterogeneous=true |
| g8 vs HiMT | identity / indel | 10,061 bp 段 0.99513、7,472 bp 段 1.00000；总 17,484/17,533 = 0.99721；替换 0；插入 7 处 25 bp、缺失 5 处 24 bp，全部在 HiMT 3,752–4,637 |
| 1e9（11 reads）auto | 不成环；原因 repeat_unspanned | 审查修复后：status=partial，reasons=[broken, repeat_unspanned]；14,135 bp 件为 repeat_unspanned（含死端末端 400 bp，k-mer 命中 1.0），1,734 bp 件不含该末端（命中 0.0），保持 broken（初版两件都被改成 repeat_unspanned，即审查 MED-3）；诊断：掩蔽图 l8 单元右端冲进荒漠，n_enter=2、n_span=1、单侧 1、run_max=1,108 bp；掩蔽结果未被采用（used=baseline，无更多环） |
| g4 off | 旧行为 | partial / repeat_conflict，16,507 bp（与改动前一致） |

CLI 端到端（mtasm reads -i g4 rec.fq --annotate fast）：auto → status=complete kind=circles reasons=repeat_len_heterogeneous，circles=1，fast 注释 12 PCG（无 rRNA HMM），variants.tsv 有一行 `c0 11067 11067-12285 len=672/1218/1630;one_sided=10;heterogeneous  20 repeat_fill`，status.json evidence.repeat_span 有统计；--repeat-mask off → partial / repeat_conflict，无 repeat 行。

## 4. 模拟网格（设计验收 §8.2，用真实实现重跑设计的 144 个 fq：/tmp/claude-1000/s/062712067354/scratchpad/repeat/sim/）

结果：/tmp/claude-1000/s/062712067354/scratchpad/grid/*.json。

| 类型 | jitter | off 环 | auto 环 | auto 新环长度误差 ≤max(30,10%) | auto 少于 off 的格 |
|---|---|---|---|---|---|
| at | 0 | 0/36 | 18/36 | 18/18 | 0 |
| at | 0.15 | 3/36 | 20/36 | 17/17 | 0 |
| mini | 0 | 23/36 | 23/36 | —（全为基线环） | 0 |
| mini | 0.15 | 2/36 | 2/36 | — | 0 |

- at 成环 38/72（验收 ≥28/72，达标）。
- 掩蔽新环长度误差达标 35/35 = 100%（验收 100%，达标）。auto 中 3 个超差环（at_300_10_*_0.15，−16,518 bp 的小环）与 off 完全相同，是被原样保留的基线环，不是本改动产生。mini 0.15 的 2 个 +116/+123 环同理。
- mini 每格 auto ≥ off（达标）。
- 随机基底网格（3 种子 × 48 格，/tmp/claude-1000/s/062712067354/scratchpad/grid/rb_out.jsonl）：at 成环 off 2/48 → auto 41/48，新环 39 个中 36 个长度达标（3 个超差均为 at_300 jitter 0.15，+46/+46/+50，超 30 bp 上限）；mini auto 与 off 每格相同。

## 5. 不回退与 CPU（验收 §8.3 / §8.5）

11 个带 rec.fq 的样本（…/ceshi_eval/runs/mtasm/<id>/work/out/work/recruit/rec.fq；设计列 12 个“等”，盘上只有 11 个）：off 与 auto 的环序列在旋转/反向互补规范化后全部一致（11/11），环数一致；auto 采用掩蔽结果的样本 0 个（ERR14209174 即 1e9 报 1 个 unspanned 末端）。
rescue 额外 CPU：0–0.37 s；这些样本整次运行 CPU 280–880 s，增幅 <0.2%（验收 ≤2%，达标）。基线已成环但还有其他 ≥cand_min_len 非环组分的 4 个样本（ERR12760787、ERR12319376、ERR11641088、ERR13245300）也会触发一次掩蔽重跑（最多一次 assemble，符合 §8.5）。
结果：/tmp/claude-1000/s/062712067354/scratchpad/grid/reg_out.jsonl。

## 6. 偏差与原因

1. 1e9 的诊断依据：设计按“n_span < span_min_reads”降级成环。1e9 在掩蔽后仍不成环，没有可填的环，因此改为看图事实——掩蔽图非环单元的末端，读段越过末端后第一个 syncmer 是 lowcx（end_probe），且荒漠 ≥repfill_min_len，即记 repeat_unspanned；审查修复后，只有包含该死端末端 repfill_flank bp（k-mer ≥90%）的基线非环单元才接收记录（初版按读段重叠 ≥一半，见 §7 MED-3）。n_span ≥ span_min_reads 的死端记为 repeat_masked_broken（§7 MED-2）。1e9 实测 n_span=1（<2），与阈值结论一致。
2. 采用掩蔽结果时保留基线环对象，不用掩蔽图中重建的“同一个环”：保证基线环逐碱基不变（§8.3），代价是基线环不会被 repfill。
3. variants.tsv 的 repeat 行坐标是 polish 前的环坐标；polish / 旋转后可能偏移（docstring 已注明）。后续可在 canon 之后换算。
4. 加了 CLI 开关 --repeat-mask / --no-repfill（任务只要求 Params）：否则用户无法在命令行恢复旧行为。
5. 不回退样本 11 个而非 12 个（盘上只有 11 个 rec.fq）。
6. slow 模拟测试用随机基底 seed 7 的 4 个 at 格与 3 个 mini 格（随机基底下有 7/48 at 格不成环，见 §4），不是整张网格。
7. repeat_tandem（第二档）已实现、默认关，未在网格上评估；itr_end_span 只有单测，本地无真实线状 ITR 数据。
8. 1e9 仍需更多读段：它只有 11 条读段，跨越读段 1 条，无法成环是数据限制，本改动把含死端的那一件的原因从旧运行的 repeat_conflict 改成可解释的 repeat_unspanned。

## 7. 审查修复（docs/REVIEW_repeatspan_impl_opus.md）

| 项 | 修复 | 测试 |
|---|---|---|
| MED-1 微小基线环阻止采用 | bridge.accept_match：只有 ≥cand_min_len 的基线环必须在掩蔽结果中有匹配；小环原样保留在输出里 | test_accept_match_ignores_micro_baseline_ring（单测）；test_micro_baseline_ring_does_not_block_adoption（slow：at_1300_80 seed 7 基线注入 4 bp 环，仍 used=masked 且成 1 环） |
| MED-2 有跨越读段仍报 repeat_unspanned | 死端记录加 kind：n_span < span_min_reads → repeat_unspanned，否则 repeat_masked_broken（读段跨过了重复，是掩蔽图断开，加读段无用）；bridge_reason 汇总（任一端缺跨越读段即 repeat_unspanned）；variants.tsv type 随之；model.BRIDGE_REASONS 两个原因都进 decide 白名单 | test_dead_end_kind_by_span_count[n_span=1/3]（end_probe 实测 n_span） |
| MED-3 未采用时也改写基线原因、可覆盖 linear_molecule | used=baseline 时，只有某个单元包含死端末端 repfill_flank=400 bp（双链 k-mer ≥90%）的基线非环结果才接收记录（relabel_baseline），并记下命中单元（repeat_diag_uids），simple 结果只改命中单元；paths.linear_reason：桥接原因永不覆盖 linear_molecule（broken 仍可被细化；repeat_conflict 等原有覆盖顺序不变） | test_relabel_baseline_needs_flank_overlap（另一条链命中、半个末端不命中、无关序列不命中、环不动）；test_linear_reason_never_replaces_linear_molecule |
| LOW-MED-4 off 不等于旧行为 | paths.itr_check_on：repeat_mask=off 时不做 ITR 计数；CLI 加 --no-itr-span-check，帮助文字更正 | test_repeat_mask_off_disables_itr_span（300 bp ITR 线状复制子：auto 有 itr_span 且调用 1 次，off 为空且不调用） |

实测复核（审查者驱动 review_rs/offauto.py，新代码，结果 /tmp/claude-1000/s/062712067354/scratchpad/fixreg/out/，对比脚本 fixreg/cmp.py）：
- off 与旧行为（repeat_mask off + itr_span_check False，审查时的 out1/out2）在 status / reasons / 复制子 / unres 上 16/16 一致（11 个真实样本 + g4/g8 + 3 个线状模拟）。
- auto：10 个已成环 / 无荒漠的真实样本与修复前 auto 一致；g4、g8 仍 used=masked、complete、单环（17,511 / 17,520 图长，与 §3 相同）。
- ERR14209174（1e9）：见 §3 表。
- 6 kb 网格：at_6000_80_6000_0、at_6000_10_6000_0 由 repeat_unspanned 改为 repeat_masked_broken（n_span ≥2）；at_6000_80_15000_0.15、at_6000_30_10000_0.15、at_1300_10_10000_0.15、at_3000_10_6000_0 的基线件不含死端末端（k-mer 命中 0.0），恢复基线原因（repeat_conflict / broken / circ_unverified / no_unique_start）。命中率只出现 1.0 或 0.0，90% 阈值不在边缘。
- lin_tel：基线 11,855 bp 件含死端末端，记 repeat_unspanned（无基因，status 仍 not_found）。

修复后仍存在的限制：
- at_6000_80_15000_0.15 中掩蔽图有 13,864 bp 的非环死端件，而基线只有 1,352 bp 的重复缠结件。因为采用条件是“环总长严格更大”，这个更好的线状结果不会被采用。属于审查 L3 一类，本次未改。
- 审查的 L1、L2、L4、L5 未处理，状态保持审查时的描述。
