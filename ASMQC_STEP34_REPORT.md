# asmqc 第 3–4 步实现报告（readqc / verdict 汇总 / 子阶段续跑 / pipeline qc 阶段）

日期 2026-12-09。工作树 /media/cody/18T_R1/yzz/hifi-mt-wt/asmqc（分支 feat/asmqc）。审查 docs/REVIEW_asmqc34_opus.md 的修复见 §6（H1、M1、M2、L2），§1、§5 中被 §6 取代的地方已标注。设计：/media/cody/18T_R1/yzz/hifi-mt/docs/DESIGN_asmqc_opus.md §3、§5、§6.3、§10。
校准使用的 diamond 库：**$MTASM_BENCH/dev/pdb_v2**（/media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/dev/pdb_v2），-t 24，串行执行。

## 1. 改动

| 文件 | 内容 |
|---|---|
| mtasm/qc/readqc.py（新） | R 证据：分级取样（sample_levels，固定种子 + salt "qc"）、minimap2 -c --cs 比对（map_bucket）、analyze()。产出 ReadEv：深度带（none <5× / low 5–20× / normal）、zero_gaps、low/high_cov、读段分歧度、接合处 span/clip、线状末端（linear_molecule / linear_broken / unresolved）、≥20 bp indel 簇（串联重复豁免 → repeat_length_variable）、断点（≥300 bp 非末端 clip）、**uncrossed_join**（新，见 §4）、共识编辑密度与 PCG 内移码（**相邻 30 bp 内的编辑合并，净长度 %3≠0 才算**，见 §4）、corrected_length |
| mtasm/qc/params.py | R 阈值全部进 QcParams（design §3/§8 默认值）；新增 cross_flank=100、frame_group=30；QC_STAGE_FIELDS + qc_stage_params()：每个子阶段只取自己的参数进续跑键 |
| mtasm/qc/verdict.py | read_reasons()；CODE_CLASS（T/S/R）与 multiple_fatal 规则；judge_run 增加 reads_checked：无读段 → read_qc_unchecked，状态封顶 unverified；有读段但深度不足 → unchecked_low_depth → unverified；运行级 summary {main, main_length, main_status, main_depth, corrected_length, n_seq, n_by_class} |
| mtasm/qc/run.py | QC_VERSION "2"；子阶段缓存 _Cache：stages/<name>/{.done, stage.json, data.pkl}，键 = 阶段参数 + 该阶段代码闭包哈希（同 P0-8 的 provenance._closure/_hash_files）+ DB 指纹 + 输入 sha1；阶段 genes / struct / ref / sample / map_<label>_<A|B>_L<k>；qc.json 的 resume.stages 记录 computed / reused；读段证据按 mt_main 深度 <20× 逐级加量（上限 qc_max_bases）；qc.tsv 新列 depth_med … breakpoints、uncrossed、corrected_len |
| mtasm/export/qchook.py（新） | （§6 起由 cli 在 pipeline 返回后调用 after_run）pipeline 的 qc 阶段：按 writer 的命名写 OUT/qc/input_mt.fa（环 → circular=yes，linear_molecule → circular=no，其余不标）并调用 run_qc；结果写入 status.json 的 evidence.qc 与 qc_status；异常时 qc_status=error，**从不改动运行本身的 status / 退出码** |
| mtasm/pipeline.py | **§6 已还原为 3822329**（不含 qc）；qc 阶段改由 cli.py 调用 |
| mtasm/cli.py | reads / contigs 的 --no-qc；qc 子命令：--reads 生效（检查文件与 minimap2）、--qc-max-bases（Gb）、--resume、--resume-ignore-code |
| tests/mtasm/test_qc_steps34.py（新，15 个） | indel 簇插入 / 重复豁免 / 低深度跳过；接合处无支持；线状 ITR 接受 / 线状断裂；零覆盖缺口；断点；有读段的移码；**补偿性编辑合并**；**uncrossed_join**；无读段封顶；≥2 类 fail 规则；真实 minimap2 的运行汇总 + 续跑（参数改动只重算 struct）；qchook 记录 |
| tests/mtasm/test_qc_steps12.py | clean() 辅助：给旧用例挂一个干净 ReadEv（新语义下无 ReadEv = unverified） |
| tests/mtasm/test_stage_hash.py | 新模块登记到 UNSTAGED |

## 2. pytest

全量（MTASM_DB=dev/pdb，MTASM_RRNA_HMM=Mitom/models/rrna_hmm）：

```
525 passed, 6 skipped, 1 xfailed in 918.62s (0:15:18)
```

（上一基线为 510 passed, 6 skipped, 1 xfailed；新增 15 个 test_qc_steps34 用例。）

## 3. 校准：expected vs observed（qc 子命令，带 --reads，库 dev/pdb_v2）

结果目录 /media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/ceshi_eval/asmqc_step34/<ERR>/qc/{qc.json,qc.tsv}；脚本 calib.sh（首轮）、calib2.sh（frame_group 后）、calib3.sh（uncrossed_join 后）、calib4.sh（最终，uncrossed_join 加末端堆积要求；结果与 r3 相同），日志 <ERR>.r4.log。

| 样本 | 组装 | design 期望 | 观测（最终 r4） | 关键证据 | 一致？ |
|---|---|---|---|---|---|
| Asterina ERR13420773（57×，1 Gb） | HiMT edge_56 16,013 | suspect_misassembly（indel_cluster ~4810 +443；circular_unsupported） | **suspect_misassembly** | indel_cluster ins444@16011，46/55 读段；corrected_length 16,457（mtasm 16,455） | 是；簇位于接合处而非 ~4810（坐标系不同）；无 circular_unsupported（见 §4.3） |
| | mtasm 16,455 | pass_with_warnings（frameshift_or_stop nad5） | pass | 无 | 状态低一级：pdb_v2 下 diamond 没报 nad5 移码 |
| | MitoHiFi 16,456 | pass_with_warnings | pass（首轮 suspect_misassembly） | ATP6 内 +1+1+1（9494/9497/9517）净 +3，合并后不再算移码 | 修正后基本一致 |
| Echinopora ERR13245300（75×，0.25 Gb） | HiMT 3 条 | pass_with_warnings；edge_8 mt_main；edge_3/4 numt_like | **pass_with_warnings** | edge_8 75×、63 条跨接合读段；frameshift_or_stop 警告 | 是 |
| | MitoHiFi 16,695 | suspect_incomplete 或 suspect_misassembly | **fail** | pcg_missing（T）+ zero_cov_gap [200–1018]、[13610–14575]，断点 L@1019 69/69、R@13611 51/51（R）→ multiple_fatal | 更严（≥2 类致命证据规则，见 §4.1） |
| Haliclystus ERR6897437（线状，36×，1 Gb） | HiMT edge_98 18,443 线 | pass_with_warnings（linear_molecule，linear_topology ITR） | **pass_with_warnings** | 两端读段堆积，ITR 242 bp，0 跨越读段 | 是 |
| | mtasm 主 18,180 | suspect_incomplete（linear_broken 或缺 ITR） | **suspect_misassembly**（首轮 pass_with_warnings） | mtasm 序列是 HiMT 线状分子的旋转（起点 = HiMT 12,443），两个端粒在 5,995 被接上：该点无读段跨越（两侧读段整齐结束、不 clip，深度 9）→ uncrossed_join | 是可疑类，类别不同（见 §4.2） |
| | MitoHiFi 15,099 | suspect_incomplete（linear_broken；genes_missing） | **suspect_misassembly** | breakpoint R@11455 24/24；genes_missing CYTB、ND4（警告） | 可疑类，类别不同 |
| Patella ERR6412040（29×，2 Gb） | mtasm / HiMT / oatk 14,950 环 | pass | pass_with_warnings ×3 | 只有 T 类 frameshift_or_stop（ND4L）警告；R 无问题，17–24 条跨接合读段 | 状态低一级，原因在基因证据（见 §5） |
| Littorina ERR14209174（15×，2 Gb） | oatk 15,881 线 | suspect_incomplete（linear_broken） | **unverified**（exit 2） | 左端 5 条读段中 2 条越过末端、右端 1/1；低于 linear_cross=3 → linear_end_unresolved | 未达期望，但不是假通过（见 §4.4） |

耗时（r4，-t 24，墙钟 / 峰值 RSS）：Asterina 42.4 s / 0.94 GB；Echinopora 73.5 s / 1.06 GB；Haliclystus 38.0 s / 0.74 GB；Patella 44.4 s / 0.98 GB；Littorina 73.1 s / 1.00 GB。

续跑：Patella 代码不变时 `--resume` 1.0–1.2 s（resume2/3/4），qc.json resume.stages 全部 reused（genes、struct、sample、map_*_A_L0–L2）。改了 readqc.py / params.py 后，相关阶段如预期重算（代码闭包哈希变了）；测试里只改 overlap_min 时只重算 struct。

pipeline 实跑（Patella，`mtasm reads --annotate fast -t 16`，pdb_v2）：76 s，status complete，evidence.qc = {status pass_with_warnings, reasons [frameshift_or_stop], main ERR6412040_mt_circle_1, reads_checked true, wall 8.6 s}。`--resume --no-qc` 3.3 s，qc_status skipped，pipeline 各阶段 reused。`--resume`（qc 开）45 s：genes / struct reused，sample / map 重算，因为第一次运行结束时 work/sample 被清理，qc 回退到原始输入（见 §5）。

## 4. 偏离设计

1. **fail 规则**：mt_main 上的致命原因来自 ≥2 个证据类（T / S / R）→ multiple_fatal → fail。设计表里 Echinopora MitoHiFi 期望 suspect_*，实测 fail（pcg_missing + 零覆盖 + 断点）。保留，因为三类独立证据同时否定时 fail 更诚实；如需对齐设计，把 CODE_CLASS 的门槛调成 3 即可。
2. **新增 uncrossed_join（R，misassembly）**：设计没有。校准时 Haliclystus mtasm 首轮是假通过：它把线状分子的两个端粒接成了一个环，读段在接点两侧整齐结束（不 clip，断点检测抓不到），而它的"接合处"其实是分子内部，所以被 38 条读段跨越。新规则：内部位置 ±100 bp 没有任何读段完整跨过、该处深度 >0、中位深度 ≥ junction_med（10），**并且两侧都有读段末端堆积**（±50 bp 内结束的读段数和开始的读段数，各自 ≥ max(3, 0.2×中位深度)，即两个分子末端相接）时才报告。离零覆盖或已报断点 ±120 bp 内的不重复报；接合处未被跨越时不看两端。Haliclystus mtasm 接点：10 条读段恰好在此结束、11 条恰好从此开始。5 个样本的其余组装没有报这一项；内部最少跨越读段数 Patella 18、Asterina 46、Echinopora HiMT 62、Haliclystus HiMT 10，但 Littorina oatk 只有 1（2–3× 的 AT 重复区）。所以低深度重复区存在误报风险（见 §5）。
3. **consensus_frameshift 合并补偿编辑**：设计按单个编辑判移码。Asterina MitoHiFi 在 ATP6 有 3 个 +1 编辑（24 bp 内，净 +3），不改变读框。现在同一 PCG 内相距 ≤30 bp（frame_group）的编辑合并，净长度 %3≠0 才报。编辑仍计入 consensus_errors 密度。
4. circular_unsupported 用 span < span_min_reads（2）判定，严重度为 incomplete（§3.4）。Asterina HiMT 的接合处被 46 条读段跨越，但这些读段都带 444 bp 插入，所以只报 indel_cluster，不报 circular_unsupported。
5. Littorina oatk：低深度带（15×），末端越过读段 2 / 1 条，不到 linear_cross=3 → unverified，没有给出 suspect_incomplete。没有为单个样本降低阈值。
6. main_key 选主序列不再使用深度；去掉了低深度带的单独警告（深度带直接改变阈值，深度 <5× 给 unchecked_low_depth）。
7. 未做：--emit-depth 输出、LOW-5 全局 ITR 重估。
8. qc 钩子放在 mtasm/export/qchook.py（与 writer 的命名共用），而非 pipeline.py 内。
9. ~~pipeline 的 qc 读段 = 本次运行的 work/sample 取样~~ → §6 M1：一律从原始输入独立取样。
10. test_qc_steps12 的旧用例需要挂一个干净 ReadEv（无读段现在封顶 unverified）。

## 5. 未决问题

- **Patella ND4L frameshift_or_stop**：三个独立组装都报（14,950 bp 完全一致，读段无共识编辑），多半是 ND4L 注释或密码子表问题（diamond / pdb_v2），不是组装错误。它让三者都停在 pass_with_warnings；是否把"读段共识无编辑"的 T 移码降为 info，留给 step 5 / Opus 决定。
- **（§6 M1 已修）pipeline --resume 与工作目录清理**：work/sample 在运行结束时清理，--resume 时 qc 回退到原始输入并重新取样，qc 结果可能与首次运行略有不同（不同读段样本）。可选方案：qc 一律用原始输入 + 自己的固定种子取样（可复现，代价相同），或在清理前保留 qc 的取样。
- uncrossed_join 只用这 5 个样本校准过，需要在 12 样本回归上确认没有误报。中位深度 <10× 时改报 join_unchecked_depth（§6 H1）；但 Littorina oatk 在 AT 重复区只剩 1 条跨越读段，局部低深度区可能误报。末端堆积要求已加上（读段末端分散的低深度凹陷不报，有测试），剩余风险是真实的局部末端堆积（例如重复区边界）。
- Haliclystus mtasm 同时报 circular_by_reads（警告）和 uncrossed_join：前者对"旋转的线状分子"有误导，可在有 uncrossed_join 时抑制。
- Littorina oatk：真值 17.51 kb，缺失段是 2–3× 的 AT 重复；低深度带下的末端越过判据可能需要按比例阈值（例如 over ≥ 2 且 over/n ≥ 0.3），需要更多线状断裂样本再定。

## 6. 审查修复（docs/REVIEW_asmqc34_opus.md：H1、M1、M2、L2）

### H1 低深度 5–10× 不再静默跳过

中位深度 5 ≤ med < 10（zero_gap_med / junction_med）时：

| 情况 | reason | 严重度 |
|---|---|---|
| 连续零覆盖 ≥ 200 bp（新参数 zero_gap_low_min） | gap_unchecked_depth | unverified |
| 声明环状、跨接合读段 < 2、无 clip_conflict | circular_unchecked_depth | unverified |
| 声明环状、跨越 ≥ 2 | 无，照常判定 | — |
| uncrossed 扫描发现两端接合 | join_unchecked_depth | unverified（不计入致命类） |
| med ≥ 10 时同一情况 | uncrossed_join | misassembly（不变） |

用 unverified 而不是 suspect_*：这几项判据没有在低深度下校准过，区分不了取样空洞和真实缺口（6×、15 kb 读段时随机零覆盖约占 1.5% 序列，泊松粗估）；但状态封顶，不会是 pass。qc.json 每条序列新增 skipped_checks（低深度被降级的检查；深度 < 5× 为 "all read checks"；无读段比对为 "(no reads mapped)"；无 --reads 为 "(no --reads)"）。uncrossed 扫描现在总是运行。readqc 中 uncrossed 的注释改为"两侧读段末端堆积；不检查 clip"（与代码一致，L2 注释问题）。

单测 test_low_depth_checks_not_silent：7× 无跨越 → unverified + circular_unchecked_depth；6× 缺口 → 只有 gap_unchecked_depth；6× 两分子端接合 → 只有 join_unchecked_depth；7× 且跨越 ≥ 2 → 无 unchecked 码；≥ 10× → 原有 circular_unsupported，无 unchecked 码。审查的探针 lowdepth_probe.py 的三个假通过现在都是 unverified。

### M1 qc 读段一律从原始输入独立取样

qchook 不再用 work/sample（运行结束会被清理），一律用用户给的原始读段文件 + qc 自己的固定种子取样（salt "qc"，按深度逐级加量，上限 2 Gb）；缺失的文件给 stderr 警告后跳过。evidence.qc 增加 reads_source。实测 Patella ERR6412040（mtasm reads -t 12）：首跑 110 s（含 qc 约 34 s，原始输入 22 Gb、levels_used 3、bases_used 2.007 Gb、中位深度 29×，pass_with_warnings / frameshift_or_stop）；--resume 3.5 s，qc 子阶段全部 reused，qc.json 与首跑相同（resume 记录除外）。结果：asmqc_step34/m1_qc_first.json、m1_qc_resume.json。代价：pipeline 内 qc 比用 1 Gb 样本慢（约 34 s vs 8.6 s）。

### M2 --no-qc 与旧缓存

- pipeline.py 在 recruit 的代码闭包里（LEAF_ENTRY），改它会让 recruit / flye / core 的代码 hash 全变。因此 pipeline.py 还原为 3822329，qc 改由 cli.py（不在任何阶段闭包内）在 pipeline 返回后调用 qchook.after_run：只在 status.json 存在、状态不是 error / running、且 export 已完成时运行，写 stages.qc 和 evidence.qc。--no-qc 时完全不调用，不写任何新字段。
- provenance.UNSTAGED_CODE 加 "qc/*"；测试保证没有阶段模块 import qc，stage_code_files 不含 qc 文件。
- 实测（3822329 归档 vs 新代码 --no-qc，Patella，都是 -t 16）：29/29 个产物 md5 相同；status.json 键集合相同（无 qc_status、无 evidence.qc）；annotation、replicons、stage_hashes、param_hash 相同；code_hashes 的 sample / seed / recruit / flye 相同。
- **取舍**：core 的代码 hash 变了一次（03ce31fe253b → 4977b23ff562），因为 3822329 时 qc/* 还算在 core 闭包里。旧运行目录 --resume 时 core 会重算一次（安全方向）；此后改 qc 代码不再使任何组装缓存失效。脚本 fix_m12.sh、fix_m2b.sh；结果 m2_old/、m2_new/。

### L2 uncrossed_join 触发率（r5，新代码，calib5.sh）

8 个动物样本 × 可用组装（mtasm / HiMT / oatk / MitoHiFi 的 final_mt.fa），dev/pdb_v2，-t 20，单样本 38–95 s、峰值 RSS ≤ 1.4 GB。共 33 条序列，有读段比对的 mt_main 21 条（中位深度 15–75×，都 ≥ 10×）。

| 码 | 触发序列数 | 说明 |
|---|---|---|
| uncrossed_join | 1 / 21 | Haliclystus ERR6897437 mtasm 18,180（两个端粒被接成环，真阳性）；同一物种第二个 run ERR6897438 的 mtasm 18,178 没有触发 |
| join_unchecked_depth、circular_unchecked_depth、gap_unchecked_depth | 0 / 21 | 这批样本没有 5–10× 的；低深度新码只有单测和探针覆盖 |

新加入的 Pione ERR11641088、Sabellastarte ERR12319376、Haliclystus ERR6897438 没有 uncrossed_join 误报；其余 5 个样本的状态与 r4 相同。12 个 numt_like 片段无读段比对，skipped_checks 已标注。9 个植物样本本轮没有跑（植物 mt 不是这轮校准的对象）。

### pytest

全量（MTASM_BENCH、MTASM_DB=dev/pdb、MTASM_RRNA_HMM）：`527 passed, 6 skipped, 1 xfailed in 816.03s`（新增 test_low_depth_checks_not_silent、test_qc_after_run_and_unstaged）。日志 asmqc_step34/pytest_fix.log。

### 仍未处理（LOW）

- L4 随 M1 消失：不再有回退；缺失的读段文件给 stderr 警告，evidence.qc.reads_source 记录实际使用的文件。
- L1 未改：qc/run.py 不在任何 qc 子阶段的代码闭包里（_read_evidence 的升级逻辑、ext pad、A/B 划分），改这些后 --resume 会复用旧阶段；目前需要 --resume 时手动清 stages/ 或换输出目录。
- L3 未改：声明 unknown 但被读段跨越的序列不给 info。
- L5 未改：`mtasm export` 重新导出不刷新 qc。
