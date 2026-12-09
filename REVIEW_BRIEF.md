# mtasm 外部评审简报（给 Gemini 网页版 / 其他评审者）— 2026-12-09

> 请看分支 **integ/beat-himt**（最新集成代码）。main 落后于它。设计文档目录 docs/ 未入库，本文件是自包含摘要。

## 1. 目标与优先级（用户 2026-12-09 定）
mtasm 是 PacBio HiFi 读段的动物线粒体基因组组装器。优先级严格如下：
1. **组装算法正确、成功率高**（高精度：序列与真值一致、拓扑正确、零假阳性）。
2. 算法达标后，才优化内存和线程。算法没达标前不做性能优化。

请评审者主要回答：**组装算法哪里会失败、为什么、怎么改成通用、稳健的算法**。

## 2. 流程（mtasm/pipeline.py 调度，各阶段有缓存和 --resume）
| 阶段 | 代码 | 做什么 |
|---|---|---|
| sample | mtasm/reads/sample.py, fastsample.py | 固定种子随机采样到约 1 Gb（不用前缀：mt 读段在文件中可能成簇） |
| seed | mtasm/reads/seed.py | 对子集跑 syncasm（oatk 的 syncmer DBG）得 unitig，用 diamond blastx 对 mt 蛋白库打分，选 mt 种子（诱饵） |
| recruit | mtasm/reads/recruit.py | minimap2 用诱饵多轮招募 mt 读段 |
| escalate | pipeline.py（_next_limit, clean_complete） | 先跑 core，结果不干净（深度低、repeat_unspanned 等）才把采样量升到 4 Gb 重跑 |
| core | mtasm/sdbg/{syncmer,graph,bridge,thread,spell,linear}.py, walks.py, core/paths.py, core/graphcand.py；备选 asm/flye.py | 自建稀疏 DBG（syncmer）→ 读段桥接 → 走路径 → 候选分子 |
| circ / repeat | core/circ.py, core/repcheck.py, seqov.py, core/itr.py | 判环（首尾重叠 + 读段跨接点）、重复区跨越检查、线状分子末端反向重复（ITR） |
| decide | core/decide.py, core/foreign.py, core/taxon.py, core/genes.py | 每个分子：circle / linear_molecule / partial / redundant / foreign_mt；整体 status = complete / complete_with_partial / partial / foreign_only |
| polish / canon | core/polish.py, core/canon.py | 读段打磨；环旋转到 cox1 起点 |
| export / qc | export/*, qc/* | 输出 fasta/GFA/status.json；可选注释（Mitom）与 asmqc |

“完整”的定义：每个主 mt 分子都端到端解析。环状须有读段跨过接点；线状须两端读段堆积、无跨越端点的读段。**不以基因数作硬阈值**（多环、线状 mt 要能处理）。

## 3. 基准与当前结果（T15 回归，集成分支）
基准：12 个动物 HiFi run（11 种：软体、环节、刺胞、棘皮、海绵），对比 HiMT、oatk、MitoHiFi。

| 组 | 结果 |
|---|---|
| 真实 12 run | 11 complete；Ridgeia ERR13725949 foreign_only（正确：该 run 里没有 Ridgeia mt，高深度环是八放珊瑚污染；HiMT/oatk 把它当结果输出 = 假阳性） |
| Haliclystus ×2（线状 mt，约 891 bp ITR） | complete（新的线状求解器 sdbg/linear.py） |
| **Ridgeia 模拟掺入**（把真值 mt OZ461320 15,567 bp 的模拟读段按 3/5/10/30× 掺进真实读段） | **3× foreign_only；5×、10×、30× 都 partial（30× 原因 repeat_conflict，招募 39 条读段、深度 52×）** ← 当前最大问题，正在查根因 |
| ERR13725951 4 Gb 子集 | partial(broken)，深度 73× 却不成环，也没触发升档 |
| 阴性对照 N1（虱子多染色体 mt） | 被判 foreign_only（错，应输出两条染色体） |
| 阴性对照 N3（水螅线状 mt） | syncasm 段错误（exit -11） |

## 4. 已知的设计取舍与疑点（欢迎挑战）
1. 种子靠 syncasm + diamond 打分，再由 minimap2 招募。低深度目标 + 高深度污染时，弱种子容易被判外源（foreign_only）。
2. 判环依赖首尾重叠窗口；core/circ.py 的 _overlap_aln 有 ±3 bp 窗口容差缺陷（未修）。
3. 重复区：低复杂度 / 串联重复做 hash 屏蔽（repeat_span），repeat_unspanned 时靠升档补采。
4. 外源判定 foreign.py：F1 megablast pident ≥ 80，F2 diamond blastx（≥ 2 个蛋白基因），F3 分类群一致性。
5. 竞品做法：HiMT 用全部读段，k-mer 阈值随深度自适应，深度归一到 15–50× 后交给 Flye；oatk 用 syncasm + HMM 选路径，-c 需要调。

## 5. 想请评审者回答的问题
1. 以 30× 单环模拟掺入为例：用 syncmer 稀疏 DBG + 读段桥接自建核心，相对“招募读段后直接交给 Flye / hifiasm 再判环”，哪种在准确率上更稳？有没有应该加的 fallback 链（自建图失败 → Flye → 共识）？
2. 种子 / 招募：在“目标 mt 低深度、污染 mt 高深度、核基因组 NUMT”同时存在时，怎样招募和判分最稳健、最通用？
3. 判环与重复：怎样用读段证据（跨接点读段数、重复拷贝数）做判环，才能不依赖窗口容差？
4. 测试设计：除了模拟掺入和阴性对照，怎样构建更大、更有代表性的动物 HiFi 基准（多环、线状、高 AT、长重复）？
5. 代码层面：pipeline.py（948 行）、sdbg/graph.py、core/paths.py 里有没有明显的逻辑漏洞？

## 6. 怎么跑测试
```bash
python -m pytest -q tests          # 需 MTASM_DB / MTASM_RRNA_HMM；真实数据测试需 MTASM_BENCH
python -m mtasm reads -i reads.fq.gz -o out -t 32 --gencode 5 --taxon Annelida
```
