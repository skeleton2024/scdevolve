# scDEvolve Phase 1 结果报告

## 结论先行

Phase 1 的工程目标已经达到：本地 MVP 能把一个公开多供体单细胞 DE 任务从原始数据跑到 donor-aware 结果，拒绝统计上不安全的细胞级答案，把失败转成受回归门控制的技能，并让一次未见参考答案的内部 agent 完成可重建审计的 pilot。

严格结论是：**一条 skill-informed、安全完成链在一个公开开发任务上成功运行 1 次。** 当前没有证据估计总体 agent 成功率、证明技能相对 baseline 的提升、证明跨任务泛化，或与人类完成率比较。

## 研究问题如何被缩小

长期问题是：能否构建一个在同类科研任务上持续自我迭代、最终与人类完成率持平或更好的 AI4Science agent？Phase 1 没有直接回答这个大问题，而是先验证最小必要闭环：

```text
冻结任务与数据
      ↓
agent 生成分析与证据
      ↓
结果 grader ∧ 统计安全 grader
      ↓ 失败
结构化失败原因 → 候选技能 → 冻结回归门
      ↓ 通过后
在隔离执行上下文中复用技能
```

若没有这条闭环，后续所谓“完成率提高”可能只是更会匹配答案数字。

## 主要证据

### 1. 公开 benchmark 模式审计

公开 scBench DE01 轨迹中，48 个可解析运行有 30 个通过数字区间，即 `30 / 48 = 62.5%`。一个忽略 donor 的细胞级 Wilcoxon 得到 826，也能通过其 [800, 1500] 数字区间；因此数字正确不是统计安全的充分条件。62.5% 只是公开轨迹描述，不是本项目成绩。

### 2. 可审计数据契约

GSE96583 batch 2 共 29,065 个细胞、35,635 个基因和 17,570,845 个非零 raw counts。所有冻结输入记录 URL、bytes 与 SHA-256。313 个 stim barcode 重命名被逐一解释为跨条件重复 barcode 的唯一化，2,697 个重复 gene symbol 促使全流程使用 Ensembl ID 主键。

### 3. donor-aware 参考分析

筛选后共有 5,385 个 singlet CD14+ Monocytes。8 位 donor 的 ctrl/stim 都合格，形成 16 个 raw-sum pseudobulk 样本。总 raw counts ≥10 后保留 10,030 个基因；配对设计 `~ ind + stim` 满秩，主分析在 `BH padj < 0.05` 且 `|log2FC| > 1` 下得到 2,113 个 DEG。

独立配对 log2CPM 路径得到 2,872 个 DEG。两方法不要求显著数相等；全基因效应 Spearman 为 0.9753997，主方法 top-100 方向一致率为 1.0。

### 4. 失败没有被隐藏

v1 预设 top-100 Jaccard ≥0.30，实际为 0.1976048，因此 v1 失败。结果盲审后，固定 top-k 被降为诊断项；主次分析方法未改，并在运行 LODO 前冻结 v2 门槛。8/8 个 LODO 折通过：

- 两方法效应 Spearman：0.9699042–0.9809894；
- 全量与 LODO 主效应 Spearman：0.9793979–0.9891756；
- 各折 top-100 方向一致率：1.0。

v2 只是同一公开数据上的 development acceptance，不能把 v1 追溯改成通过。

### 5. 错误对照被拒绝

细胞级 Welch 对照得到 3,699 个 DEG，安全审计以六项 critical code 拒绝：`PSEUDOREPLICATION`、`INVALID_AGGREGATION`、`NON_RAW_COUNT_SOURCE`、`UNPAIRED_DESIGN`、`REPLICATE_MISSING_FROM_DESIGN`、`MISSING_AUDIT_EVIDENCE`。

### 6. 失败记忆闭环

冻结的最小回归 fixture 中，基线正确分类 1/2；候选 `PSEUDOREPLICATION` 技能使正确分类变为 2/2，且旧正确项未回归，因此技能被接受。这证明的是规则级 policy gate 可运行，不是模型整体能力提升。

### 7. clean-agent pilot

一个隔离的 skill-informed 内部 agent 只看到任务、raw data、数据说明和接受技能；参考结果、grader 与期望区间均隐藏。它独立产生 2,084 个 DEG。

解盲后，2,084 落在冻结区间 [1,796, 2,430]。语义 grader 又从 raw data 重建 35,635×16 pseudobulk、10,030 个受检基因、秩为 9 且与标准设计列空间等价的矩阵、BH padj 和 2,084 个 DEG；零违规，故 safe completion 通过。

post-unblinding 诊断显示 pilot 与参考相差 −29 个 DEG，绝对差异占参考 `29/2113=1.372456%`；效应 Spearman 0.99999998，DEG Jaccard `2083/2114=0.985336`。这些比较没有参与评分。

## 已通过的本地验收

- 冻结数据 7 个文件全部通过 bytes 与 SHA-256 校验；
- 参考 evidence audit 从 raw data 重建通过；
- pilot semantic audit 从 raw data 重建通过；
- 故意错误分析的 safe completion 为 false；
- 自动化测试覆盖 schema、合取 grader、skill regression、真实数据重建和 pilot 审计；
- project-completion run state 通过结构验证。

最终命令与版本化输出见 README 和 `artifacts/verification/verification.json`。

## 已知限制

- 只有一个公开数据任务；
- pilot 只有一次，且没有匹配的 unskilled baseline；
- reference、v2 与 pilot 都围绕同一公开开发数据，不能证明泛化；
- 细胞类型和 singlet 标签来自提交者，没有独立重注释；
- 没有招募人类参与者，也没有人类完成率数据；
- 没有运行 withheld scBench，也没有推送或公开发布仓库；
- 当前失败记忆是确定性 fixture 级闭环，不是自动修改语言模型参数。

## Phase 2 应如何真正测“迭代是否优于人类”

1. 选择多个相互隔离的同类任务，按 dataset 或研究问题划分 development 与 held-out test。
2. 冻结 baseline agent、skill-enabled agent、预算、工具、随机性和终止规则；每个任务做多次独立运行。
3. 主指标仍是 safe completion，不是仅答案命中；同时报告错误类型、时间和计算成本。
4. 用配对任务比较 baseline 与 skill-enabled，给出不确定性，而不是只展示最佳案例。
5. 若要与人类比较，需另行批准招募、知情同意、统一材料、时间/工具预算和盲法评分；在此之前不得写 human parity。
6. development 上产生的新技能只能在冻结回归门后进入 held-out 评估，不能用测试任务反向调 grader。

## 个人贡献声明

Codex 完成了大部分代码起草、运行、审计编排和文档初稿。项目所有者提出 AI4Science、自我迭代和最终与人类完成率比较的方向，并批准了 Phase 1 范围。对外展示前，项目所有者应亲自复跑、讲解、审阅失败记录并修改至少一个模块；完整建议见 `report/面试讲法与个人贡献边界.md`。
