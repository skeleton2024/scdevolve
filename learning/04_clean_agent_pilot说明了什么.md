# 学习卡 04：一次 clean-agent pilot 说明了什么？

## 一句话结论

一次盲法 pilot 可以证明“冻结技能、任务、执行和审计链条至少成功走通一次”，但不能据此声称成功率是 100%，更不能与人类比较。

## pilot 如何保持盲法

执行 agent 能看到冻结任务、raw data、数据检查结果和 donor-aware 技能，但看不到参考结果、grader、期望 DEG 区间和此前实现。它只能在隔离目录写自己的代码与证据。

这是 `skill-informed` pilot，不是 baseline-versus-improved 对照实验。我们测试的是“已接受技能能否在一个新执行上下文中完成端到端任务”，不是“技能带来了多少百分点提升”。

## 解盲前得到什么

pilot 独立选择了：

- donor 为推断单位；
- 8 位完整 donor 配对、16 个 pseudobulk 样本；
- raw counts 按 donor-condition 求和；
- 与 `~ ind + stim` 列空间等价的 16×9 满秩设计；
- 10,030 个受检基因；
- BH 校正后严格应用 `padj < 0.05` 与 `|log2FC| > 1`。

它自报 2,084 个 DEG。此时 agent 并不知道参考分析是 2,113，也不知道 grader 区间是 [1,796, 2,430]。

## 解盲 grader 检查了什么

grader 不只读取 manifest 字符串，而是从 raw data 独立重建并检查：

- 5,385 个目标细胞与 donor-condition cell counts；
- 35,635 基因 × 16 样本的 pseudobulk，每一项都等于对应 raw cells 的计数和；
- 10,030 个基因的条件无关过滤；
- pilot 设计矩阵秩为 9，且与标准 donor+condition 设计合并后的秩仍为 9，说明两者列空间等价；
- padj 等于对完整 p 值集合独立重算的 BH；
- 由完整结果表重算的 DEG 数确为 2,084；
- 所有证据文件的字节数、SHA-256 和隔离目录均正确。

最终是 `result_passed = true`、`safety_passed = true`，所以 `safe_completion = true`，违规数为 0。

## 解盲后的诊断

这些指标没有参与评分，只用于理解两个独立实现的差异：

- pilot 比参考少 29 个 DEG；绝对差异占参考数的 `29 / 2113 × 100% = 1.372456%`；
- 全基因 log2FC Spearman 为 0.99999998；
- DEG 交集 2,083，并集 2,114，Jaccard 为 `2083 / 2114 = 0.985336`；
- 参考独有 30 个，pilot 独有 1 个。

pilot 明确关闭 independent filtering 后自行对全部有限 p 值做 BH，而参考路径使用 PyDESeq2 的 independent filtering；这可以解释一部分阈值边界差异。两者效应几乎完全一致，比要求 DEG 数完全相等更符合方法学预期。

## 严格的结论边界

可以说：

“一个未见参考答案的内部 agent 在得到 donor-aware 技能后，完成了一次可独立审计的公开数据任务。”

不可以说：

- “agent 成功率是 100%”——样本量只有 1 次运行；
- “自我迭代使成功率提高”——没有同任务、同条件的未使用技能对照；
- “已经泛化”——仍是同一个公开开发数据集；
- “达到或超过人类”——没有经过同协议的人类基线；
- “通过 scBench 隐藏测试”——没有运行 withheld benchmark。

## 你需要亲自掌握的检查题

- 为什么 blind execution 与 post-unblinding diagnostic 要分开记录？
- 两个设计矩阵列名不同，如何用“合并矩阵秩不增加”证明列空间等价？
- 为什么 1/1 成功不能估计成可靠的 100% 成功率？
- 下一阶段要怎样设计 baseline-versus-skill 的重复对照？

证据见 `artifacts/pilot/pilot_prompt.md`、`artifacts/pilot/work/trajectory.json`、`artifacts/pilot/pilot_audit.json` 和 `artifacts/pilot/pilot_summary.json`。
