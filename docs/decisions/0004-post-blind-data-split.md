# 0004 IE-v2 盲测后的数据重新划分

- 状态：已接受
- 日期：2026-12-08（追记，划分在 IE-v2 盲测结束后即生效）

## 背景

IE-v2 按 `experiments/blind/prelock/PRELOCK_BLIND.md` 预锁参数，做了一次性盲测，判定为 FAIL（1/6 序列通过，见 `experiments/blind/REPORT.md`）。盲测用掉了 [ADR-0001](./0001-dev-test-split-and-repo-scope.md) 中的大部分测试序列，以及 [ADR-0002](./0002-target-venue-and-gates.md) 中的 Boreas skyway/freeway。之后的失败诊断（IE-v3）必须读取这些序列的真值，它们因此不再是无偏测试数据。

## 决策

1. **转为开发数据**，用于诊断与机理分析：
   - Odyssey：`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`；
   - Boreas：`skyway`（`boreas-2024-12-04-11-45`）、`freeway`（`boreas-2025-07-18-16-24`）；
   - Newer College 盲测序列。
2. **留出数据**仅剩 Odyssey `HighwayTunnel2` 与 Boreas tunnel（`boreas-2024-12-04-14-28`）。方法冻结并预锁之前，任何人和任何 agent 都不得读取、运行或列出它们的内容。
3. **开发数据上的结果只作机理证据**：被反复用来修改结构的序列（见 `experiments/ie-v3/`），其结果不再作为方法有效性的无偏证据。最终结论以留出数据，以及之后新增的未见数据集为准。

## 备选方案

- **继续把盲测序列当测试集**：未采用。诊断已经读取了它们的真值。

## 影响

- 留出数据只剩 2 条，统计力有限。投稿前需要补充未见数据，例如新的 Boreas-RT 序列或其他数据集，具体待确认。
- ADR-0001 第 2 条中的测试集列表、ADR-0002 中 Boreas skyway/freeway 的冻结测试定位，均由本 ADR **部分替代**。
