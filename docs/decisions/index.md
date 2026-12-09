# 设计决策记录

难以从代码理解、影响多个模块或以后替换成本较高的选择，在本目录记录为 ADR（Architecture Decision Record）。

## 已有决策

- [ADR-0001：开发集/测试集冻结划分与独立仓库边界](./0001-dev-test-split-and-repo-scope.md)（已接受，2026-12-04）
- [ADR-0002：投稿目标关卡制与第二数据集 Boreas-RT](./0002-target-venue-and-gates.md)（已接受，2026-12-05）
- [ADR-0003：方法主线改为通用规范不变观测器 + 入图解耦](./0003-generic-map-insertion-decoupling.md)（提议，2026-12-05，待开发集 E1–E5）
- [ADR-0004：IE-v2 盲测后的数据重新划分](./0004-post-blind-data-split.md)（已接受，2026-12-08；部分替代 ADR-0001、ADR-0002 的测试集定义）
- [ADR-0005：项目收尾与研究结论汇总](./0005-project-closure.md)（已接受，2026-12-09）

## 文件命名

使用 `NNNN-short-title.md`，例如 `0001-select-storage.md`。

## ADR 模板

```markdown
# NNNN 决策标题

- 状态：提议 / 已接受 / 已废弃 / 已替代
- 日期：YYYY-MM-DD

## 背景

说明问题、约束和必须做出决定的原因。

## 决策

说明选择及其适用边界。

## 备选方案

列出认真考虑过的主要方案及未采用原因。

## 影响

记录收益、代价、风险和后续工作。
```

新决策推翻已接受的 ADR 时，新增替代记录，把旧记录标为“已替代”，并建立相互引用，不直接抹去决策历史。
