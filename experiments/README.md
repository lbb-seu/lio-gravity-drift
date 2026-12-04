# 实验档案索引

本目录保存各阶段已落盘的文字报告、独立评审与 JSON 汇总指标；单次运行的原始轨迹（`.tum`）、内部状态大日志（`states.csv`）与点云由 `.gitignore` 排除。

## 档案列表

- `ASSESSMENT_20261204.md`：2026-12-04 独立评审记录，系统梳理了当前成果、暴露的 `100 m RPE` 退化缺陷、待验证假设以及 Step 0 / Step 1 / Step 2 下一步计划。**后续实验方法论以本文件与 `docs/decisions/0001-dev-test-split-and-repo-scope.md` 为准。**
- `gate0/`：早期 Campus 审计与 Bunker 实车 Gate-0 消融基线记录（实车异常案例）。
- `odyssey-baselines/`：Odyssey 6 条基础序列的 FAST-LIO2 / DLIO / KISS-ICP 基线报告与 `ALL_SUMMARY.json`。
- `vag-online/`：VAG-FAST-LIO2 与 VAG-DLIO 在线闭环原型阶段报告与汇总 JSON（注：`REPORT_TRO.md` 为历史阶段快照，保留原始数据，其中部分未验证推断已在 `ASSESSMENT_20261204.md` 中修正）。
- `highway-blind/`：冻结参数在 `Highway1`（12.05 km）与 `HighwayTunnel2`（19.46 km）上的盲测报告与官方口径指标汇总 `official_metrics_ours.json`。
