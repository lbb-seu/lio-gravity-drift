# 项目开发约定

## 开发前

- 先阅读 `docs/guide/overview.md` 和与当前任务有关的设计、接口及开发文档。
- 行为、接口、架构、参数或使用方式发生变化时，阅读并遵循 `.agents/skills/sync-project-design-docs/SKILL.md`。
- 生成提交信息、提交或合并时，阅读并遵循 `.agents/skills/git-workflow-cn/SKILL.md`。
- 未确认的业务事实、算法假设和验收指标标为“待确认”或“待验证”，不得将推测写成已证实结论。

## 实验与研究红线

- **开发集/测试集冻结（ADR-0001）**：参数扫描、诊断和方案迭代只在开发集（`Beltway1`、`ParkingGarage1`）进行；其余 6 条 Odyssey 序列（`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`、`HighwayTunnel2`）仅用于冻结参数后的最终测试。
- **诚实汇报正反结果**：所有评测同时报告正面与负面指标（`4-DoF Z`、首帧对齐 `APE`、`100 m RPE`、倾角及内部状态），不得隐瞒退化项。
- **内存与进程安全**：允许在 `9950x`（30 GiB 内存，共享宿主机）上并行运行多个 LIO 任务，单任务实时回放（`--rate 1.5`）实测并行上限 `P = 4`（`ParkingGarage1` 4 路实测：`eff_rate = 1.50x`、零丢帧、峰值 RSS `366–391 MiB`/进程、`MemAvailable` 最低 `21.2 GiB`、Z RMSE 最大偏差 `1.3 cm`）；每次启动前必须通过全局闸门 `scripts/common/slot.sh`（`MemAvailable >= 6144 MiB` 即 6 GiB，且全机 LIO 进程数低于上限），使用独立 ROS 端口与输出目录；结束后确认无本任务残留的 `fastlio_mapping`、`dlio_odom_node`、`roscore`、`rosmaster` 等进程。实时回放结果需检查 `eff_rate` 与覆盖率，确认未因 CPU 争用丢帧。
- **不污染上游平台目录**：本仓库独立于 `/home/lbb/container_home/lio`，不得修改或覆盖 `/home/lbb/container_home/lio` 中的原有平台文件。

## 开发中

- 代码、相关设计文档和必要的启动入口在同一项工作中同步完成。
- 长期有效且跨模块的技术选择记录为 ADR；普通小改动不必创建 ADR。
- 新增独立运行的核心服务时，同步更新 `start.sh` 和开发指南，文档站固定为第 `1` 项。
- 保留现有研究资料和历史阶段报告，不为接入本流程而篡改历史实验记录。

## 完成前

- 执行 `npm run docs:build`、`bash -n start.sh` 和 `git diff --check`。
- 同时运行与本次代码改动相关的构建或评测检查；文档构建不代替业务测试。
- 报告修改内容、验证结果和未验证项及原因。纯内部重构不必制造无意义的文档修改。
- 未经用户明确要求，不执行提交、推送、远程仓库创建或分支创建。

完整使用流程见 `docs/development/workflow.md`。
