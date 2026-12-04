# 项目开发约定

## 开发前

- 先阅读 `docs/guide/overview.md` 和与当前任务有关的设计、接口及开发文档。
- 行为、接口、架构、参数或使用方式发生变化时，阅读并遵循 `.agents/skills/sync-project-design-docs/SKILL.md`。
- 生成提交信息、提交或合并时，阅读并遵循 `.agents/skills/git-workflow-cn/SKILL.md`。
- 未确认的业务事实、算法假设和验收指标标为“待确认”或“待验证”，不得将推测写成已证实结论。

## 实验与研究红线

- **开发集/测试集冻结（ADR-0001）**：参数扫描、诊断和方案迭代只在开发集（`Beltway1`、`ParkingGarage1`）进行；其余 6 条 Odyssey 序列（`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`、`HighwayTunnel2`）仅用于冻结参数后的最终测试。
- **诚实汇报正反结果**：所有评测同时报告正面与负面指标（`4-DoF Z`、首帧对齐 `APE`、`100 m RPE`、倾角及内部状态），不得隐瞒退化项。
- **内存与进程安全**：在 `9950x`（30 GiB 内存，共享宿主机）上严禁并行启动多个重型 LIO 任务；运行前确认 `MemAvailable >= 4096 MiB`，结束后确认无残留 `fastlio_mapping`、`dlio_odom_node` 或 `roscore` 进程。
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
