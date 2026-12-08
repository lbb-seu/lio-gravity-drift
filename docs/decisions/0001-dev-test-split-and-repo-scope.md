# 0001 开发集/测试集冻结划分与独立仓库边界

- 状态：已接受
- 日期：2026-12-04
- 部分替代：测试集定义已由 [ADR-0004](./0004-post-blind-data-split.md)（2026-12-08）部分替代

## 背景

1. **防过拟合与方法学严谨性需求**：在 `Highway1` 与 `HighwayTunnel2` 盲测中虽然验证了 VAG 对长距离 4-DoF Z 漂移的抑制效果，但也暴露了 `HighwayTunnel2` 开阔段失控（真实退化）与短序列首帧对齐 `APE` 恶化（首段退化）；未修正评测外参口径下还观察到全序列 `100 m RPE` 升高（后证实为外参伪影与闭环代价的叠加）。若在修复过程中持续用全部 8 条 Odyssey 序列反复调参，将破坏“冻结参数”的实验可信度。
2. **仓库治理需求**：早期实验散落在 `/home/lbb/container_home/lio/work/paper-*` 中，该目录位于通用 LIO 实验平台的 `.gitignore` 忽略范围内，缺乏版本控制；且其中混有数百 MB 的构建产物、轨迹日志与上游 `FAST_LIO/doc`、`direct_lidar_inertial_odometry/.git` 媒体资产。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）称盲测暴露了“全序列 `100 m RPE` 退化”（未修正口径 `Beltway1` RPE `0.577 → 0.632–0.690 m`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，开发集 `Beltway1` 上 `L002–L050` 的 `100 m RPE` 为 `0.353–0.365 m`，不劣于 / 略优于 `C0_base`（`0.380 ± 0.001 m`，如 `L050 − C0_base = −0.022 ± 0.005 m`，3 次重复），`ParkingGarage1` 按独立序列外参修正后 `C0_base` 为 `0.310 m`、`L002–L050` 为 `0.361–0.722 m`（竖直与倾角类指标因真值姿态不一致只报告、不下结论；来源 `outputs/eval_fix/reeval_final_by_config.json`、`reeval_final_summary.csv`）。原全序列 RPE 升高实为外参伪影与闭环代价的叠加，`HighwayTunnel2` 开阔段失控与 `ParkingGarage1` 首段退化为真实退化，本 ADR 的冻结划分决策不变。原因：未修正真值缺失 `ΔR_eval`（`Beltway1` `+0.04/−0.32/+0.23°`、`PG1` `+0.05/−0.32/+0.30°`），引入局部 RPE 伪影。

## 决策

1. **建立独立论文仓库**：在 `/home/lbb/container_home/lio-gravity-drift`（远端 `git@github.com:lbb-seu/lio-gravity-drift.git`，主分支 `main`）按 `lbb-seu/moban` 规范独立管理本论文的源码、配置、脚本、实验汇总与设计文档；完整收录剔除了 `doc/`、`.git/`、`build/`、`devel/`、`Log/`、`PCD/` 的 VAG-FAST-LIO2 与 VAG-DLIO 源码，并通过 `.gitignore` 严格排除大体积运行产物与数据集。
2. **冻结 Odyssey 开发集与测试集**：
   - **开发集（Dev）**：`Beltway1`（1.76 km，含明显长期倾角漂移）与 `ParkingGarage1`（0.60 km，含明显首段退化与首帧 APE 恶化）。
   - **测试集（Held-out Test）**：`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`、`HighwayTunnel2`。
   - 后续所有参数扫描（如 Step 1 的 `lambda` 扫描）、消融分析与机制改动只允许在开发集上迭代；测试集仅在参数与方法完全冻结后用于最终评测。

## 备选方案

1. **直接提交 `/home/lbb/container_home/lio` 并放行 `/work/paper-*`**：未采用。`lio/` 是面向多种开源算法的通用容器实验平台，与单篇论文耦合过重且包含大量无关实验记录。
2. **仅保存补丁文件而不收录完整算法源码**：未采用。完整收录去除大文档后的源码体积仅约 1.1 MB，能确保编译复现与 diff 审查自包含，无需依赖外部仓库 commit 漂移。
3. **继续在全部 8 条 Odyssey 序列上边改边测**：未采用。会令“冻结参数泛化”结论失效，难以通过顶刊/顶会审稿。

## 影响

- **收益**：仓库体积轻量（< 2 MB），代码与文档变更可追溯；实验方法论清晰，避免测试集泄漏。
- **代价与后续工作**：
  - 历史迁入脚本的旧绝对路径已于 2026-12-04 参数化（CLI 参数与环境变量，默认值保持旧路径），并通过回归验证（见 `experiments/step1-lambda-sweep/`）。
  - 新增数据集的定位见 [ADR-0002](./0002-target-venue-and-gates.md)：Boreas-RT 为跨数据集冻结测试，Newer College 仅作“不造成伤害”检验。
