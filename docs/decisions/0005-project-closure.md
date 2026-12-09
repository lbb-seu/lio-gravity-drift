# 0005 项目收尾与研究结论汇总

- 状态：已接受
- 日期：2026-12-09

## 背景

`lio-gravity-drift` 围绕多公里级无回环驾驶中激光惯性里程计（LIO）的长期倾角与高程漂移开展了基线复现、机理实证、评测外参标定与多条方法路线原型验证。经综合评估现有方法在盲测与开发集上的表现后，项目决定收尾：停止重力补偿与显式地图倾角管理这条研究线，将可纳入版本控制的代码、文档与实验产出推送至远端 `origin` 归档，并清理宿主机 `9950x` 上的大体积构建目录、工作树与中间产物。

## 决策

1. **停止研究线**：自 2026-12-09 起，重力补偿（VAG、外挂观测器、IESKF 倾角扩展）及显式地图倾角管理（[地图规范漂移设计 §7](../design/map-gauge-drift.md)）全部停止，不再开展后续实验或算法开发。
2. **最终结论归档**（全部数字提炼自 `docs/guide/overview.md`、`experiments/blind/REPORT.md`、`experiments/ie-v3/README.md` 与 `experiments/baselines-liosam/`）：
   - **倾角与高程漂移普遍存在且跨框架复现**：Odyssey 8 条序列（`0.60 ~ 19.46 km`）上，FAST-LIO2、DLIO、KISS-ICP 均出现严重 4-DoF 高程漂移（如 `Highway1` `381.7 m`、`HighwayTunnel2` `924.3 m`），`Beltway1` 使用导航级 RLG（`refsys`）仍漂移 `8.15 m`；严格 6 轴开环 LIO-SAM（关闭回环、不使用设备姿态）同样漂移，在 `Highway1` 上 Z RMSE `93.4 m`、最大倾角漂移 `7.11°`（`Beltway1` `6.64 m` / `2.32°`、`InnerCity1` `8.89 m` / `3.17°`），说明仅把滤波框架换成因子图平滑不能消除倾角漂移。漂移机理（地图规范棘轮）只在 FAST-LIO2 上做过实证，未在 LIO-SAM 上验证。
   - **FAST-LIO2 漂移机理实证**：逐项消融（`experiments/step1-lambda-sweep/`）证实仅调整零偏游走、锁 `g`、`ba_max_norm` 三项合计仅贡献约 1% 的 Z 改善（`Beltway1` `7.12 → 7.04 m`）；原版重力状态无过程噪声导致协方差严重过度自信（`σ_g` 坍缩至 `0.0019°`–`0.011°`，在线估计误差约 `1.70°`，NEES 约 `2.3×10⁴` 至 `7×10⁵`）。E2/E3 表明帧内空间共模（`γ_N = 5.2 / 11.1`）与约 `2.6–3.7 s` 时间累积共同造成百倍级时空信息高估（`Γ_exact = 112 / 375`），利用在线年龄核 `w_k(a)` 的地图棘轮递推无需拟合参数即可在 `Beltway1` 上复现倾角漂移（相关 `0.99`，弹道项主导），但常值参数闭式预测律不成立。
   - **VAG 闭环路线（`VAG-final`）**：通过匹配核与动态起步延迟初始化在开发集通过全部预注册门限，测试集上避免失控并将 `HighwayTunnel2` 4-DoF Z 从 `937.4 m` 降至 `6.24 m`、`Boreas tunnel` 从 `6.20 m` 降至 `1.61 m`；但因使用滤波器后验差分速度构造观测形成延迟闭环，在几何退化段会产生自激共振，导致 `Boreas tunnel` 水平 XY（`1.62 m`，`1.28×`）与 100 m RPE（`0.323 m`，`1.69×`）相对 `C0` 恶化。
   - **IE-v2 盲测失败与 IE-v3 停车双环诊断**：`IE-v2` 在开发集全部通过，但按预锁参数盲测（`experiments/blind/REPORT.md`）总判定为 **FAIL（1/6 序列通过）**：仅 `Highway1` 通过（Z `394.8256 → 2.5977 m`），`Boreas_freeway`（tilt `1.2660°`）、`Boreas_skyway`（tilt `1.3587°`）、`CountryRoad1`（XY `16.7627 m`，`1.2566×`）、`ForestRoad1`（100 m RPE `0.6908 m`，`1.1438×`）与 `InnerCity1`（100 m RPE `0.4963 m`，`1.3457×`）未过门限。`experiments/ie-v3/` 查明 `InnerCity1` 停车共模倾角漂移（`1.7°`）由"环 1：协方差杠杆（`reg` 从 `−0.96` 升至 `+24`）"与"环 2：写入系与匹配系不一致（余弦 `+0.989`）"叠加造成，账本闭合误差 `0.0009%`；修法 `C2 / F1 / F2 / F4a / F4b` 及不含 LiDAR 的地图管理原型 `ATMM`（虽消除了停车漂移，但 `Highway1` 100 m RPE `2.25 m`、`CountryRoad1` Z `5.0 m`、`Boreas skyway` Z `93 m` / 倾角 `3.4°`）均被排除或判为负结果。
   - **外挂观测器与入图解耦原型**：E4 窗口重力观测核单窗精度约 `0.039° / 0.047°` 且满足规范不变性，但随机游走滤波层失效；E5 证实入图钩子可在神谕下将真实地图倾角压至 `0.106°`，但 MAP 融合被信赖域截断；无神谕的 `M-lite`（开发集 **FAIL**，选中 `L0 = None`）与外挂 8 维 CTF 原型（`Beltway1` Z `8.494 m`、`b_g` 发散）均未成立。
3. **各功能分支、对应实验与结论对照**：

| 分支 | 对应实验 / 改动 | 核心结论 |
| --- | --- | --- |
| `main` | 基线、E1–E5 机理、`VAG-final`、`experiments/blind/`、文档基线 | 保留完整主线历史、报告及可归档的 `outputs/` 产物 |
| `vs2` | `experiments/vag-stable/`（VS 阶段 VAG 工作区改动） | 与 `main` 上冻结的 `VAG-final` 对应，开发集通过，测试集隧道段闭环 XY/RPE 恶化 |
| `c0-predict-fix` | `outputs/ie2/`（IE2-D） | 修正 `esekfom.hpp` `1/2` 整数除法，证实对原版 `C0` 无影响 |
| `e5-insertion-hook` | `experiments/e5-insertion-hook/` | 入图钩子神谕下可拉平地图（`0.106°`），但 MAP 融合与信赖域截断失效 |
| `mlite` | `experiments/mlite/` | 外挂观测器 + 入图修正开发集预注册 **FAIL**（`ML_L100` Z `5.418 m`），不进测试集 |
| `tr-proto` | `experiments/tr-prototype/`、`outputs/tr/` | 外挂 8 维 CTF 失败原型（Beltway1 Z `8.494 m`，`b_g` 发散约 `25–80 °/h`），仅归档 |
| `ieskf-redesign` | `experiments/ieskf-redesign/`、`outputs/ie/`、`outputs/ie2/` | 早期 IE / IE2 原型均判 **FAIL**（NEES / PG1 RPE 未通过，IE 原型不成立） |
| `ie3-simple` | `experiments/ieskf-redesign/`、`outputs/ie3s/` | IE3S 简化版 IESKF 判 **FAIL**（`G1_tilt`、`G2_NEES`、`G4_RPE_t5` 未过） |
| `ie-v2` | `experiments/blind/`、`outputs/ie_v2/` | 25 维 IE-v2 开发集 **PASS**，但盲测 **FAIL**（仅 `Highway1` 1/6 通过） |
| `ie-v3` | `experiments/ie-v3/`、`outputs/ie_v3/` | 查明 `InnerCity1` 停车双环漂移；`C2/F1/F2/F4a/F4b` 排除，`ATMM` 判为负结果 |

4. **`outputs/` 处理规则**：
   - **纳入 git 跟踪**（`git add -f` 按原路径提交至 `main`，保持报告引用路径有效）：扩展名为 `md json yaml yml txt png pdf py sh cpp hpp h diff sha256 cmake tum` 且单文件 `≤ 5 MB`（`.tum` 放宽至 `≤ 50 MB`）的文件，排除所有 `*/data/*` 数据集派生副本、可执行与二进制文件，共 `8339` 个文件、约 `401.93 MiB`。
   - **本地删除**：`outputs/` 中其余被 `.gitignore` 忽略的文件（`csv`、`log`、`pcd`、`bag`、二进制可执行文件、`*/data/*` 派生副本及超限文件等）以及清理后的空目录。
5. **本地工作树与构建目录清理及重建方式**：
   - 全部本地工作树（`wt_*`，含容器内登记的 `wt_tr`）、根目录全部 `ws` / `ws_*` 构建目录、`third_party/` 以及 `__pycache__/` 等大体积可重建或忽略产物已在本地删除；保留 `node_modules/` 与 `docs/.vitepress/dist/` 以维持本地文档站构建。
   - 全部本地分支与 `origin` 完全同步后方才执行本地删除，且未删除任何本地或远端分支。
   - 若未来需从分支重建开发环境，按 [环境与启动](../development/getting-started.md) 执行 `git worktree add wt_x <branch>` 并新建 `ws_*` 进行 catkin 构建（LIO-SAM 需另行重建 `third_party/` 并应用 `experiments/baselines-liosam/liosam_6axis.patch`）。

## 备选方案

- **在未归档 `outputs/` 关键指标的情况下直接清理**：未采用，否则各报告引用的 `.json`、`.png` 与 `.tum` 将随本地删除失效。
- **保留全部本地 `ws_*` 与 `csv`/`log` 原始日志**：未采用，本地中间产物占约 18 GB 以上且可由代码与数据重建，不符合收尾清理原则。

## 影响

- [项目概览](../guide/overview.md) 与 [地图规范漂移设计 §7](../design/map-gauge-drift.md) 状态同步更新为已收尾 / 已停止。
- 历史尚未证实的假设、未执行待确认事项与未来方向不再推进，作为档案留存供后续参考。
