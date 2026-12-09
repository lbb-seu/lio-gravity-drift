# 实验档案索引

本目录保存各阶段已落盘的文字报告、独立评审与 JSON 汇总指标；单次运行的原始轨迹（`.tum`）、内部状态大日志（`states.csv`）与点云由 `.gitignore` 排除。

## 结论总表

| 实验 | 结论（一行） | 分支 | 报告 |
| --- | --- | --- | --- |
| Odyssey 基线 | FAST-LIO2 / DLIO / KISS-ICP 长距离均现严重 4-DoF Z 漂移（Highway1 381.7 m，HighwayTunnel2 924.3 m），RLG 亦漂移 8.15 m | `main` | [REPORT.md](./odyssey-baselines/REPORT.md) |
| VAG 在线原型 | 引入速度补偿重力锚定大幅降低 Z，但暴露 100 m RPE 与 VAG-DLIO 问题（后以 `ASSESSMENT_20261204.md` 为准） | `main` | [REPORT.md](./vag-online/REPORT.md) |
| Step 1 消融与 λ 扫描 | 调小游走 / 锁 g / 限零偏仅贡献约 1%，99% 改善来自重力因子；final 外参下 Beltway1 `L002–L050` RPE 不劣于基线 | `main` | [REPORT.md](./step1-lambda-sweep/REPORT.md) |
| Highway 盲测（旧版 VAG） | `Highway1` Z `381.7 → 2.64 m`，`HighwayTunnel2` Z `924.3 → 5.95 m`，但残留水平与航向误差 | `main` | [REPORT.md](./highway-blind/REPORT.md) |
| RKO-LIO 冒烟与机理 | 体加速度 KF 吸收 91.5% 低频倾角误差，约束几乎无效；冻结 KF 后 PG1 坡道 RPE 恶化约 2.2 倍 | `main` | [rko-mechanism/REPORT.md](./rko-mechanism/REPORT.md) |
| 分段误差分析 | 基于单次旧结果识别路段/运动相关误差，作为后续 E1–E5 诊断线索 | `main` | [REPORT.md](./segment-analysis/REPORT.md) |
| 真值俯仰偏差（T1） | 零里程计证实 Odyssey 真值与 Ouster 存在约 `0.30–0.40°` 刚性俯仰残差 | `main` | [REPORT.md](./gt-pitch-offset/REPORT.md) |
| 评测外参标定（Plan B） | 零里程计手眼 + Rig 标定并冻结 `--gt-cal odyssey`（`Beltway1`、`PG1` 过资格门） | `main` | [README.md](./eval-calibration/README.md) |
| Boreas-RT 适配与冒烟 | 完成三序列下载校验与 tunnel 冒烟：三基线 2 km Z 终点 −12 ~ −21 m，VAG Z 降但 XY 变差 | `main` | [REPORT.md](./boreas-adapter/REPORT.md) |
| VAG XY 退化机理 | 后验差分速度闭环导致 2.1 Hz 振铃与开阔段失控，航向误差主导水平 XY 损失；确认原版 `σ_g` 坍缩 | `main` | [REPORT.md](./vag-xy-degradation/REPORT.md) |
| E1 / E1-roll / E1-v2 | 纯延迟实验证实 2.1 Hz 振铃为后验速度闭环延迟共振，并查明 2.2 Hz 刚体杠杆臂开环漏入 | `main` | [e1-v2/REPORT.md](./e1-v2/REPORT.md) |
| E2 帧内共模 | 推翻百倍单帧假设，确立全帧共模 × 2.6–3.7 s 时间累积（百倍级时空高估）；发现 PG1 真值慢变误差 | `main` | [REPORT.md](./e2-common-mode/REPORT.md) |
| E3 漂移律 | 地图棘轮递推复现倾角漂移（相关 0.99，弹道项主导），但常值闭式预测律被证伪 | `main` | [REPORT.md](./e3-drift-law/REPORT.md) |
| E4 规范观测器 | 窗口观测核精度约 `0.039° / 0.047°` 且规范不变，但随机游走滤波层失效，总判 **FAIL** | `main` | [REPORT.md](./e4-gauge-observer/REPORT.md) |
| E5 入图解耦钩子 | 神谕下可将地图倾角压至 `0.106°` 且无局部精度代价，但 MAP 融合与信赖域截断失效 | `e5-insertion-hook` | [REPORT.md](./e5-insertion-hook/REPORT.md) |
| VAG 稳定化（VS-1~4） | 匹配核 + 动态起步延迟初始化 + `α=0.05` + `W=7` 通过开发集全部门限，定型 `VAG-final` | `main`、`vs2` | [REPORT.md](./vag-stable/REPORT.md) |
| VAG-final 测试集评测 | HT2 Z 降至 `6.24 m`、Boreas tunnel Z 降至 `1.61 m` 均不失控，但隧道段 XY `1.28×` / RPE `1.69×` 恶化 | `main` | [REPORT.md](./vag-final-test/REPORT.md) |
| M-lite 原型 | 保留入图钩子与窗口核的无神谕原型，开发集 **FAIL**（`ML_L100` Z `5.418 m`），不进测试集 | `mlite` | [REPORT.md](./mlite/REPORT.md) |
| 8 维 CTF 原型 | 外挂 8 维一致性倾角滤波器失败原型（Beltway1 Z `8.494 m`，`b_g` 发散 `25–80 °/h`），仅归档 | `tr-proto` | [PRELOCK_TR.md](./tr-prototype/prelock/PRELOCK_TR.md) |
| IE / IE2 / IE3S 重设计 | 地图倾角 `Θ` 进 IESKF 的早期与简化原型，均在开发集判 **FAIL**（NEES / PG1 RPE 未通过） | `ieskf-redesign`、`ie3-simple`、`c0-predict-fix` | [ieskf-redesign/](./ieskf-redesign/) |
| IE-v2 盲测 | 开发集全过，但盲测 **FAIL（1/6）**：仅 Highway1 通过，Boreas 倾角与多序列 RPE/XY 未过 | `ie-v2` | [blind/REPORT.md](./blind/REPORT.md) |
| IE-v3 诊断与 ATMM | 查明 InnerCity1 停车双环漂移（账本误差 0.0009%）；C2/F1/F2/F4a/F4b 排除，ATMM 判负结果 | `ie-v3` | [ie-v3/README.md](./ie-v3/README.md) |
| LIO-SAM 6 轴开环基线 | 因子图平滑同样漂移（Highway1 Z `93.4 m` / 倾角 `7.11°`），证伪仅换估计框架即可消漂移 | `main` | [README.md](./baselines-liosam/README.md) |

## 档案列表

- `ASSESSMENT_20261204.md`：2026-12-04 独立评审记录，系统梳理了当前成果、暴露的 `100 m RPE` 退化缺陷、待验证假设以及 Step 0 / Step 1 / Step 2 下一步计划。**后续实验方法论以本文件与 `docs/decisions/0001-dev-test-split-and-repo-scope.md` 为准。**
- `gate0/`：早期 Campus 审计与 Bunker 实车 Gate-0 消融基线记录（实车异常案例）。
- `odyssey-baselines/`：Odyssey 6 条基础序列的 FAST-LIO2 / DLIO / KISS-ICP 基线报告与 `ALL_SUMMARY.json`。
- `vag-online/`：VAG-FAST-LIO2 与 VAG-DLIO 在线闭环原型阶段报告与汇总 JSON（注：`REPORT_TRO.md` 为历史阶段快照，保留原始数据，其中部分未验证推断已在 `ASSESSMENT_20261204.md` 中修正）。
- `highway-blind/`：冻结参数在 `Highway1`（12.05 km）与 `HighwayTunnel2`（19.46 km）上的盲测报告与官方口径指标汇总 `official_metrics_ours.json`。
- `rko-smoke/`：RKO-LIO `v0.4.3` 在 Odyssey 开发集（`ParkingGarage1`、`Beltway1`）的离线安装、适配与冒烟测试报告（Step 2 准备）。
- `step1-lambda-sweep/`：开发集 10 组配置 × 3 次重复的逐项消融与 λ 扫描（`REPORT.md`、`summary.json`、`figures/`）。注意其 `Tilt RMS/End` 列为 `tilt_abs`，需与 `tilt_drift` 一并解读。
- `rko-mechanism/`：RKO-LIO 体加速度 KF 吸收低频倾角误差的机理检验（9 组参数 × 2 序列）。其中 `E` 组“Z 降 61.9%”为未调平自身世界系口径，统一 `t0` 调平口径下为 −23.1%。
- `segment-analysis/`：50/100/200 m 分段误差与运动特征相关性分析（基于单次旧结果，结论待在 Step 1 重复样本上复核）。

- `gt-pitch-offset/`：零里程计核查 Odyssey 真值与 Ouster 系的刚性俯仰偏差（开发集，关卡 0 · T1）。结论：约 `0.30–0.40°` 外参俯仰残差，`segment-analysis` 中的 `+0.35°` 航迹俯仰偏置由此得到独立证实。

- `boreas-adapter/`：Boreas-RT 视图适配、Stage 0 检查与 tunnel 四算法冒烟（关卡 0 · T2，冻结参数，不调参）。

- `vag-xy-degradation/`：VAG 让水平 XY 变差的机理诊断（关卡 0 第 4 项，只读诊断）。根因是后验差分速度闭环：开发集上表现为 2.1 Hz 振铃，开阔路段失控，留下永久航向误差。另附原版 FAST-LIO2 地图系重力过度自信（NEES 约 2.3×10⁴）的证据。`reviews/` 下照存 Gemini 4 Neon 的四轮评审原文及任务说明（其中数字未经复算的部分均待验证）。

- `mlite/`：M-lite（开机调平 + 观测器 + 入图修正）开发集预注册评测（`prelock/PRELOCK_MLITE.md`、`REPORT.md`）。结论：**FAIL**，`L0 ∈ {100, 300}` 均未通过 M1/M2（且收益主要来自开机调平），不进入测试集。

- `vag-stable/`：VAG 稳定化迭代与预注册确认（VS-1 至 VS-4、VS-B/L/M、VS-2D/2E；`prelock/PRELOCK_VS*.md`、`REPORT.md`）。通过匹配核（`vag/matched_kernel: true`）、动态起步延迟初始化（`vag/init_from_meas: true, init_meas_T: 5.0`）、`α=0.05` 与 `W=7`（`vag/vel_window: 7`），在开发集同构建同批验证全部门限 **PASS**，定型为 `VAG-final`。
- `vag-final-test/`：VAG-final 冻结后的测试集一次性评测（HighwayTunnel2、Boreas-RT tunnel）与只读诊断。结论：**稳定且有效**（不失控；Z 降至 C0 的 0.7% / 26%）；Boreas 隧道的 XY（1.28×）与 RPE（1.69×）退化，根因是几何退化段的后验速度闭环。

## 已知勘误（2026-12-05）

- `ParkingGarage1` 初始重力偏角精确值为 2.44°（`step1-lambda-sweep` §7.1 的 2.37° 偏小）。
- `odyssey-baselines` 中 “FAST-LIO2 (refsys RLG)” 行的速度补偿重积分指标实际读取的是 `m300`（`eval_odyssey.py` 硬编码，待修复）。
- `vag-online/REPORT_TRO.md` 为历史快照，未完整呈现 `100 m RPE` 退化与 VAG-DLIO 的失败案例，引用前以 `ASSESSMENT_20261204.md` 与 `docs/guide/overview.md` 为准。
