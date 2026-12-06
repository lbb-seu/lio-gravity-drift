# 实验档案索引

本目录保存各阶段已落盘的文字报告、独立评审与 JSON 汇总指标；单次运行的原始轨迹（`.tum`）、内部状态大日志（`states.csv`）与点云由 `.gitignore` 排除。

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
