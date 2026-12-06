# 离线分段误差分析报告（开发集：Beltway1 & ParkingGarage1）

> **日期**：2026-12-04
> **数据范围**：严格遵守 ADR-0001，仅使用开发集 `Beltway1` 与 `ParkingGarage1` 的历史只读结果，未访问其余 6 条测试序列，未运行任何在线 LIO。
> **样本说明**：以下旧平台结果为每配置单次跑测（`n_rep = 1`），且仅覆盖 2 条开发序列，所有机理解释与推论均标为**待验证**，需在 Step 1 多配置/多重复消融矩阵完成后复核。

---

## 1. 使用的旧平台只读目录清单

### 1.1 主对照目录（5 组核心跑测）

| 序列 | 配置标签 | 容器内只读路径（宿主机 `/home/lbb/container_home/lio/...`） | 关键参数说明 |
| --- | --- | --- | --- |
| `Beltway1` | `fastlio2`（基线） | `/workspace/work/paper-odyssey/runs/full_Beltway1_fastlio2_m300` | FAST-LIO2 + `m300`，无 VAG |
| `Beltway1` | `v2_lam050` | `/workspace/work/paper-online/runs/v2_lam050_Beltway1` | `lock_gravity=true`, `vel_comp=true`, `ba_max_norm=0.05`, $\lambda=0.50$ |
| `Beltway1` | `v2_lam015` | `/workspace/work/paper-online/runs/v2_lam015_Beltway1` | 同上，$\lambda=0.15$ |
| `ParkingGarage1` | `fastlio2`（基线） | `/workspace/work/paper-odyssey/runs/full_ParkingGarage1_fastlio2_m300` | FAST-LIO2 + `m300`，无 VAG |
| `ParkingGarage1` | `v2_lam050` | `/workspace/work/paper-online/runs/v2_lam050_ParkingGarage1` | `lock_gravity=true`, `vel_comp=true`, `ba_max_norm=0.05`, $\lambda=0.50$ |

### 1.2 辅助交叉诊断目录（仅开发集，只读）

为验证静态俯仰偏置与速度补偿效应，额外观测了开发集上以下现成目录：

- `Beltway1`：`/workspace/work/paper-online/runs/A1_lockg_Beltway1`、`A2_naive_Beltway1`、`A3_vag_Beltway1`、`v2_lam050_Beltway1_refsys`；`/workspace/work/paper-odyssey/runs/full_Beltway1_kissicp`、`full_Beltway1_dlio_m300`、`full_Beltway1_fastlio2_refsys`。
- `ParkingGarage1`：`/workspace/work/paper-online/runs/A3_vag_ParkingGarage1`；`/workspace/work/paper-odyssey/runs/full_ParkingGarage1_kissicp`、`full_ParkingGarage1_dlio_m300`。

---

## 2. 工具实现与 `official_metrics_ref.py` 一致性核对

新增离线分析工具 `scripts/analysis/segment_analysis.py`（纯 Python 3.8 + `numpy` + `matplotlib`，无需 `scipy`），复用 `scripts/odyssey/eval_odyssey.py` 的真值重力调平（`load_gt_leveled`）和内部状态读取（`load_states_csv_safe`），并按 `official_metrics_ref.py` 的口径完成时间戳关联（最近邻 `< 0.02 s`）、首帧归零、连续不重叠分段（50 / 100 / 200 m）与相对位姿误差计算。

### 2.1 `100 m RPE` 一致性核对结果

直接对比本工具与 `scripts/step1/official_metrics_ref.py` 中的 `load()` / `rpe()` 在冻结外参口径（`final` / `odyssey`，见 `experiments/eval-calibration/README.md`，来源 `outputs/eval_fix/rerun_final/seg/`）下相同 5 条轨迹上的输出：

| 序列 | 配置 | 工具 100 m RPE (m) | `official_metrics_ref.rpe()` (m) | 绝对误差 (m) | 一致性 |
| --- | --- | ---: | ---: | ---: | --- |
| `Beltway1` | `fastlio2` | `0.381105998956` | `0.381105998956` | `0.00e+00` | 完全一致 |
| `Beltway1` | `v2_lam050` | `0.355948589004` | `0.355948589004` | `0.00e+00` | 完全一致 |
| `Beltway1` | `v2_lam015` | `0.348693607187` | `0.348693607187` | `0.00e+00` | 完全一致 |
| `ParkingGarage1` | `fastlio2` | `0.309902117114` | `0.309902117114` | `0.00e+00` | 完全一致 |
| `ParkingGarage1` | `v2_lam050` | `0.720782038329` | `0.720782038329` | `0.00e+00` | 完全一致 |

补充校验：

- 首帧对齐 `APE` 与 `KITTI %` 与 `official_metrics_ref.py` 完全一致（JSON 保留 4 位小数，最大取整差 $\le 4.5 \times 10^{-5}$）；未修正口径（`none`）下亦与旧表完全吻合。
- 全部分段（共 213 条 CSV 行）的正交分解恒等式 $\sqrt{e_{\text{lon}}^2 + e_{\text{lat}}^2 + e_{\text{vert}}^2} = \|e_{\text{RPE}}\|$ 最大数值误差为 `2.54e-14 m`。
- 真值运动学加速度采用 9 点（0.9 s）二次 Savitzky-Golay 求导，规避了 10 Hz 位姿微小抖动经二阶差分放大产生的虚假尖峰，在两条序列上与导航级 RLG（`refsys/imu.txt`）去重力加速度的相关系数达 `r = 0.92–0.99`。
- 已验证通用 Step 1 目录树接口 `--step1-root <root> --baseline-config <cfg> --configs <cfg1> ...` 可自动发现 `<config>/<seq>/rep<k>/` 并聚合多重复均值±标准差。

### 2.2 本次离线输出产物（位于 gitignored `outputs/eval_fix/rerun_final/seg/` 及历史 `outputs/analysis/`）

- `outputs/eval_fix/rerun_final/seg/Beltway1/` 与 `Beltway1_aux/`：冻结外参口径（`final` / `odyssey`）下的 `Beltway1_segment_analysis.json`、各配置 50/100/200 m 分段及对比 CSV 与图表。
- `outputs/eval_fix/rerun_final/seg/ParkingGarage1/`：冻结外参口径（`ParkingGarage1` 自身按序列标定外参）下的 `ParkingGarage1_segment_analysis.json`、分段及对比 CSV 与图表。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值 `none` 口径）100 m RPE 为 `Beltway1` `fastlio2 / v2_lam050 / v2_lam015 = 0.5759 / 0.6905 / 0.6867 m`，`ParkingGarage1` `fastlio2 / v2_lam050 = 0.2817 / 0.6671 m`；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后重算为 `Beltway1` `0.3811 / 0.3559 / 0.3487 m`，`ParkingGarage1` `0.3099 / 0.7208 m`，工具与 `official_metrics_ref.rpe()` 仍保持 `0.00e+00` 绝对一致（来源：`outputs/eval_fix/rerun_final/seg/`）。原因：评测脚本已补乘零里程计按序列冻结外参 $\Delta R_{\text{eval}} = R_{\text{rig}}(\text{Ouster}\leftarrow\text{m300}) \cdot R_{\text{seq}}(\text{m300}\leftarrow\text{pose})$（`Beltway1` rpy `+0.04/−0.32/+0.23°`，`ParkingGarage1` `+0.05/−0.32/+0.30°`）。

---

## 3. 总览指标与水平/竖直分量分解

### 3.1 `Beltway1`（真值里程 `1763.8 m`，时长 `230.0 s`，平均速度 `7.66 m/s`，最大速度 `16.22 m/s`；来源 `outputs/eval_fix/rerun_final/seg/Beltway1/`）

| 配置 | 首帧 APE (3D / H / V, m) | 50 m RPE (总 / 纵 / 横 / 竖, m) | 100 m RPE (总 / 纵 / 横 / 竖, m) | 200 m RPE (总 / 纵 / 横 / 竖, m) | 100 m 竖直 MSE 占比 |
| --- | --- | --- | --- | --- | ---: |
| `fastlio2` | `12.16 / 3.07 / 11.77` | `0.228 / 0.090 / 0.081 / 0.193` | `0.381 / 0.134 / 0.144 / 0.327` | `0.910 / 0.221 / 0.351 / 0.809` | `73.4%` |
| `v2_lam050` | `3.48 / 3.17 / 1.44` | `0.250 / 0.096 / 0.077 / 0.218` | **`0.356`** `/ 0.139 / 0.137 / 0.298` | `0.910 / 0.231 / 0.368 / 0.800` | **`69.9%`** |
| `v2_lam015` | `4.37 / 3.35 / 2.81` | `0.232 / 0.092 / 0.079 / 0.198` | **`0.349`** `/ 0.138 / 0.136 / 0.290` | **`0.861`** `/ 0.234 / 0.336 / 0.758` | **`69.2%`** |

*注*：50 m / 100 m / 200 m 有效段数分别为 `34 / 17 / 8`。按冻结外参（final）修正后：

- `Beltway1` 上 VAG 相对基线的 **100 m RPE 不劣于 / 略优于基线**（单次跑测：`v2_lam050` `0.356 m`、`v2_lam015` `0.349 m` vs `fastlio2` `0.381 m`，差值 `−0.025 / −0.032 m`；Step 1 三次重复 `L050 − C0_base = −0.022 ± 0.005 m`、`L015 − C0_base = −0.022 ± 0.0002 m`，来源 `outputs/eval_fix/reeval_final_summary.csv`）；200 m 尺度上 `v2_lam015` 略优于基线（`0.861` vs `0.910 m`，`−0.048 m`），`v2_lam050` 与基线持平（`0.9101` vs `0.9096 m`，`+0.0006 m`）。
- `v2_lam050` 100 m 变差段占比为 **`41.2%`**（`7/17`；`v2_lam015` 为 `29.4%`，`5/17`）。
- **竖直分量仍占主导**：修正精确偏航（`+0.23°`）后，100 m 横向误差降至 `~0.14 m`，竖直 MSE 占比保持在 **`69.2%–73.4%`**，且 VAG 相对基线 100 m 总 MSE 净改善中竖直分量占 **`97.6%`**（`v2_lam015` `95.4%`）。仅在 50 m 短尺度上 `v2_lam050` 仍略高于基线（`0.250` vs `0.228 m`），该小幅增量几乎全部位于竖直方向（`0.193 -> 0.218 m`，`ΔMSE_V` 占比 `96.8%`）。

### 3.2 `ParkingGarage1`（真值里程 `598.0 m`，时长 `223.8 s`，平均速度 `2.67 m/s`，偏航角速度 RMS `16.79 deg/s`；来源 `outputs/eval_fix/rerun_final/seg/ParkingGarage1/`）

| 配置 | 首帧 APE (3D / H / V, m) | 50 m RPE (总 / 纵 / 横 / 竖, m) | 100 m RPE (总 / 纵 / 横 / 竖, m) | 200 m RPE (总 / 纵 / 横 / 竖, m) | 100 m 竖直 MSE 占比 |
| --- | --- | --- | --- | --- | ---: |
| `fastlio2` | `0.402 / 0.098 / 0.390` | `0.185 / 0.065 / 0.064 / 0.161` | `0.310 / 0.107 / 0.069 / 0.283` | `0.353 / 0.146 / 0.103 / 0.305` | `83.2%` |
| `v2_lam050` | `1.491 / 0.353 / 1.448` | `0.320 / 0.067 / 0.077 / 0.303` | `0.721 / 0.120 / 0.085 / 0.706` | `0.712 / 0.209 / 0.270 / 0.625` | `95.8%` |

*注*：50 m / 100 m / 200 m 有效段数分别为 `11 / 5 / 2`。上表已采用 `ParkingGarage1` 自身按序列冻结外参（`+0.05/−0.32/+0.30°`，通过资格门）。由于 `ParkingGarage1` 存在真值姿态不一致，其竖直与倾角类指标只报告，不下结论。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值 `none`）认为 `Beltway1` 上 VAG 的 100 m / 200 m RPE 均显著差于基线（100 m：`fastlio2 / v2_lam050 / v2_lam015 = 0.576 / 0.691 / 0.687 m`，`v2_lam050` 竖直 MSE 占比 `74.6%`、相对基线 ΔMSE 竖直占比 `98.0%`；200 m：`1.019 / 1.523 / 1.455 m`；APE：`14.30 / 6.44 / 7.29 m`），`ParkingGarage1` 为 `0.282 / 0.667 m`（APE `0.396 / 1.429 m`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后（`outputs/eval_fix/rerun_final/seg/`），`Beltway1` 上 VAG 的 100 m RPE 不劣于 / 略优于基线（`0.381 / 0.356 / 0.349 m`，竖直 MSE 占比仍占主导 `69.9% / 69.2%`，净改善 `97.6% / 95.4%` 来自竖直分量；200 m：`0.910 / 0.910 / 0.861 m`，`v2_lam050` 持平、`v2_lam015` 略优；APE：`12.16 / 3.48 / 4.37 m`），`ParkingGarage1` 修正后为 `0.310 / 0.721 m`（APE `0.402 / 1.491 m`，竖直指标受真值姿态不一致影响只报告不下结论）。原因：未乘外参 $\Delta R_{\text{eval}}$ 在 `Beltway1` 上制造了每 100 m 约 `0.49 m` 的竖直 RPE 伪影及偏航横向误差。

---

## 4. 核心问题解答

### 问题 1：VAG 的 RPE 变差集中在哪类段落（加速、刹车、转弯、坡道，还是均匀分布）？

**简要结论**：按冻结外参（final）修正后（`outputs/eval_fix/rerun_final/seg/`），`Beltway1` 上 VAG 在 100 m 尺度整体**不劣于 / 略优于基线**，仅在少数高机动段（`v2_lam050` `41.2%`、`v2_lam015` `29.4%`）高于基线，且逐段 $\Delta\text{RPE}$ 与纵向加速度、横向加速度、偏航角速度均呈**显著正相关**（巡航段改善、强机动段略吃亏）；`ParkingGarage1` 的退化仍压倒性集中在起步第 0 段（动态起步锁错重力，见问题 3）。

#### (1) `Beltway1`：变差段占比降至 `41.2%`（`v2_lam015` `29.4%`），$\Delta\text{RPE}$ 与机动强度呈**显著正相关**

下表给出 `Beltway1` 冻结外参（final）修正后逐段差值 $\Delta\text{RPE} = \text{RPE}_{\text{VAG}} - \text{RPE}_{\text{base}}$ 与运动特征的 Spearman 相关系数（来源 `outputs/eval_fix/rerun_final/seg/Beltway1/Beltway1_segment_analysis.json`）：

| 运动特征 | `v2_lam050` 50 m (`n=34`) | `v2_lam050` 100 m (`n=17`) | `v2_lam015` 50 m (`n=34`) | `v2_lam015` 100 m (`n=17`) |
| --- | ---: | ---: | ---: | ---: |
| `a_lon_rms_mps2` | **`+0.674 (p=1e-5)`** | **`+0.716 (p=0.001)`** | **`+0.594 (p=0.0002)`** | **`+0.647 (p=0.005)`** |
| `a_lon_pos_peak_mps2`（加速峰值） | `+0.272 (p=0.119)` | `-0.033 (p=0.900)` | `+0.225 (p=0.200)` | `+0.025 (p=0.926)` |
| `a_lon_neg_peak_mps2`（刹车峰值） | `+0.285 (p=0.103)` | `+0.026 (p=0.922)` | **`+0.400 (p=0.019)`** | `+0.212 (p=0.413)` |
| `a_lat_rms_mps2`（横向/向心） | `+0.074 (p=0.678)` | **`+0.505 (p=0.039)`** | `+0.221 (p=0.209)` | `+0.426 (p=0.088)` |
| `yaw_rate_rms_dps`（偏航角速度） | `+0.148 (p=0.403)` | **`+0.561 (p=0.019)`** | `+0.297 (p=0.089)` | **`+0.483 (p=0.050)`** |
| `speed_mean_mps` | **`-0.513 (p=0.002)`** | **`-0.674 (p=0.003)`** | **`-0.626 (p=8e-5)`** | **`-0.542 (p=0.025)`** |
| `grade_abs_mean_pct`（绝对坡度） | `+0.127 (p=0.475)` | `+0.105 (p=0.687)` | `+0.220 (p=0.212)` | `+0.196 (p=0.451)` |

分位数分组统计（`Beltway1` `v2_lam050` vs `fastlio2` @ 100 m，四分位，来源 `Beltway1_cmp_v2_lam050_vs_fastlio2_100m.csv`）：

| 分组维度 | Q1（最低）均值 $\Delta\text{RPE}$ (变差比例) | Q2 | Q3 | Q4（最高）均值 $\Delta\text{RPE}$ (变差比例) |
| --- | ---: | ---: | ---: | ---: |
| `a_lat_rms_mps2` | **`-0.084 m`** (20%, `[0.18, 0.31]`) | `-0.101 m` (25%) | `-0.036 m` (50%) | **`+0.065 m`** (75%, `[1.72, 2.43]`) |
| `yaw_rate_rms_dps` | **`-0.084 m`** (20%, `[0.67, 1.27]`) | `-0.101 m` (25%) | `-0.010 m` (50%) | **`+0.039 m`** (75%, `[7.45, 14.37]`) |
| `a_lon_rms_mps2` | **`-0.105 m`** (0%, `[0.05, 0.35]`) | `-0.082 m` (25%) | `-0.023 m` (50%) | **`+0.059 m`** (100%, `[0.60, 0.76]`) |
| `grade_abs_mean_pct` | `-0.030 m` (40%, `[0.42, 0.87]`) | `-0.087 m` (25%) | `-0.049 m` (50%) | `-0.004 m` (50%, `[4.05, 6.13]`) |

典型巡航段（第 8 段，`806–907 m`，车速 `15.6 m/s`、`a_lon_rms = 0.05 m/s²`、`a_lat_rms = 0.18 m/s²`）在冻结外参修正后，VAG 明显优于基线：`v2_lam050` / `v2_lam015` 竖直误差仅 `-0.132 / -0.135 m`（总 RPE `0.269 / 0.270 m`），基线 `fastlio2` 竖直误差为 `-0.349 m`（总 RPE `0.410 m`）。

#### (2) 原"`+0.35°` 系统航迹俯仰偏置"的归因更正：纯属外参残差，撤回其作为算法机制的解释

此前在未修正真值上观测到 `Beltway1` 所有算法（含纯 LiDAR `KISS-ICP`）相对 `lidar_poses_ref.txt` 均有 `+0.35°` 机体系航迹俯仰偏置，已被零里程计核查（`experiments/gt-pitch-offset/REPORT.md`）与冻结外参标定（`experiments/eval-calibration/README.md`）确认为真值与 Ouster 机体系之间的刚性外参 $\Delta R_{\text{eval}}$（`Beltway1` rpy `+0.04/−0.32/+0.23°`，`ParkingGarage1` `+0.05/−0.32/+0.30°`）。

- 评测时补乘 $\Delta R_{\text{eval}}$ 后，`Beltway1` 上每 100 m 约 `0.49 m` 的竖直 RPE 伪影消失：100 m 竖直均值从 `+0.326 / +0.455 / +0.459 m` 回归至 `-0.163 / -0.035 / -0.031 m`（`fastlio2 / v2_lam050 / v2_lam015`），导航级 RLG 的 `v2_lam050_refsys` 100 m RPE 为 `0.334 m`、200 m RPE 为 **`0.634 m`**（优于基线 `0.381 / 0.910 m`，来源 `outputs/eval_fix/rerun_final/seg/Beltway1_aux/`）。
- 原先“基线下沉漂移偶然抵消 `+0.35°` 偏置、导致 VAG 在直行段吃亏”仅是未修正外参造成的评测伪影，不再作为算法机制保留。

#### (3) `ParkingGarage1`：退化仍集中在**第 0 段（0–50 m，0–17 s）**

- 50 m 第 0 段（`0–50 m`, `0–17 s`）：`fastlio2` `0.232 m`（`err_vert = -0.215 m`）vs `v2_lam050` `0.846 m`（`err_vert = -0.828 m`），该段仍主导整体退化。
- 其余 10 段（`50–552 m`, `17–204 s`）：`v2_lam050` 的 50 m RPE RMSE 为 `0.202 m`，与基线 `0.179 m` 接近（11 段中有 3 段优于基线）。
- 50 m $\Delta\text{RPE}$ 与行驶中加速/转弯/坡道无单调正相关（`a_lon_rms ρ = -0.264`，`a_lat_rms ρ = +0.054`，`grade_abs ρ = +0.236`），核心根因仍是起步锁错重力（见问题 3）。注：以上为 `ParkingGarage1` 自身冻结外参结果，因该序列存在真值姿态不一致，竖直指标只报告、不下结论。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）认为 `Beltway1` 上 `v2_lam050` 在 `82.4%`（76%–88%）路段变差且 $\Delta\text{RPE}$ 与转弯呈显著负相关（100 m `a_lat_rms -0.503`、`yaw_rate_rms -0.532`、`a_lon_rms -0.120`；第 8 段巡航 VAG 竖直误差 `+0.46 m` 差于基线 `+0.24 m`），并将 `+0.35°` 航迹俯仰偏置作为待验证的"机制 B"；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后（`outputs/eval_fix/rerun_final/seg/`），`Beltway1` 100 m 变差段占比降至 `41.2%`（`v2_lam015` `29.4%`），$\Delta\text{RPE}$ 与机动的相关性由负转正（100 m `a_lon_rms +0.716`、`a_lat_rms +0.505`、`yaw_rate_rms +0.561`；50 m `a_lon_rms +0.674`），第 8 段巡航 VAG 优于基线（`-0.132` vs `-0.349 m`，总 RPE `0.269` vs `0.410 m`），原 `+0.35°` 偏置确认为外参 $\Delta R_{\text{eval}}$ 本身并撤回其作为算法机制的解释；`ParkingGarage1` 起步第 0 段主导退化不变（`0.846` vs `0.232 m`）。原因：未乘外参 $\Delta R_{\text{eval}}$ 造成直行段竖直伪影并颠倒相关性符号。

---

### 问题 2：误差主要在竖直方向还是水平方向？

**明确结论：按冻结外参（final）修正后，`Beltway1` 100 m RPE 仍由竖直方向主导（竖直 MSE 占比 `69.2%–73.4%`），但与未修正口径相反，VAG 在 100 m 竖直方向上净优于基线，且 VAG 与基线的差异几乎全部（`95%–98%`）体现在竖直分量。**

- **`Beltway1`**（来源 `outputs/eval_fix/rerun_final/seg/Beltway1/`）：
  - 100 m 水平 RPE RMSE：`fastlio2 = 0.1964 m`、`v2_lam050 = 0.1952 m`（`-0.0012 m`）、`v2_lam015 = 0.1936 m`（`-0.0028 m`），仅占总 MSE 的 `26.6%–30.8%`。
  - 100 m 竖直 RPE RMSE：`fastlio2 = 0.3266 m` -> `v2_lam050 = 0.2976 m`（`-0.0290 m`）、`v2_lam015 = 0.2900 m`（`-0.0366 m`）；竖直 MSE 占比为 **`73.4%`**（`fastlio2`）、**`69.9%`**（`v2_lam050`）、**`69.2%`**（`v2_lam015`），且贡献了 100 m 总 MSE 净改善的 **`97.6% / 95.4%`**。仅在 50 m 短尺度上 `v2_lam050` 竖直分量略高于基线（`0.1928 -> 0.2180 m`，`ΔMSE_V` 占比 `96.8%`）。
- **`ParkingGarage1`**（来源 `outputs/eval_fix/rerun_final/seg/ParkingGarage1/`）：
  - 100 m 水平 RPE RMSE 基线与 VAG 接近（`0.1271 m` vs `0.1473 m`），100 m 竖直 RPE RMSE 为 `0.2826 m` vs `0.7056 m`（竖直 MSE 占比 `83.2%` vs `95.8%`），首帧 `APE_V` 为 `1.448 m`（`APE_H` `0.353 m`）。由于 `ParkingGarage1` 存在真值姿态不一致，其竖直指标只报告、不下结论。

这符合重力锚只约束 roll/pitch、不直接耦合水平位置与航向的动力学结构。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）认为 `Beltway1` 上 `97%–98%` 的 RPE MSE 恶化来自竖直分量（100 m 竖直 `0.462 -> 0.596 / 0.591 m`，`v2_lam050` 竖直 MSE 占比 `74.6%`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后（`outputs/eval_fix/rerun_final/seg/Beltway1/`），`Beltway1` 100 m RPE 仍以竖直分量为主导（竖直 MSE 占比 `69.9%` / `69.2%`，横向误差在去除偏航外参后降至 `0.14 m`），但方向由恶化反转为改善：VAG 100 m 竖直 RPE 优于基线（`0.327 -> 0.298 / 0.290 m`，贡献 `97.6% / 95.4%` 净改善）。原因：移除每 100 m 约 `0.49 m` 的俯仰竖直伪影及偏航横向伪影后，VAG 抑制竖直漂移的真实增益显现。

---

### 问题 3：`ParkingGarage1` 首帧 APE 变差是从哪里开始的（里程和时间）？

**明确结论：从序列起步后的第 `1.1–2.1 s`（里程 `0.3–1.2 m`）立即开始，并在前 `6 s`（前 `9.3 m`）完成主要倾角偏转。**

逐帧演化关键节点（`ParkingGarage1`，`fastlio2` vs `v2_lam050`，下表为原始未修正真值逐帧记录；冻结外参下首帧整体 `APE_t0` 为 `0.402 m` 对 `1.491 m`，起步演化机理不变）：

| 时间 `t` (s) | 里程 `s` (m) | GT 速度 / 纵加 | 基线 APE (m) | VAG APE 3D / Z (m) | 基线俯仰误差 | VAG 首帧俯仰误差 | VAG 相对 `g_init` 绝对俯仰误差 |
| ---: | ---: | --- | ---: | --- | ---: | ---: | ---: |
| `0.4` | `0.0` | `0.2 m/s, +0.39 m/s²` | `0.00` | `0.00 / -0.00` | `+0.00°` | `+0.00°` | **`-2.37°`** |
| `1.1` | `0.3` | `0.7 m/s, +0.70 m/s²` | `0.02` | `0.01 / -0.01` | `+0.01°` | `+0.21°` | `-2.16°` |
| `2.1` | `1.2` | `1.0 m/s, +0.23 m/s²` | `0.01` | **`0.11 / -0.11`** | `+0.01°` | **`+1.19°`** | `-1.18°` |
| `3.1` | `2.4` | `1.6 m/s, +0.65 m/s²` | `0.02` | **`0.28 / -0.27`** | `+0.02°` | **`+2.00°`** | `-0.38°` |
| `4.1` | `4.3` | `2.1 m/s, +0.42 m/s²` | `0.03` | **`0.37 / -0.36`** | `+0.02°` | **`+2.39°`** | **`+0.02°`** |
| `6.1` | `9.3` | `2.9 m/s, +0.53 m/s²` | `0.06` | **`0.55 / -0.53`** | `+0.04°` | **`+2.78°`** | `+0.41°` |
| `8.1` | `15.8` | `3.4 m/s, 转弯开始` | `0.08` | `0.83 / -0.82` | `+0.07°` | `+2.81°` | `+0.54°` |
| `12.1` | `29.7` | `3.6 m/s, 螺旋爬坡` | `0.12` | `1.20 / -1.20` | `+0.43°` | `+0.87°`（已转入 roll `+2.43°`） | `+0.64°` |
| `150.1` | `392.5` | `1.7 m/s`（车库顶层） | `0.30` | **`2.35 / -2.29`**（峰值附近） | `+0.01°` | `-0.91°`（roll `+2.13°`） | `+0.13°` |
| `223.1` | `597.9` | `0.0 m/s`（回到起点） | `0.02` | `0.20 / -0.17` | `-0.21°` | `-2.35°`（roll `+1.14°`） | `-0.25°` |

**根因机制（由 `states.csv` 与真值 IMU 联合证实）**：
1. `ParkingGarage1` 并非静止起步：`t = 0–1.5 s` 内车辆已持续向前加速（`a_lon = +0.39 ~ +0.70 m/s²`），静态初始化采集到的比力含前向加速度，导致 `g_init = [-0.7069, -0.0295, -9.7835]` 相对真实重力存在 **`2.763°` 的初始俯仰误差**（冻结外参口径 `pitch = -2.763°`；未修正真值口径 `2.441°`）。
2. **基线 FAST-LIO2** 允许状态中的重力矢量 `g` 自由演化：在 `t = 0–13 s` 内，`g` 自动修正了 **`2.536°`**（终点 `[-0.2735, -0.0180, -9.8052]`），无需扭转已建好的局部地图与首帧坐标系，因而首帧 APE 仅 `0.402 m`（未修正 `0.396 m`）。
3. **VAG `v2_lam050`** 启用了 `lock_gravity: true`，把 `g` 永久锁死在错误初值上（`g_drift = 0.0°`）。于是重力因子从 `t = 1.1 s` 起强行将估计姿态俯仰角拉转 `+2.4°`（在 `t = 4.1 s` 使相对错误 `g_init` 的俯仰残差归零），把整张后续地图整体倾斜，导致首帧 APE 升至 `1.491 m`（未修正 `1.429 m`）。
4. 交叉印证：一旦使用去除初始重力帧偏置的 4-DoF 评测（只用位置，对外参不变），VAG 在 `ParkingGarage1` 上全面优于基线（`yaw4dof_z_rmse: 0.222 m` vs `0.451 m`，`yaw4dof_xy_rmse: 0.084 m` vs `0.204 m`）。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）`ParkingGarage1` 首帧 `APE_t0` 为 `1.429` 对 `0.396 m`、`g_init` 俯仰误差 `2.441°`；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`APE_t0` 为 `1.491 m` 对 `0.402 m`、`g_init` 初始俯仰误差 `2.763°`（来源 `outputs/eval_fix/rerun_final/seg/ParkingGarage1/`），起步加速污染 `g_init` + `lock_gravity` 锁错重力的机理结论**不变**。原第 4 条引用的 `tilt_abs_rms`（`0.480°` vs `2.586°`）受 `ParkingGarage1` 真值姿态不一致影响，不再作为结论依据；只用位置的 4-DoF Z/XY 指标对外参不变。原因：外参俯仰 `−0.32°` 改变首帧重力参考倾角，但不改变内部 `g` 锁死机理。

---

### 问题 4：这些现象支持还是不支持“频域两难”假设？

**综合判断**：**按冻结外参（final）修正后，`Beltway1` 数据直接支持“频域两难”假设**（巡航段改善、强机动段出现局部代价，且速度补偿与低 $\lambda$ 显著抑制该代价）；同时保留**机制 A（`ParkingGarage1` 动态起步锁错重力）**作为独立的初始化问题，**撤回原“机制 B（`+0.35°` 航迹俯仰偏置）”作为算法机制的解释**。

1. **支持“频域两难”假设的证据（来源 `outputs/eval_fix/rerun_final/seg/`）**：
   - **速度补偿消融直接证实（结论不变）**：在 `Beltway1` 上，关闭速度补偿的 `A2_naive`（`vel_comp=false, λ=0.02`）100 m RPE 暴涨至 **`0.953 m`**（竖直标准差 `0.923 m`，200 m RPE 达 `2.921 m`）；开启速度补偿的 `A3_vag`（同为 `λ=0.02`）立即回落至 **`0.368 m`**（竖直标准差 `0.304 m`，200 m RPE `0.816 m`），直接证实运动加速度进入重力残差会显著破坏局部姿态与 RPE。
   - **$\Delta\text{RPE}$ 与机动强度显著正相关**：外参修正后，无需额外剥离偏置，`Beltway1` 100 m `v2_lam050` vs `fastlio2` 的 $\Delta\text{RPE}$ 直接与纵向加速度 `a_lon_rms`（`ρ = +0.716, p = 0.001`）、横向加速度 `a_lat_rms`（`ρ = +0.505, p = 0.039`）及偏航角速度 `yaw_rate_rms`（`ρ = +0.561, p = 0.019`）呈显著正相关，与车速负相关（`ρ = -0.674, p = 0.003`）——即平稳巡航段 VAG 占优，强机动段局部吃亏。
   - **权重 $\lambda$ 增大带来短尺度局部抖动**：对比 `Beltway1` `v2_lam015` 与 `v2_lam050`，将 $\lambda$ 从 `0.15` 提高到 `0.50` 使 50 m RPE RMSE 从 `0.232 m` 升至 `0.250 m`（竖直分量 `0.198 -> 0.218 m`，竖直标准差 `0.200 -> 0.220 m`）。

2. **超出单一“频域两难”的机制（保留 A，撤回 B）**：
   - **机制 A（动态起步锁错重力，主导 `ParkingGarage1`，不变）**：`ParkingGarage1` 的首帧 APE（`0.402 -> 1.491 m`）和起步段 RPE 恶化主要来自“起步加速污染 `g_init`（`2.76°`，未修正 `2.44°`）+ `lock_gravity` 过早硬锁死”。仅靠调低 $\lambda$ 或做高频滤波无法根治该问题，需通过静止门限初始化 / 延迟锁重力 / 早期允许 `g` 慢收敛修复。
   - **撤回原机制 B（`+0.35°` 航迹俯仰偏置）**：该偏置已由零里程计核查与冻结外参标定确认为真值与 Ouster 机体系间的外参残差 $\Delta R_{\text{eval}}$（`experiments/eval-calibration/README.md`），属于评测口径问题而非算法机制。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）仅"部分支持"频域两难，并将 `+0.35°` 俯仰偏置列为待验证的"机制 B"（原未修正数字：`A2_naive` vs `A3_vag` 100 m `1.150` vs `0.628 m`，`v2_lam015` vs `v2_lam050` 50 m `0.395` vs `0.420 m`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后（`outputs/eval_fix/rerun_final/seg/`），$\Delta\text{RPE}$ 与机动直接呈显著正相关（`a_lon +0.72`、`a_lat +0.51`、`ω_z +0.56`），转而直接支持频域两难，速度补偿有效（`0.953` vs `0.368 m`）、权重 $\lambda$ 影响（50 m `0.232` vs `0.250 m`）与 `ParkingGarage1` 机制 A 不变，原"机制 B"确认为外参本身并撤回。原因：移除外参评测伪影后，被遮蔽的机动相关性显形。

---

## 5. 数据异常与局限说明

1. **`Beltway1` 真值单帧高程跳变**：在 `Beltway1` 的 `refsys/lidar_poses_ref.txt` 中，第 `438` 帧（`t = 43.8 s`, `s = 362.9 m`）存在单帧 `dz = -1.085 m` 的异常高程跳变，导致所有算法在第 3 段（`302–402 m`）均出现约 `0.90–0.99 m`（未修正口径约 `1.47–1.58 m`）的竖直 RPE 尖峰。该异常在基线与 VAG 之间几乎等量出现，对差值 $\Delta\text{RPE}$ 影响很小，但会抬高各方法绝对 100 m RPE RMSE。
2. **样本量限制**：`ParkingGarage1` 总长 `598 m`，100 m 仅 5 段、200 m 仅 2 段，Spearman 检验统计功效低（因此重点结合 50 m 的 11 段及逐帧首帧 APE 曲线诊断）；且旧平台数据均为单次跑测，待 Step 1 消融矩阵（多 $\lambda$ × 3 重复）跑完后，可直接用本工具的 `--step1-root outputs/step1` 复跑验证：
   ```bash
   python3 scripts/analysis/segment_analysis.py \
     --seq Beltway1 \
     --step1-root outputs/step1 \
     --baseline-config <baseline_cfg> \
     --out-dir outputs/analysis/step1_Beltway1 \
     --verify-official
   ```
