# VAG 稳定化迭代报告（VS-1 至 VS-4，开发集，2026-12-06）

- **主机**：`9950x`（容器 `lio-lab`，`/project`）
- **序列**：仅开发集 `Beltway1`、`ParkingGarage1`（评测外参 `--gt-cal odyssey`，频谱口径 Welch 256 点 Hann 窗 50% 重叠）
- **预注册锁定**：`prelock/PRELOCK_VS.md`、`prelock/PRELOCK_VS2.md`、`prelock/PRELOCK_VS3.md`、`prelock/PRELOCK_VS4.md` 及各自 `.sha256`

## 1. 动机

`experiments/e1-v2/REPORT.md` 与 `experiments/vag-xy-degradation/REPORT.md` 表明，原版 VAG（`α=0.15, W=5`）存在两类缺陷：

1. **2 Hz 闭环振荡与 α 失稳**：滤波器后验差分速度用于扣除运动加速度，形成延迟闭环；同时 10 Hz 窗口斜率与单帧比力频响不匹配，导致 1.5–3.0 Hz 振铃，高 α 或开阔路段下可发散失控。
2. **动态起步锁错重力**：`lock_gravity=true` 在 `ParkingGarage1` 动态起步时锁定了偏斜的初始重力，拉高首段 `0–100 m RPE`。

本系列实验（VS-1 至 VS-4）目标是在不牺牲 4-DoF Z 收益与局部精度的前提下，消除 2 Hz 振荡与动态起步退化，并经预注册门限确认最终配置。

## 2. 各轮实验结果

### VS-1：降低 α（0.05）单因素检验 — **FAIL**

- **判据**（`prelock/PRELOCK_VS.md`）：P1（`Beltway1` V05 4-DoF Z ≤ 1.30 m、100 m RPE ≤ 1.05× C0、4-DoF XY ≤ 1.10× C0）；P2（横滚/俯仰 1.5–3.0 Hz 功率占比均 ≤ 45%、V15 俯仰 > 55% 阳性对照、`‖Δrot‖` 均值 ≤ 0.035°、`tilt_drift_max` 3/3 ≤ 1.0°）；P3（W3/V15/X_A10 不失控，X_A20/X_A25 定位 `α_crit`）；P4（PG1 只报告不判）。
- **关键数字**：
  - Beltway1 `V05`（n=3）：Z = `1.0077 m`（PASS）、100 m RPE = `0.3715 m`（C0 `0.3813 m`，PASS）、XY = `0.6373 m`（C0 `0.5830 m`，PASS）、`‖Δrot‖` = `0.02991°`（PASS）、`tilt_drift_max` = `0.379°`（PASS）；但 P2 1.5–3.0 Hz 占比 **roll = 45.69%、pitch = 56.89%**（均 > 45%，**FAIL**）。
  - `α` 扫描（Beltway1）：V15 俯仰 1.5–3.0 Hz = `69.60%`（阳性对照 PASS）；`X_A20` `tilt_drift_max = 2.558°` 未失控，`X_A25` `7.401°` 失控，实证 `α_crit ∈ (0.20, 0.25]`。
  - PG1 `V05_PG`（n=3）：Z = `0.307 m`（C0_PG `0.452 m`），但 100 m RPE 升至 `0.6176 m`（C0_PG `0.3085 m`），首段 0–100 m RPE 升至 `1.2560 m`（C0_PG `0.2563 m`）。
- **结论**：仅降 `α` 至 0.05 不足以将 2 Hz 振荡压至 45% 以下，且动态起步锁错重力问题未解决。
- **来源**：`outputs/vs1/verdict_summary.md`、`outputs/vs1/verdict.json`。

### VS-B：开发集基线对比与 arXiv:2609.13675 核查

- **判据**：统一 `--gt-cal odyssey` 口径（n=3）汇总 C0、G0（`ws_e1 + C3_lockg.yaml`）、RKO-LIO default（`v0.4.3`）与 step1 L050，并核查与 `arXiv:2609.13675` 的等价性。
- **关键数字**：

| 序列 | 配置 | 4-DoF Z (m) | 4-DoF XY (m) | 100 m RPE (m) | KITTI (%) | tilt_drift_max (°) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Beltway1 | C0 (`online-g`, `b_acc_cov=1e-4`) | 7.115 ± 0.044 | 0.585 ± 0.008 | 0.380 ± 0.001 | 0.524 | 2.668 |
| Beltway1 | G0 (`lock_g`, `b_acc_cov=1e-6`) | 7.062 ± 0.019 | 0.564 ± 0.019 | 0.377 ± 0.001 | 0.523 | 2.642 |
| Beltway1 | RKO-LIO default (`v0.4.3`) | 3.482 ± 0.000 | 0.484 ± 0.000 | 0.362 ± 0.000 | 0.330 | 1.446 |
| Beltway1 | step1 L050 (`α=0.15, λ=0.50`) | 0.951 ± 0.035 | 0.629 ± 0.011 | 0.358 ± 0.004 | 0.243 | 0.538 |
| ParkingGarage1 | C0 | 0.451 ± 0.001 | 0.204 ± 0.000 | 0.309 ± 0.001 | 0.146 | 1.179 |
| ParkingGarage1 | G0 | 0.451 ± 0.000 | 0.211 ± 0.000 | 0.310 ± 0.000 | 0.153 | 1.179 |
| ParkingGarage1 | RKO-LIO default (`v0.4.3`) | 0.247 ± 0.000 | 0.100 ± 0.000 | 0.332 ± 0.000 | 0.185 | 1.339 |

- **arXiv:2609.13675 等价性**：其 Online gravity (23D) 与 C0 等价；其 `FixG` (21D) 与 G0 不完全等价（前者编译期移除 2D 重力状态且标称 `b_acc_cov=1e-4`，G0 为 23D 协方差钳制且 `b_acc_cov=1e-6`）。
- **结论**：G0（锁重力 + `b_acc_cov=1e-6`）几乎不改变 Z 漂移（`7.115 → 7.062 m`），排除了 `b_acc_cov=1e-6` 解释 VAG Z 收益的可能；RKO-LIO 可减半 Beltway1 Z 漂移但仍明显高于 VAG。
- **来源**：`outputs/vsb/summary.md`、`outputs/vsb/summary.json`、`outputs/vsb/g0_run_summary.json`。

### VS-L：m300–Ouster 杠杆臂离线估计与补偿检验 — **无效**

- **判据**：离线 1.0–3.0 Hz 带通拟合 `r = p_m300 - p_pose`，检验其对 1.9–2.3 Hz 开环 `a_dyn` 误差的解释方差与功率下降幅度。
- **关键数字**：LIO（C0 rep1）估计 `|r| = 0.150 m`（Beltway1 `[-0.061, -0.104, -0.089] m`）、`0.143 m`（PG1 `[-0.062, +0.056, -0.115] m`），1.9–2.3 Hz 残差解释方差 `< 1%`（`+0.08%` / `-0.77%`）；按此 `r` 补偿反而使 W5 开环 1.9–2.3 Hz 水平误差功率增加 `14.49%`（Beltway1）和 `17.00%`（PG1）。
- **结论**：杠杆臂补偿无效；2.2 Hz 漏入根因是车顶整体水平振动下，窗口最小二乘斜率 `a_dyn` 与单帧比力 `f_b` 的离散核不匹配。
- **来源**：`outputs/vsl/REPORT.md`、`outputs/vsl/vsl_lever_arm_results.json`。

### VS-M：匹配核（Matched Kernel）离线开环验证 — **PASS**

- **判据**：纯离线开环（LIO 后验速度口径，`W=5`），Beltway1 与 PG1 同时满足 1.5–3.0 Hz 误差功率比值 `≤ 0.333` 且 `< 0.2 Hz` 比值 `≤ 1.200`。
- **关键数字**：
  - `W=5`：1.5–3.0 Hz 比值 Beltway1 **0.157**、PG1 **0.125**（均 PASS）；`< 0.2 Hz` 比值 **0.948 / 0.988**（均 PASS）；水平倾角误差 RMS 由 `1.594° / 1.529°` 降至 `0.706° / 0.654°`。
  - `W=7`：1.5–3.0 Hz 比值进一步降至 **0.021 / 0.013**，`< 0.2 Hz` 比值 **0.926 / 0.985**，RMS 降至 `0.450° / 0.476°`。
- **结论**：用与速度最小二乘斜率精确匹配的抛物线核对窗口内 `f_b` 加权并旋至中点，可大幅抑制 2 Hz 漏入而不伤低频重力信号。
- **来源**：`outputs/vsm/vsm_report.md`、`outputs/vsm/vsm_metrics.json`。

### VS-2：在线匹配核 + 动态起步（`ws_vs2`） — **FAIL（跨构建 XY）**

- **判据**（`prelock/PRELOCK_VS2.md`）：P0（新二进制 `OFF` 与 VS-1 `V05` 差 ≤ 3%）；P1（对比 VS-1 `C0`）；P2（1.5–3.0 Hz 均 ≤ 45%、`‖Δrot‖ ≤ 0.035°`、`tilt_drift_max ≤ 1.0°`）；P3（W3 及 `α=0.15` 不失控）；P4（PG1 100 m RPE ≤ 1.15×、首段 RPE ≤ 2.0×、Z ≤ C0_PG）。
- **关键数字**：
  - 未通过项：P0 `OFF` 4-DoF XY = `0.6810 m` vs VS-1 `V05` `0.6373 m`（`+6.85%`，**FAIL**）；P1 `V2` 4-DoF XY = `0.7017 m` vs VS-1 `C0` `0.5830 m`（`1.2035× > 1.10×`，**FAIL**）。
  - 其余全部 PASS：`V2` Z = `0.8837 m`、RPE = `0.3755 m`、1.5–3.0 Hz roll/pitch = `36.40% / 44.74%`、`‖Δrot‖ = 0.01727°`、`tilt_drift_max = 0.383°`；`X2_A15` `tilt_drift_max = 0.793°`（未失控），`X2_A25` `10.754°`（失控）；`V2_PG` 100 m RPE = `0.2981 m`、首段 RPE = `0.2999 m`（较 VS-1 `1.2560 m` 消除动态起步退化）、Z = `0.4520 m`。
- **结论**：匹配核与动态起步在线生效，但 `OFF` 本身已较 VS-1 偏高 6.85%，表明存在跨构建差异。
- **来源**：`outputs/vs2/verdict_summary.md`、`outputs/vs2/verdict.json`。

### VS-2D / VS-2E：跨构建 XY 差异诊断

- **判据**：纯诊断（不改 VS-2 判定）。VS-2D 同批交错跑 `ws_e1`（C0/V05）与 `ws_vs2`（OFF/V2）；VS-2E 核对两套二进制生效参数并在 `ws_vs2` 上跑同构建 `C0_vs2`。
- **关键数字**：
  - VS-2D：同批 `OFF / V05 = 1.0685`（`0.6810 / 0.6373 m`，与跨批完全一致），`V2 / OFF = 1.0250`（`0.6980 / 0.6810 m`）；`4-DoF XY` 与 `|yaw_drift_end|` 高度线性相关（n=12，Pearson `r = 0.9897`，`R² = 0.9795`，斜率 `0.9858 m/deg`）。
  - VS-2E：两套二进制唯一运行时生效差异为 `ws_vs2` 携带 `ecdab64` 引入的 `preprocess/max_range = 150.0 m`（`ws_e1` 无上限过滤）。同构建 `C0_vs2` Beltway1 XY = `0.6793 m`、Z = `7.4117 m`、RPE = `0.3758 m`；同构建下 `V2 / C0_vs2` XY 比值为 `1.0275–1.0329`（≤ 1.10）。
- **结论**：VS-2 的 XY 退化来自 `preprocess/max_range` 导致的跨构建基线差异，确认实验须在同构建同批下进行。
- **来源**：`outputs/vs2d/summary.md`、`outputs/vs2d/summary.json`、`outputs/vs2e/summary.md`、`outputs/vs2e/summary.json`。

### VS-3：同构建同批确认 `V2`（`W=5`） — **FAIL（P2 俯仰 45.31%）**

- **判据**（`prelock/PRELOCK_VS3.md`）：同构建 `ws_vs2` 同批跑 C0/V2/C0_PG/V2_PG（n=3），资格门（`eff_rate ≥ 1.45×, coverage ≥ 99.5%`）+ P1/P2/P4（P3 沿用 VS-2 PASS）。
- **关键数字**：
  - 未通过项：P2 `V2` 俯仰 1.5–3.0 Hz 占比均值 **45.31%**（逐次 `46.00%, 45.88%, 44.05%`，门限 ≤ 45%，**FAIL**）；横滚 `36.34%`。
  - 其余全过：Beltway1 `V2` Z = `0.8810 m`（C0 `7.3790 m`）、XY = `0.7180 m`（`1.0802×` C0 `0.6647 m`）、RPE = `0.3728 m`（`0.9941×` C0）、`‖Δrot‖ = 0.01744°`、`tilt_drift_max = 0.371°`；PG1 `V2_PG` Z = `0.4520 m`、RPE = `0.2981 m`、首段 RPE = `0.2999 m`。
- **结论**：同构建下 XY 通过，但 `W=5` 匹配核在 2 Hz 频段的抑制余量不足，俯仰占比卡在 45% 门限边缘并超标。
- **来源**：`outputs/vs3/verdict_summary.md`、`outputs/vs3/verdict.json`。

### VS-4：同构建同批确认 `V7`（`W=7`） — **PASS（全部通过）**

- **判据**（`prelock/PRELOCK_VS4.md`）：在 `V2` 基础上仅改 `vag/vel_window: 7`（`ws_vs2` 同批 17 次运行，含 `V2` 同批对照只报告）；P2 收紧为均值及 3/3 单次均 ≤ 45%；P3 复测 `α=0.15`（`X7_A15` `tilt_drift_max ≤ 5.0°`，`X7_PG_A15` `t≥10 s max‖Δrot‖ ≤ 1.0°`）。
- **关键数字**（17/17 资格门 PASS，`min eff = 1.500×`，`min cov = 99.80%`）：

| 配置（n） | 序列 | 4-DoF Z (m) | 4-DoF XY (m) | 100 m RPE (m) | 首段 RPE (m) | Roll 1.5–3 Hz (%) | Pitch 1.5–3 Hz (%) | drot_mean (°) | tilt_max (°) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| C0 (3) | Beltway1 | 7.3203 | 0.6567 | 0.3742 | 0.2255 | 28.85 | 31.50 | 0.01485 | 2.702 |
| V2 对照 (3) | Beltway1 | 0.8900 | 0.6910 | 0.3712 | 0.2212 | 36.64 | 43.00 | 0.01742 | 0.378 |
| **V7 (3)** | Beltway1 | **0.9730** | **0.6550** | **0.3742** | **0.2221** | **22.63** | **21.94** | **0.01431** | **0.368** |
| C0_PG (3) | ParkingGarage1 | 0.4533 | 0.2050 | 0.3077 | 0.2551 | 24.47 | 26.85 | 0.01887 | 1.177 |
| **V7_PG (3)** | ParkingGarage1 | **0.4480** | **0.2060** | **0.2973** | **0.3053** | **23.63** | **24.34** | **0.01774** | **0.888** |
| X7_A15 (1) | Beltway1 | 0.8730 | 0.6890 | 0.3629 | 0.2244 | 31.78 | 30.69 | 0.02792 | 0.438 |
| X7_PG_A15 (1) | ParkingGarage1 | 0.4550 | 0.2030 | 0.2752 | 0.3102 | 33.73 | 51.41 | 0.03451 | 1.029 |

- **结论**：`V7` 全部门限 PASS。Beltway1 4-DoF Z 较 C0 降 86.7%，XY（`0.9975×`）与 100 m RPE（`1.0000×`）均与 C0 持平，1.5–3.0 Hz 功率占比（`22.63% / 21.94%`，3/3 单次均在 `21.8–23.0%`）及 `‖Δrot‖`（`0.01431°`）均低于 C0；PG1 首段与全程 RPE 均健康。定型为 **VAG-final**。
- **来源**：`outputs/vs4/verdict_summary.md`、`outputs/vs4/verdict.json`、`outputs/vs4/config_diff_vs3.txt`。

## 3. VAG-final 配置（V2 + `vag/vel_window: 7`）

对应配置文件见 `configs/vs4/V7_rep*.yaml`（去除单次诊断路径 `diag_log_file` 后的核心参数）：

```yaml
preprocess:
    lidar_type: 3
    scan_line: 128
    timestamp_unit: 3
    scan_rate: 10
    blind: 2.0
    # max_range 未在 YAML 显式指定，取代码默认值 150.0 m

mapping:
    acc_cov: 0.1
    gyr_cov: 0.1
    b_acc_cov: 0.000001       # 1e-6（C0 为 1e-4，见下文说明）
    b_gyr_cov: 0.0001
    fov_degree: 360
    det_range: 150.0
    extrinsic_est_en: false

vag:
    enable: true
    lock_gravity: true
    grav_factor_enable: true
    vel_comp_enable: true
    lock_ba: false
    ba_max_norm: 0.05
    gyro_comp_alpha: 0.05
    norm_gate_sigma: 0.6
    grav_weight_ratio: 0.50
    matched_kernel: true
    vel_window: 7
    init_from_meas: true
    init_meas_T: 5.0          # 代码内部固定 init_meas_skip_T: 1.0
```

- **关于 `b_acc_cov` 与 C0 的差异**：VAG-final 沿用 step1 起的 `b_acc_cov: 1e-6`（C0 为 `1e-4`）。VS-B 中的 `G0` 同样使用 `b_acc_cov: 1e-6` 与 `lock_gravity: true`（关闭重力因子），在 Beltway1 上 4-DoF Z 为 `7.062 m`（相对 C0 `7.115 m` 仅变化 `-0.7%`），已排除 `b_acc_cov: 1e-6` 作为 Z 漂移大幅下降主要来源的混杂。

## 4. 负面结果与未验证项

1. **Z 精度小幅回退**：从 `W=5`（同批 V2）增至 `W=7`（V7）后，Beltway1 4-DoF Z 由 `0.8900 m` 升至 `0.9730 m`（`+0.083 m`，`+9.3%`），属抑制 2 Hz 振铃的代价。
2. **`α = 0.15` 时 PG1 2 Hz 占比偏高**：压力测试 `X7_PG_A15` 虽未失控（`t≥10 s max‖Δrot‖ = 0.1780° ≤ 1.0°`），但俯仰 1.5–3.0 Hz 功率占比达 **51.41%**（超过 45%），说明 `α` 提升裕度在 PG1 上受限，实际运行不得随意调高 `α`。
3. **测试集尚未运行**：以上所有结果仅来自开发集 `Beltway1`、`ParkingGarage1`；Odyssey 其余序列、`Highway1`、`HighwayTunnel2` 及 Boreas-RT 等测试集尚未验证（尤其是高速/开阔路段抗失控能力）。
4. **PG1 真值姿态慢误差**：`ParkingGarage1` 真值姿态存在约 `0.1°` 的慢误差（见 `experiments/eval-calibration/`），因此 PG1 的倾角与高程细微差异仅供参考，不宜过度解读。

## 5. 事后更正（2026-12-06，测试集诊断之后）

W = 7 把闭环模态从约 2.1 Hz 下移到约 1.4 Hz（Beltway1 V7 的横滚主峰为 1.39 Hz）。部分振荡能量因此落到锁定频带 1.5–3.0 Hz 之外。

补算 Beltway1 的 1.0–3.0 Hz 占比（横滚 / 俯仰）：
- C0：31.9% / 36.7%；
- V2：52.9% / 64.1%；
- V7：38.9% / 45.4%。

上文所述"V7 的 1.5–3.0 Hz 占比及 `‖Δrot‖` 均低于 C0"中，关于频带占比的部分属于频带偏移造成的假象：按 1.0–3.0 Hz 计算，V7 仍比 C0 高 7–9 个百分点，但比 V2 低 14–19 个百分点。

VS-4 的锁定判定不改动。数据见 `band_recalc_posthoc.json`（脚本 `scripts/vs4/band_recalc_posthoc.py`）；测试集上的表现见 `experiments/vag-final-test/`。
