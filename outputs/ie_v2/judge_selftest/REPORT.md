# IE-v2 判定脚本自检报告（`judge_ie_v2.py` + `g5_revisit.py` + `run_iev2_batch.py`）

- **主机**：9950x（容器 `lio-lab`，`/project`）
- **日期**：2026-12-07
- **被测脚本**：
  - `scripts/ie_v2/run_iev2_batch.py`
  - `scripts/ie_v2/judge_ie_v2.py`
  - `scripts/ie_v2/g5_revisit.py`
- **自检输入（只读）**：
  - `outputs/ie3s/`（IE3S 批次输出）与对照基准 `outputs/ie3s/verdict_summary.md`、`outputs/ie3s/verdict.json`
  - `outputs/ie_v2/t0b/t0b_results.json`（`b_g` 真值）
  - `experiments/ieskf-redesign/prelock/PRELOCK_IEV2.md` 与 `PRELOCK_IEV2.sha256`
- **自检产物**：
  - `outputs/ie_v2/judge_selftest/verdict.json`
  - `outputs/ie_v2/judge_selftest/verdict_summary.md`
  - `outputs/ie_v2/judge_selftest/g5_ie3s_trial.json`
  - `outputs/ie_v2/judge_selftest/REPORT.md`（本报告）

---

## 1. IE3S 同名判据逐项比对（要求误差 `< 0.1%`）

使用 `judge_ie_v2.py --in-root /project/outputs/ie3s --out-dir /project/outputs/ie_v2/judge_selftest --ie-prefix IE3S --prelock-md /project/experiments/ieskf-redesign/prelock/PRELOCK_IE3S.md --prelock-sha /project/experiments/ieskf-redesign/prelock/PRELOCK_IE3S.sha256 --g5-report-only` 重算 `outputs/ie3s/` 全部指标，并与 `outputs/ie3s/verdict_summary.md` / `outputs/ie3s/verdict.json` 逐项比对。

- **汇总表 100 项数值**（10 个公共配置组 × 10/11 项指标：Z、XY、100m RPE、t≥5s Z/RPE/首段、tilt_max、运动段 P90、NEES 中位/均值、max‖Δrot‖）：**最大相对误差 `0.000000%`（0 项非零差）**。
- **PG1 纯 RLG 姿态参考表 11 项数值**（`C0_main_PG`、`C0_ie_PG`、`IE3S_PG` 的 RLG RPE/首段/GT RPE/NEES）：**最大相对误差 `0.000000%`（0 项非零差）**。
- **全部 17 项 IE3S 判据逐项比对**：

| 组 | 判据 ID | `outputs/ie3s/verdict_summary.md` | `judge_ie_v2.py` 重算值 | 相对误差 | PASS/FAIL 一致 | 备注（PRELOCK_IEV2 归类） |
| --- | --- | --- | --- | ---: | :---: | --- |
| P0 | `P0_unit` | `max_jac=7.67e-10, bit_id=True` (PASS) | `max_jac=7.67e-10, bit_id=True` (PASS) | 0.0000% | 一致 | 硬门 |
| P0 | `P0_C0_ie_M_Z` | `7.3813 vs 7.3867 (0.07%)` (PASS) | `7.3813 vs 7.3867 (0.07%)` (PASS) | 0.0000% | 一致 | 硬门 |
| P0 | `P0_C0_ie_M_XY` | `0.6700 vs 0.6503 (3.02%)` (PASS) | `0.6700 vs 0.6503 (3.02%)` (PASS) | 0.0000% | 一致 | 硬门 |
| P0 | `P0_C0_ie_PG_Z` | `0.4537 vs 0.4530 (0.15%)` (PASS) | `0.4537 vs 0.4530 (0.15%)` *(p0_pg1_diag)* | 0.0000% | — | PRELOCK_IEV2 P0 仅列 Beltway1-M，PG1 记为诊断项 |
| P0 | `P0_C0_ie_PG_XY` | `0.2050 vs 0.2050 (0.00%)` (PASS) | `0.2050 vs 0.2050 (0.00%)` *(p0_pg1_diag)* | 0.0000% | — | 同上 |
| G1 | `G1_Z` | `0.5697 m` (PASS) | `0.5697 m` (PASS) | 0.0000% | 一致 | 硬门 |
| G1 | `G1_tilt` | `1.3630 deg` (FAIL) | `1.3630 deg` (FAIL) | 0.0000% | 一致 | 硬门 |
| G1 | `G1_RPE` | `0.3313 m (0.8873x)` (PASS) | `0.3313 m (0.8873x)` (PASS) | 0.0000% | 一致 | 硬门 |
| G1 | `G1_XY` | `0.6003 m (0.8960x)` (PASS) | `0.6003 m (0.8960x)` (PASS) | 0.0000% | 一致 | 硬门 |
| G1 | `G1_NEES` | `med=0.9869 (mean=1.4440)` (PASS) | `med=0.9869 (mean=1.4440)` *(只报告)* | 0.0000% | — | PRELOCK_IEV2 转为只报告 |
| G2 | `G2_P90` | `0.2211 deg` (PASS) | `0.2211 deg` (PASS) | 0.0000% | 一致 | 硬门 |
| G2 | `G2_Z` | `0.7202 m` (PASS) | `0.7202 m` (PASS) | 0.0000% | 一致 | 硬门 |
| G2 | `G2_NEES` | `med=2.0782 (mean=2.1282)` (FAIL) | `med=2.0782 (mean=2.1282)` *(只报告)* | 0.0000% | — | PRELOCK_IEV2 转为只报告 |
| G4 | `G4_drot` | `0.0377 deg` (PASS) | `0.0377 deg` (PASS) | 0.0000% | 一致 | 硬门 |
| G4 | `G4_Z_t5` | `0.2168 m (0.8563x)` (PASS) | `0.2168 m (0.8563x)` (PASS) | 0.0000% | 一致 | 硬门（IE-v2 中自动取 `min(C0_ie, C0_ie_warm)`） |
| G4 | `G4_RPE_t5` | `0.4528 m (1.5263x)` (FAIL) | `0.4528 m (1.5263x)` (FAIL) | 0.0000% | 一致 | 硬门（同上） |
| G4 | `G4_RPE_seg0_t5` | `0.0730 m (0.3452x)` (PASS) | `0.0730 m (0.3452x)` (PASS) | 0.0000% | 一致 | 硬门（同上） |

> 结论：全部同名判据与汇总指标误差均为 **`0.0000%`（远低于 `0.1%` 门槛）**，且 IE-v2 新增报告项（T0b 真值口径 `‖δb_g,eff‖`、`100 m |bend_z|` 与 PG1 第 2 段、`NEES_raw/NEES_eval`、E 场景 15 种子单种子峰值、PG1 `R_rlg` `max|e_W|`）均在 `judge_selftest/verdict_summary.md` 正常产出。其中 PG1 第 2 段 `bend_z`（`R_rlg` 参考）`IE3S_PG = -0.7664 m`、`C0_ie_PG = -0.3620 m`，二者之差 `-0.4044 m` 与离线回放 T0e 的 `-0.4014 m` 吻合至 `3 mm`。

---

## 2. G5 回访双层门试算（`IE3S_PG` 与 `C0_ie_PG`，只报告数值，不作判定）

### 2.1 `η_k` 与双层地面分裂厚度口径说明

`experiments/ieskf-redesign/IE_V2_DESIGN_FINAL2_carbon.md` 仅引用了 `η_k < 0.15` 持续 `≥ 15 s` 与"层间重叠区"，未在该文档内给出 `η_k` 的显式数学公式。本实现沿用同仓库 `experiments/vag-xy-degradation/reviews/04_neon_theory.md`（"新体素入图接收率 `η_k ∈ [0,1]`"）与 `IE_V2_DESIGN_FINAL_carbon.md`（"新点入图率 `η_k < 0.15`"）定义：

1. **地图重建与 GT 对齐**：读取 LIO `trajectory.tum`（按扫描中点 `t_scan + 0.05 s` 在 SE(3) 上插值）叠加原始 Ouster `.bin` 点云重建地图，并采用与 `eval_odyssey.py` 一致的全局刚体 yaw-4DOF 对齐（`states.csv` 首帧重力调平 `R_level_est` + `align_yaw_xyz`）。
2. **`η_k` 定义**：在 FAST-LIO2 地图分辨率 `v_map = 0.5 m`（点距 `[2.0, 30.0] m`）下，按时间顺序遍历扫描（默认 2 Hz，`scan_stride=5`），记录每个体素首次观测的 `(t_first, s_first)`。对第 `k` 帧，若体素已被早期航段观测且满足 `t_k - t_first ≥ 15.0 s` **且**累计里程差 `s_k - s_first ≥ 30.0 m`（排除原地静止等待），计入旧图重访体素 `n_old`，则：
   $$\eta_k = 1 - \frac{n_{\text{old}}}{|V_k|}$$
   对 `η_k` 做 5 点中值滤波以抑制单帧遮挡毛刺，提取连续 `η_k < 0.15` 持续 `≥ 15 s` 的重访区间。为防止某算法产生 `>0.3 m` 严重双层分裂时自身 `0.5 m` 体素错位抬高自身 `η_k`、导致与 C0 的重访 RPE 窗口不一致，同时基于 GT 位姿 + 原始点云计算序列的**规范重访窗**（PG1 为 `[181.0, 216.0] s`，35 s，对应螺旋车库下行重访段，>110 m 弧长），使 IE 与 C0 在同一物理重访段上对齐比较；并同步报告各运行自身重建地图的 `η_k` 统计。
3. **双层地面分裂厚度**：在 GT 对齐地图上提取地面带点云（机体系水平距 `[2.0, 15.0] m`、`z_lidar ∈ [-2.5, -0.8] m`），按 `1.0 m × 1.0 m` XY 网格分柱，柱内沿 Z 按 `1.5 m` 间距聚类以隔离不同楼层（车库层高 ~3 m）而保留同层双层分裂。对同时包含旧航段（`≥15` 点）与新航段（`≥15` 点，`Δt ≥ 15 s` 且 `Δs ≥ 30 m`）的重叠地面单元，对旧航段点做 PCA 拟合朝上法向 `n_v`（要求 `n_v[2] ≥ 0.85`、法向 RMS `≤ 0.08 m`、特征值比 `λ_0/λ_1 ≤ 0.05`），统计 `|median(d_new) - median(d_old)|`；以规范重访区内所有有效重叠地面体素的中位数作为主指标（同时报告均值、P90、P95、最大值及全重叠区统计）。
4. **重访段 100 m RPE**：沿用 `scripts/step1/metrics_step1.py` 的 `load_eg` + `rpe_100m(..., delta=100.0)` 口径，截取规范重访窗 `[181.0, 216.0] s` 计算（同步报告 PG1 纯 `R_rlg` 参考版）。

### 2.2 PG1 试算数值（3 次重复均值，只报告，不作判定）

| 配置 | 规范重访窗 (s) | 自身重建 `η_k<0.15` 区间 (s) | 重访区有效重叠地面体素数 | 双层分裂厚度中位 (m) | 双层分裂厚度均值 (m) | 双层分裂厚度 P90 (m) | 重访段 100m RPE (GT, m) | 重访段 100m RPE (RLG, m) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C0_ie_PG` | `[181.0, 216.0]` | `[159.05, 217.55]` | 835 | `0.0035` | `0.0173` | `0.0079` | `0.0769` | `0.0625` |
| `IE3S_PG` | `[181.0, 216.0]` | 无（因 0.45 m 垂向错位致自身 `min η_k=0.081` 未连续达 15 s） | 829 | `0.4540` | `0.4498` | `0.4926` | `0.1303` (`1.694x` C0) | `0.1240` (`1.984x` C0) |

### 2.3 Beltway1 负对照检验（单次 `IE3S_M/rep1`）

- `has_revisit = False`（GT 规范 `min η_k = 0.8192`，运行自身 `min η_k = 0.7515`，`frac(η_k < 0.15) = 0.0`），确认 Beltway1 的 `[155, 180] s` 静止等待段不会被误判为重访区。

---

## 3. `run_iev2_batch.py --dry-run` 校验结果

- 总作业数：**78 路**，同批交错排布，`SLOT_MAX` 默认 **8**：
  - `ws_final`（6 路）：`C0_main_M` (3)、`C0_main_PG` (3)；
  - `ws_iev2`（72 路）：`C0_ie_M` (3)、`IEV2_M` (3)、`IEV2_noTheta_M` (3)、`IEV2_cold_M` (3)、`C0_ie_PG` (3)、`C0_ie_warm_PG` (3)、`IEV2_PG` (3)、`IEV2_noTheta_PG` (3)、`IEV2_cold_PG` (3)、`C0_ie_E` (15)、`IEV2_E` (15)、`IEV2_noTheta_E` (15)。
- 预锁校验：`PRELOCK_IEV2.md` sha256 = `7b1d366dd780dd29d3e7a3ee286665bf899167314b3a906a7956e623a89555d0`，与 `PRELOCK_IEV2.sha256` **匹配（`match=True`）**。
- E 场景 15 个种子注入 IMU 清单（`outputs/tr/data/seed_{11..55}`、`outputs/ie2/data/seed_{66..165}`）：**15/15 sha256 全部通过**。
- PG1 温启动叠加规则：`C0_ie_warm_PG` 叠加 `configs/ie_v2/pg1_warm.yaml` -> `imu/warm_bg`；`IEV2_PG` 与 `IEV2_noTheta_PG` 叠加 `configs/ie_v2/pg1_warm.yaml` -> `ie/warm_bg_rad_s`（含 `ie/warm_sigma_dph=15.0`）；`C0_main_PG`、`C0_ie_PG` 保持未叠加冷基线以支持 P0 与 G4 保守基准 `min(C0_ie, C0_ie_warm)`；`IEV2_cold_{M,PG}` 设 `ie/cold_start=true` 且不叠加 `warm_bg`。
- 注：因 IEV2-A 尚在实现 C++，`configs/ie_v2/*.yaml` 与 `/project/ws_iev2/devel/lib/fast_lio/fastlio_mapping` 尚未生成，`--dry-run` 已在不触碰 `wt_iev2`/`ws_iev2` 的前提下完成清单与校验验证；正式运行将在启动前自动校验并记录两份二进制与 `pg1_warm.yaml` 的 sha256。
