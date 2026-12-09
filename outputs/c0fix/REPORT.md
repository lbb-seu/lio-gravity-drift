# Neon IE2-D：上游 IKFoM `1/2` 整除 Bug 对原版 FAST-LIO2 协方差一致性的影响

## 1. 结论（三选一）

**结论：bug 对原版无实质影响。**

修复 `esekfom.hpp` 第 312 行 `MTK::exp(..., seg_SO3, scalar_type(1/2))` → `scalar_type(0.5)` 后，在开发集 `Beltway1`（×3）与 `ParkingGarage1`（×1）同批交错评测中：
- **重力协方差 `σ_g` 完全一致**：Beltway1 终点 `σ_g` 从 `0.0112512°` 变为 `0.0112510°`（相对差 `-0.0018%`），PG1 终点从 `0.0088499°` 变为 `0.0088499°`（`+0.0004%`）；全过程各时刻（`0 s` 至终点）相对差均 `< 0.006%`。
- **姿态协方差与 NEES 无实质改善**：Beltway1 姿态后验标准差中位数 `σ_roll / σ_pitch / σ_yaw` 变化均 `< 0.5%`（约 `0.0019° / 0.0019° / 0.0012°`），倾角 raw NEES 仍高达 `~7.7×10^5`、HP NEES 仍在 `8–23`（PG1 为 `79–97`），重力倾角 NEES 仍在 `1.25×10^4`（PG1 为 `4.67×10^4`）。
- **精度无实质变化**：PG1 上 Z/XY/tilt_drift 完全相等（`0.454 m / 0.205 m / 0.384°`）；Beltway1 上 Z/XY/RPE/tilt_drift 差异均在重复运行随机涨落范围内（Z: `7.338 ± 0.057 m` vs `7.450 ± 0.098 m`，XY: `0.675 ± 0.017 m` vs `0.664 ± 0.025 m`，RPE: `0.3741` vs `0.3746 m`）。
- **该 bug 未参与 FAST-LIO2 的协方差坍缩**。

---

## 2. 实验设置与单处改动证明

- **主机与环境**：`9950x`，容器 `lio-lab`（`/project`），仓库基准 `main@f4efb29`。
- **工作区**：
  - `C0_main`：`/project/ws_final`（冻结二进制，sha256: `b3f8126909710267cb6acae5810755597687914163371794be8ebc6f07358b35`，来源：`outputs/c0fix/binary_sha256.txt`）。
  - `C0_fix`：`/project/wt_c0fix`（分支 `c0-predict-fix`，基于 `f4efb29`）与 `/project/ws_c0fix`（`Release` 模式 `catkin_make -j8`，sha256: `8a76a78a7c015564374ea1292bac10a07af6f2853eb60c475abc0d5985cbf227`，来源：`outputs/c0fix/binary_sha256.txt`）。两者已加入 `.git/info/exclude`，未提交。
- **配置与调度**：两者使用完全相同的配置 `configs/final/c0.yaml`；通过 `scripts/c0fix/run_c0fix_batch.py` 经 `SLOT_MAX=4 /project/scripts/common/slot.sh` 以 `1.5x` 倍速同批交错运行 8 路（`Beltway1 × 3` + `ParkingGarage1 × 1`），8/8 路一次通过健康门控（`rc=0`，`eff_rate=1.5x`，`coverage=99.8%`，`loop_back=0`，来源：`outputs/c0fix/batch_run.log`）。
- **单处改动 diff**（来源：`outputs/c0fix/patch.diff`，`1 file changed, 1 insertion(+), 1 deletion(-)`）：

```diff
diff --git a/algorithms/vag-fast-lio2/FAST_LIO/include/IKFoM_toolkit/esekfom/esekfom.hpp b/algorithms/vag-fast-lio2/FAST_LIO/include/IKFoM_toolkit/esekfom/esekfom.hpp
index 7547584..a19bc86 100755
--- a/algorithms/vag-fast-lio2/FAST_LIO/include/IKFoM_toolkit/esekfom/esekfom.hpp
+++ b/algorithms/vag-fast-lio2/FAST_LIO/include/IKFoM_toolkit/esekfom/esekfom.hpp
@@ -309,7 +309,7 @@ public:
 				seg_SO3(i) = -1 * f_(dim + i) * dt;
 			}
 			MTK::SO3<scalar_type> res;
-			res.w() = MTK::exp<scalar_type, 3>(res.vec(), seg_SO3, scalar_type(1/2));
+			res.w() = MTK::exp<scalar_type, 3>(res.vec(), seg_SO3, scalar_type(0.5));
 		#ifdef USE_sparse
 			res_temp_SO3 = res.toRotationMatrix();
 			for(int i = 0; i < 3; i++){
```

> 注：第 344 行 `S2_state` 处存在同款 `scalar_type(1/2)`，但 FAST-LIO2 中重力导数 `f_S2 ≡ 0`（`seg_S2 = 0`），其 `exp(0)` 恒为 `I`，按任务要求严格只改第 312 行一处。

---

## 3. `states.csv` 列位核实

核实源码 `algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp`（第 658–665、1200–1209 行）与 `include/use-ikfom.hpp`（`state_ikfom` 23 维流形顺序 `pos(3), rot(3), offset_R(3), offset_T(3), vel(3), bg(3), ba(3), grav_S2(2)`），确认 `states.csv` 共 110 列（0-based）：
- `0..8`：扫描时间戳、IMU 数量、特征数、残差等（9 列）
- `9..34` / `35..60`：`pre` / `post` 状态（各 26 列，其中 `post rot` 四元数 `38:42`，`post grav` `51:54`）
- `61..83`：`P_pre` 对角元（23 列），其中 `rot = 64:67`，`grav_S2 = 82:84`
- `84..106`：`P_post` 对角元（23 列），其中 `pos = 84:87`，`rot = 87:90`，`vel = 96:99`，`bg = 99:102`，`ba = 102:105`，`grav_S2 = 105:107`
- `107..109`：`covariance_delta`（3 列）

---

## 4. 精度对比

数据来源：`outputs/c0fix/<seq>/<variant>/rep<k>/{eval.json, official_metrics.json}`，汇总于 `outputs/c0fix/analysis.json`。

### 4.1 汇总表

| 序列 | 变体 | Z RMSE (m) | XY RMSE (m) | RPE 100m (m) | tilt_drift RMS (°) | tilt_drift End (°) | g_tilt_drift End (°) |
|---|---|---:|---:|---:|---:|---:|---:|
| Beltway1 (n=3) | `C0_main` | 7.338 ± 0.057 | 0.675 ± 0.017 | 0.3741 ± 0.0013 | 1.922 ± 0.007 | 2.697 ± 0.015 | 1.440 ± 0.007 |
| Beltway1 (n=3) | `C0_fix` | 7.450 ± 0.098 | 0.664 ± 0.025 | 0.3746 ± 0.0001 | 1.934 ± 0.007 | 2.715 ± 0.0005 | 1.448 ± 0.005 |
| ParkingGarage1 (n=1) | `C0_main` | 0.454 | 0.205 | 0.3071 | 0.384 | 0.801 | 2.547 |
| ParkingGarage1 (n=1) | `C0_fix` | 0.454 | 0.205 | 0.3089 | 0.384 | 0.816 | 2.545 |

### 4.2 逐次运行明细

| Run | Z RMSE (m) | XY RMSE (m) | RPE 100m (m) | tilt_drift RMS (°) | g_tilt_drift End (°) |
|---|---:|---:|---:|---:|---:|
| `Beltway1/C0_main/rep1` | 7.353 | 0.660 | 0.3734 | 1.932 | 1.449 |
| `Beltway1/C0_fix/rep1` | 7.520 | 0.682 | 0.3747 | 1.939 | 1.451 |
| `Beltway1/C0_main/rep2` | 7.400 | 0.699 | 0.3759 | 1.920 | 1.435 |
| `Beltway1/C0_fix/rep2` | 7.312 | 0.629 | 0.3745 | 1.924 | 1.441 |
| `Beltway1/C0_main/rep3` | 7.262 | 0.666 | 0.3729 | 1.914 | 1.435 |
| `Beltway1/C0_fix/rep3` | 7.519 | 0.682 | 0.3746 | 1.939 | 1.451 |

Beltway1 上 `C0_fix/rep2` 的 Z RMSE（7.312 m）低于 `C0_main/rep1` 与 `rep2`，说明两组间 ~0.1 m 的 Z 差异属于 ROS 实时回放下的正常重复运行涨落，而非系统性改善或退化。

---

## 5. 状态协方差与重力 `σ_g` 时间演化

数据来源：`outputs/c0fix/<seq>/<variant>/rep<k>/states.csv`，汇总于 `outputs/c0fix/analysis.json`。

### 5.1 姿态与重力协方差中位数（`t > 30 s`）及终点值

| 序列 | 变体 | `σ_rot_pre` (r/p/y, °) | `σ_rot_post` (r/p/y, °) | `κ_rot` (`P_post/P_pre`) | `σ_g` 中位 (°) | `σ_g` 终点 (°) |
|---|---|---|---:|---:|---:|---:|
| Beltway1 (n=3) | `C0_main` | 0.3611 / 0.3611 / 0.3611 | 0.001903 / 0.001880 / 0.001241 | 2.7×10⁻⁵ | 0.0137974 | 0.0112512 |
| Beltway1 (n=3) | `C0_fix` | 0.3611 / 0.3611 / 0.3611 | 0.001897 / 0.001889 / 0.001241 | 2.7×10⁻⁵ | 0.0137971 | 0.0112510 |
| PG1 (n=1) | `C0_main` | 0.3600 / 0.3599 / 0.3599 | 0.004662 / 0.004223 / 0.003044 | 1.54×10⁻⁴ | 0.0121279 | 0.0088499 |
| PG1 (n=1) | `C0_fix` | 0.3600 / 0.3599 / 0.3599 | 0.004659 / 0.004218 / 0.003051 | 1.53×10⁻⁴ | 0.0121281 | 0.0088499 |

其他状态块（`pos`、`vel`、`b_a`、`b_g`，`rep1` 中位数 `t > 30 s`）同样几乎重合：Beltway1 上 `σ_ba = [0.004001, 0.003998, 0.003546] m/s²`、`σ_bg = [0.003539, 0.003539, 0.003539] rad/s`，两组至小数点后 6 位完全一致。

### 5.2 重力 S2 `σ_g(t)` 时间演化（`rep1`）

| 时刻 | Beltway1 `C0_main` (°) | Beltway1 `C0_fix` (°) | 相对差 | PG1 `C0_main` (°) | PG1 `C0_fix` (°) | 相对差 |
|---|---:|---:|---:|---:|---:|---:|
| `t = 0 s` | 0.181185 | 0.181185 | +0.0000% | 0.181185 | 0.181185 | +0.0000% |
| `t = 5 s` | 0.132033 | 0.132033 | -0.0000% | 0.131958 | 0.131958 | +0.0000% |
| `t = 10 s` | 0.130693 | 0.130693 | +0.0000% | 0.102176 | 0.102178 | +0.0017% |
| `t = 30 s` | 0.036362 | 0.036362 | +0.0007% | 0.023453 | 0.023454 | +0.0008% |
| `t = 60 s` | 0.027030 | 0.027031 | +0.0054% | 0.016000 | 0.016000 | +0.0002% |
| `t = 120 s` | 0.014456 | 0.014457 | +0.0016% | 0.012341 | 0.012342 | +0.0017% |
| `t = 180 s` | 0.013091 | 0.013092 | +0.0030% | 0.010153 | 0.010154 | +0.0005% |
| `end` | 0.011251 | 0.011251 | +0.0014% | 0.008850 | 0.008850 | +0.0004% |

两条 `σ_g(t)` 坍缩曲线在 5 位有效数字内完全重合。

---

## 6. 倾角 NEES 对比

数据来源：`outputs/c0fix/analysis.json`（复现 `scripts/analysis/e2_g2_nees.py`、`scripts/analysis/e3_nees_g.py` 与 `scripts/ie/judge_ie.py` 口径）。

| 序列 | 变体 | `e2` Roll Raw NEES (med) | `e2` Pitch Raw NEES (med) | `e2` Roll HP NEES (med) | `e2` Pitch HP NEES (med) | `e3` 重力倾角 NEES (med) | `ie`-style 2D 倾角 NEES (med) |
|---|---|---:|---:|---:|---:|---:|---:|
| Beltway1 (n=3) | `C0_main` | 763,340 ± 916 | 759,415 ± 8,796 | 8.80 ± 0.53 | 19.53 ± 0.41 | 12,432 ± 69 | 582.5 ± 7.3 |
| Beltway1 (n=3) | `C0_fix` | 778,170 ± 6,371 | 778,327 ± 6,185 | 8.28 ± 0.39 | 22.90 ± 0.32 | 12,554 ± 39 | 593.9 ± 4.2 |
| PG1 (n=1) | `C0_main` | 814 | 1,673 | 89.40 | 86.50 | 46,716 | 14.9 |
| PG1 (n=1) | `C0_fix` | 822 | 1,653 | 97.40 | 79.45 | 46,733 | 14.9 |

在所有口径下，修复 bug 后 NEES 均停留在与原版相同的数量级（且未向理想值 1 靠近）。

---

## 7. 机理分析：为何该 Bug 对原版几乎无影响？

1. **正交旋转保各向同性，且预测协方差由各向同性陀螺过程噪声主导**：在每帧 0.1 s 的 LiDAR 扫描间隔内，上一帧的姿态后验方差 `P_post_rot ≈ (0.0019°)²` 仅为本次 IMU 预测后 `P_pre_rot ≈ (0.361°)²` 的 `κ ≈ 2.7×10⁻⁵`（Beltway1）或 `1.5×10⁻⁴`（PG1）。也就是说，`P_pre_rot` 中超过 `99.98%` 来自各向同性陀螺过程噪声 `Q_g`（`gyr_cov = 0.1`）。对于各向同性矩阵 `σ² I`，乘以正交旋转矩阵 `R_step = exp(-ω·dt)` 满足 `R_step (σ² I) R_step^T ≡ σ² I`，因此用 `I` 替代 `exp(-ω·dt)` 对 `P_pre_rot` 几乎没有数值影响（实测 `0.361058°` vs `0.361057°`）。
2. **协方差坍缩由观测更新而非预测旋转驱动**：每帧 LiDAR IEKF 更新将姿态协方差压缩 4 个数量级（`κ ~ 10⁻⁵`），并经由 `g` 与 `b_a` 的耦合与大量未建模相关的平面点残差把 `σ_g` 压到 `0.011°`（Beltway1）/ `0.0088°`（PG1）。`F_x1` 中的姿态小角度旋转缺失既不放大也不缩小特征值，因此不参与协方差坍缩。

---

## 8. 产物索引

- 单处改动 diff：`outputs/c0fix/patch.diff`
- 二进制校验：`outputs/c0fix/binary_sha256.txt`
- 批处理脚本：`scripts/c0fix/run_c0fix_batch.py`
- 分析脚本与汇总 JSON：`scripts/c0fix/analyze_c0fix.py`、`outputs/c0fix/analysis.json`
- 8 路原始运行输出：`outputs/c0fix/{Beltway1,ParkingGarage1}/{C0_main,C0_fix}/rep*/`
