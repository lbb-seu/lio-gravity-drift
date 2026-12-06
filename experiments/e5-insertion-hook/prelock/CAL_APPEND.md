# ΔR_cal 锁定追加（E4 / E5 共用）

- 锁定日期：2026-12-06（主机：9950x）
- 基准序列：Beltway1 全段（开发集），即 E3+ 的 X 扰动检验（`e3p_x.json`）所用基准值。

## 1. 数值（旋转矩阵与四元数）

### 旋转矩阵 $\Delta R_{\text{cal}} \in SO(3)$

```
[[ 0.999949778437848, -0.008477440277261, -0.005345428743046],
 [ 0.008466900377659,  0.999962172413206, -0.001991316313476],
 [ 0.005362107803497,  0.001945957093817,  0.999983730393096]]
```

### 四元数（xyzw）

```
[0.000984331187, -0.002676919043, 0.004236140403, 0.999986960070]
```

（对应正交性检验 $\|R^T R - I\|_F < 10^{-15}$，$\det(R) = +1$。）

## 2. 作用方向约定（无需取逆）

在接口公式

$$u^M_k = \hat{R}_{ML,k}\,\Delta R_{\text{cal}}\,R_{\text{gt},k}^T\,e_z$$

中，**直接使用 $\Delta R_{\text{cal}} = X$，无需取逆**。理由如下：

1. **手眼标定定义**：`scripts/analysis/e3_predict_x.py` 中 `hand_eye(R_imu, R_gt)` 以 1 s 相对旋转向量求解 Kabsch 问题 $\min_X \sum \|a_I - X a_G\|^2$，因此 $X$ 将真值机体系（`refsys`，记为 $G$）下的向量映射到 IMU/LiDAR 系（`m300/Ouster`，记为 $I \approx L$），即 $v^L = X v^G$。
2. **公式链路一致**：$R_{\text{gt},k}^T e_z$ 将调平真值世界系 $W$ 的竖直向上单位向量 $e_z$ 变到真值机体系 $G$；左乘 $\Delta R_{\text{cal}} = X$ 变到 LiDAR 系 $L$；再左乘 $\hat{R}_{ML,k}$ 变到地图系 $M$。
3. **静止比力物理核验**：Beltway1 首 500 帧静止段，`m300` 比力方向 $u_{\text{imu}}$ 与 $M R_{\text{gt},0}^T e_z$ 的夹角误差为：
   - $M = I$：总夹角 `0.2876°`（俯仰残差 `+0.2862°`）；
   - $M = X$：总夹角 `0.0962°`（俯仰残差 `-0.0310°`，有效消除俯仰偏差）；
   - $M = X^T$：总夹角 `0.6214°`（俯仰残差 `+0.6044°`，偏差翻倍）。

## 3. 来源文件与生成脚本

- **生成脚本**：`scripts/analysis/e3_predict_x.py`（函数 `hand_eye`），与 `scripts/analysis/e2_g2_nees.py` 同源（Kabsch 1 s 相对旋转轴手眼标定，阈值 `|a_G| > 2°`，步长 2 帧）。
- **输入数据**：
  - LIO 位姿：`outputs/e3/C0/Beltway1/rep1/states.csv`（列 38:42 四元数 xyzw，扫描终点时间列 1）；
  - 真值位姿：Beltway1 调平真值（由 `scripts/odyssey/eval_odyssey.py` 的 `load_gt_leveled` 加载）。
- **既有结果文件**：`experiments/e3-drift-law/e3p_x.json`（`cases.baseline.X_hand_eye_deg`），与 `experiments/e3-drift-law/e3a_rep1.json` 一致。
- **重复一致性**：`C0/Beltway1/rep{1,2,3}` 算得的旋转向量分别为 `[+0.1128, -0.3068, +0.4854]°`、`[+0.1147, -0.3029, +0.4722]°`、`[+0.1131, -0.3071, +0.4791]°`，横滚/俯仰差异 `< 0.004°`。

## 4. Roll / Pitch / Yaw 分量与 `gt-pitch-offset` 一致性核对

- **ZYX 欧拉角（roll, pitch, yaw）**：`+0.1115°`, `-0.3072°`, `+0.4851°`
- **旋转向量 $\log(\Delta R_{\text{cal}})$**：`[+0.1128°, -0.3068°, +0.4854°]`
- **与 `experiments/gt-pitch-offset/REPORT.md` 核对**：
  - `gt-pitch-offset/REPORT.md` 报告 Beltway1 上 Ouster/m300 相对 refsys 存在刚性俯仰偏差（低头为正）：地面法向 `+0.331°`（95% CI `[+0.301, +0.365]°`）、静止比力 `+0.307°`（滚转 `-0.011°`）、陀螺手眼标定 `+0.296°`（滚转 `-0.10°`），总体区间 `0.30–0.40°`。
  - 在右手法则（x 前、y 左、z 上）下，L 相对 G 低头 `+0.307°` 对应 $R_{GL} = R_y(+0.307^\circ)$，从而 $\Delta R_{\text{cal}} = R_{LG} = R_y(-0.307^\circ)$，其 pitch 分量为 **`-0.3072°`**，符号与量级均与 `gt-pitch-offset/REPORT.md` 完全一致（同时 roll `+0.1115°` 与陀螺手眼 `-0.10°` 符号相反、量级一致）。
  - 注：E2 G5（`outputs/e2/Beltway1/calibration_v3/calibration_summary.json`）通过点到面网格搜索得到 `ext_roll=-0.10°, ext_pitch=+0.23°, ext_yaw=-0.20°`（其定义为 $R_{GL}$ 方向，与本文件 $R_{LG}$ 互为逆），与手眼标定在俯仰/滚转方向一致。
