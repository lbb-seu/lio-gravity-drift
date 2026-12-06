# Odyssey 真值外参冻结方案（Plan B / final）

- 冻结日期：2026-12-06（主机：9950x）
- 算子路径：`scripts/odyssey/calib_gt_extrinsic.py`（`--version final`）
- 算子 sha256：`7f23b12715aa52909c483df9133baa86dfd7ee47686d1a03349e1e9b85a4596e`
- 冻结 Rig 文件：`configs/eval/odyssey_rig_ouster_m300.json`（sha256：`78708a07ff8003756ffe57de01e97e52ffc8140cc503d45c50c0be60804d3931`）
- 评测配置文件：`configs/eval/odyssey_gt_cal.json`（开发集；旧版备份：`odyssey_gt_cal_v1_beltway1_lio.json`、`odyssey_gt_cal_v2_refimu.json`）

## 1. 最终方案（方案 B）

$$\Delta R_{\text{eval}}(\text{seq}) = R_{\text{rig}}(\text{Ouster}\leftarrow\text{m300}) \cdot R_{\text{seq}}(\text{m300}\leftarrow\text{pose})$$

约定方向：$v^{\text{Ouster}} = \Delta R_{\text{eval}}\,v^{\text{pose}}$，位姿映射 $R_{\text{est,pose}} = R_{\text{est,Ouster}}\,\Delta R_{\text{eval}}$，平移不变。全程零 LIO 依赖，所有算法共用同一 $\Delta R_{\text{eval}}(\text{seq})$。

- **刚性支架外参 $R_{\text{rig}}(\text{Ouster}\leftarrow\text{m300})$**：基于开发集两条序列的 v3（零里程计点到面 ICP + 陀螺手眼）结果（`outputs/eval_fix/calib_v3_{Beltway1,ParkingGarage1}.json`），在 $\mathfrak{so}(3)$ 切空间按 bootstrap 方差倒数（$\sigma_{\text{OP}}^2 + \sigma_{\text{MP}}^2$）逐轴加权合并后一次冻结。
  - 冻结值（ZYX RPY）：`[+0.009338, -0.018521, +0.381650]°`（合并标准差 `[0.0036, 0.0036, 0.0441]°`；PG1 偏航权重 82.6%）。
- **逐序列外参 $R_{\text{seq}}(\text{m300}\leftarrow\text{pose})$**：以 LiDAR 时间戳取 1.0 s 窗（步长 2 帧、容差 ±0.15 s，剔除阶跃帧 ±1.0 s，筛选转角 $>2.0^\circ$），做真值质量过滤剔除 $|\log(\Delta R_{\text{ref}}^T \Delta R_{\text{pose}})| > 0.1^\circ$ 的窗后，对 `m300` 陀螺积分与真值位姿相对旋转求解去中心化 Kabsch（联合消去常值陀螺零偏）。

## 2. 历史版本弃用原因

- **v1（`odyssey_gt_cal_v1_beltway1_lio.json`）**：依赖 Beltway1 的 LIO 输出轨迹且未去中心化，存在评测循环性并混入 LIO 航向漂移，已弃用。
- **v2（`odyssey_gt_cal_v2_refimu.json`）**：仅标定了 `m300←refsys`，参考系错误（`m300` 系 ≠ LIO 输出的 `Ouster` 点云系，缺失约 +0.38° 刚性偏航安装角），已由 `final` 取代。
- **v3（`--version v3` 纯 ICP）**：单序列点到面 ICP 在高速平路（Beltway1）偏航病态且受锥形畸变俯仰偏置影响，未通过资格门，仅保留用于标定冻结 `R_rig` 及旁证。

## 3. 资格门与测试集兜底规则

以下资格门写死在算子代码中，作用于 $R_{\text{seq}}(\text{m300}\leftarrow\text{pose})$：
1. 转弯窗数 `n_turn_windows >= 100`；
2. 前后半段差 `half_diff_deg <= 0.2°`；
3. 200 次 bootstrap 偏航标准差 `bootstrap_yaw_std_deg <= 0.1°`；
4. 静止比力残差 `static_residual_deg <= 0.25°`；若序列无持续 ≥ 5.0 s 的静止段（速度 < 0.05 m/s），该门记为“无静止段、免检”，不算失败。

**测试集兜底规则**：若某测试集序列不过门（`qualified: false`），该序列**只报告外参不变的指标（4-DoF Z/XY、SE(3) ATE）和官方原始 RPE（`--gt-cal none`），不报告修正口径的局部指标**。**不得临时修改算子或放宽资格门**。

## 4. 开发集标定结果（final / Plan B）

| 序列 | 资格门 | 转弯窗数 | 前后半段差 (°) | boot 偏航 std (°) | 静止残差 (°) | $R_{\text{seq}}$ RPY (°) | 合成 $\Delta R_{\text{eval}}$ RPY (°) |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| Beltway1 | PASS | 359 | 0.0671 | 0.0208 | 0.0231 | +0.0287 / -0.3031 / -0.1543 | +0.0381 / -0.3216 / +0.2273 |
| ParkingGarage1 | PASS | 703 | 0.0563 | 0.0309 | 0.1088 | +0.0393 / -0.3035 / -0.0809 | +0.0486 / -0.3221 / +0.3007 |

## 5. 外参封箱声明

**之后不再修改，测试集只运行一次。**
