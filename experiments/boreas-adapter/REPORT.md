# Boreas-RT 适配与冒烟（关卡 0 · T2）

- 日期：2026-12-05
- 序列：`boreas-2024-12-04-14-28`（tunnel，约 2.0 km，285 s）
- 定位：Boreas-RT 只做跨数据集**冻结测试**（ADR-0002）。本次只验证格式和能否跑通，所有参数沿用 Odyssey 开发集上冻结的配置，**不据此调参**。
- 方案：Claude 与 Gemini Neon 共同设计；Neon 审核了实现路线并有条件同意；Claude 核对其意见后执行。

## 1. 适配路线

1. **视图目录**：`scripts/boreas/make_view.py` 生成 `/mnt/sata/datasets/boreas-rt-view/<seq>/`，按 Odyssey 的目录布局存放，tunnel 只有约 8 MB，不复制点云。内容如下：
   - 帧起点时间戳：Boreas 原始帧以扫描中点命名，加上该帧最小的 `dt` 得到起点；
   - IMU：DMU41，默认用官方补齐版 `dmu_imu_infilled.csv`，旋转到 LiDAR 轴向；
   - 真值：Applanix `lidar_poses.csv` 用线性插值和 SLERP 插到帧起点，再转成相对首帧；
   - `gravity_up.txt`：ENU 的"上"方向在首帧系下的表示。
   - IMU 或真值没有覆盖到的帧直接丢弃（tunnel 丢了 2 帧）。
2. **共享读取器**：`scripts/common/scan_io.py`。Odyssey 的点云照原样读取；Boreas 视图读原始 Alpha-Prime 帧，把逐点时间（相对中点 ±51.7 ms）平移成相对帧起点的非负纳秒，列布局和 Odyssey 一致。
3. **现有脚本只做最小改动**：
   - 播放器、KISS-ICP、RKO-LIO、T1 工具：读点云的那一行改走 `scan_io`；
   - 播放器：显式区分 Boreas 视图；发布时刻改为 `max(100 ms, 本帧最大点时间)`；
   - RKO-LIO：只传 `extrinsic_lidar2base` 平移 0.28 m，避免对陀螺求差分把噪声放大；
   - 评测器：如果存在 `gravity_up.txt` 就直接使用。
   - 验证：同一 Odyssey 帧分别用旧、新播放器生成消息，逐字节一致（抽查 3 帧）。
4. **配置**：`configs/boreas/{fastlio2_boreas,vag_v2_lam050_boreas}.yaml` 分别复制自 `configs/step1/{C0_base,L050}.yaml`，只把 `extrinsic_T` 改成 `[0,0,0.28]`。

## 2. Stage 0（不跑 LIO，`scripts/boreas/check_view.py`）：PASS

| 检查 | 结果 |
|---|---|
| 帧间隔 / 扫描时长 | 0.1036 s / 103.3–113.8 ms，每帧最后一个点都是最晚的点（抽查 305 帧） |
| IMU | 57077 个样本，最大间隔 5 ms。原始版有 4 处超过 50 ms 的断档，最长 0.3 s，所以默认用补齐版 |
| 起步静止 / 静止比力模长 | 4.57 s / 9.795 m/s² |
| 静止重力：IMU 比力与真值"上"方向的夹角 | 0.75°（判据 < 1°）。待验证：可能来自官方 `T_applanix_lidar` 没有标定的 roll/pitch 加上零偏 |
| 陀螺与 Applanix `angvel`（LiDAR 轴） | z：相关 0.9996、斜率 0.999；x/y：相关 0.98、斜率 0.97–0.98 |
| 欧拉角约定 | 16 种候选中按"速度方向一致 + 静止重力"实测选出 `R_enu_lidar = (Rz(h)Ry(p)Rx(r))ᵀ` |

## 3. 冒烟结果（tunnel 全程，回放 1.0×，单次）

| 算法 | 覆盖率 | 4-DoF Z RMSE / 终点 (m) | 4-DoF XY RMSE (m) | SE(3) ATE (m) | tilt_drift RMS / 终点 (°) | tilt_abs RMS (°) |
|---|---:|---:|---:|---:|---:|---:|
| FAST-LIO2 | 99.9% | 5.32 / −12.4 | 1.24 | 1.79 | 1.17 / 1.45 | 1.10 |
| VAG（λ=0.5，冻结） | 99.9% | **1.36 / −3.0** | 2.58 | 2.57 | 1.75 / **0.07** | 1.77 |
| KISS-ICP | 100% | 8.84 / −21.0 | 1.85 | 2.27 | 1.27 / 1.67 | 1.27 |
| RKO-LIO（默认） | 100% | 6.80 / −15.3 | 0.65 | 1.19 | 0.97 / 1.21 | 0.97 |

- 全部跑通：没有 NaN，RKO-LIO 没有丢帧，播放器 `eff_rate = 1.00×`，结束后没有残留进程。前 300 帧单独跑的冒烟也全部通过。
- **观察**（只记录，不调参）：
  - 在约 2 km 的 tunnel 上，三个基线的高程都在漂，终点误差 −12 到 −21 m，现象与 Odyssey 一致。
  - VAG 把 4-DoF Z RMSE 从 5.3 m 降到 1.4 m，终点倾角回到 0.07°。
  - 但 VAG 的水平 XY 从 1.24 m 变差到 2.58 m，tilt_drift 的 RMS 也比基线大（1.75° 对 1.17°），说明序列中段有较大的倾角偏离。这和 Odyssey `HighwayTunnel2` 上"隧道内 XY 变差"的现象一致，原因待关卡 0 第 4 项的诊断，不得据此调参。
- 尚未计算 `100 m RPE` 与官方口径指标；正式结果要等冻结后，每组重复 3 次再报。

## 4. 未完成与待验证

1. skyway、freeway 的视图和冒烟：freeway 还在下载。生成每条序列的视图后都要先过 Stage 0；不同采集日期的外参是否一致，需要逐条序列核对。
2. 在 Boreas 上用 T1 方法核查 LiDAR↔真值的俯仰/横滚偏差，与 0.75° 的静止重力夹角对照。
3. 0.28 m 杆臂：FAST-LIO2、VAG、RKO-LIO 输出的是 IMU 原点的位姿，真值是 LiDAR 原点的。按 Neon 的估算，对 Z 的影响是毫米级，对 XY 小于 3 cm，目前没有修正，待在评测器中补上。
4. DLIO 在 Boreas 上的配置（`baselink2lidar` 平移 0.28 m）没有做，这次冒烟不涉及 DLIO。

## 5. 复现

```bash
P=ws_rko/venv/bin/python; S=/mnt/sata/datasets/boreas-rt; V=/mnt/sata/datasets/boreas-rt-view
$P -I scripts/boreas/make_view.py $S/boreas-2024-12-04-14-28 $V/boreas-2024-12-04-14-28
$P -I scripts/boreas/check_view.py $V/boreas-2024-12-04-14-28
scripts/boreas/run_smoke.sh boreas-2024-12-04-14-28 0 outputs/boreas-smoke/stage2 1.0   # 宿主机执行，每个任务都经过 slot.sh
```
