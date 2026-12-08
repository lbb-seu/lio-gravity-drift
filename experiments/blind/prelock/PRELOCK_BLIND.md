# PRELOCK_BLIND：IE-v2 一次性盲测

状态：锁定后只可追加。用户于 2026-12-08 批准本计划，并授权准备工作审核通过后直接执行到底。锁定时，任何盲测序列都还没有用 IE-v2 或本批 C0 跑过，也没有计算过任何 GT 精度指标。

## 冻结对象
- **二进制**：`ws_iev2/devel/lib/fast_lio/fastlio_mapping`，sha256 `677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`，即 `ie-v2@12ea443`。副本在 `outputs/ie_v2/frozen/`。C0（`ie/enable=false`）使用同一个二进制，开发集已证明它与 main 逐位一致。
- **算法常数**：沿用 `configs/ie_v2/iev2.yaml`，一律不改：W=7、σ_vsm、σ_gz、acc_cov=0.25、q_Θ、v_static、vel_window、norm_gate、σ_c=3°、σ_rot_xy、warm_sigma=15 °/h。
- **IMU 器件参数**：按开发集同一公式，从各 IMU 官方数据手册推导，见下表（推导与条款见 `outputs/blind/prep/imu_params/REPORT.md`）。

  | 器件（数据集） | gyr_cov | b_gyr_cov_xy | b_gyr_cov_z | b_acc_cov | init_sigma_ba (mg) |
  |---|---|---|---|---|---|
  | m300（Odyssey） | 1.9039e-9 | 1.4e-12 | 3.92e-14 | 3.208e-9 | 0.51 |
  | DMU41（Boreas） | 3.385e-11 | 1.4e-12（地球自转下限） | 1.567e-15 | 1.155e-9 | 1.70 |
  | ICM-20948（Newer College） | 6.854e-8 | 4.231e-10 | 4.231e-10 | 1.732e-7 | 16.67 |

  - 公式：gyr_cov = ARW²；b_gyr_cov_z = 2σ_BI²/τ_g（τ_g = 300 s）；b_gyr_cov_xy = max(器件值, 1.4e-12)；b_acc_cov = 2σ_ba²/τ_a（τ_a = 600 s）；init_sigma_ba = √(常值² + σ_m²)。
  - DMU41 加速度计零偏取 0.06 mg，即手册上限 30 µg 的 2 倍，与 m300 取"手册上限 2 倍"的口径一致。
  - ICM-20948 手册没给零偏不稳定性：陀螺取 FINAL3 §2.3 预先登记的 30 °/h；加速度计取同级器件公开典型值 0.3 mg；板级常值零偏 ±50 mg 视为 3σ。
  - 文件：`configs/blind/imu_params.yaml`，sha256 `e245227b…`（以全文件 sha 为准）。
- **纬度**是必需的输入：
  - Odyssey 各序列取首个 GNSS 定位点的纬度（见 `outputs/paper/blind_inventory/inventory.json`）；
  - Boreas 取 43.70°N（多伦多标称值）；
  - Newer College 取 51.75°N（牛津）。
- **传感器配置**：
  - Odyssey：`configs/ie_v2/c0_ie.yaml`；
  - Boreas：`configs/final/c0_boreas.yaml`；
  - Newer College：`configs/blind/nc_c0.yaml`。只改传感器字段，逐字段来源见 `outputs/blind/prep/newer_college/REPORT.md`。
  - Newer College 的点云发布在 `os_sensor` 系，外参取 bag `/tf_static` 中 os_sensor→os_imu（R = I，T = [−0.006253, 0.011775, −0.007645] m）；时间戳单位为 ns；使用 Ouster 内置 IMU（ICM-20948，100 Hz）。运行器为 `scripts/newer_college/run_nc_offline.py` 和 `nc_bag_pump.py`，它们是 Odyssey 运行器的副本，只增加了多 bag 流式读取与话题名参数。

## 序列与分组
起步方式由纯 IMU 判据决定，不看 GT：静止起步 ≥ 2 s 的序列，按静止起步处理。

| 组 | 序列 | 起步 | 作用 |
|---|---|---|---|
| A | Boreas skyway（11.1 km）、Boreas freeway（55.9 km）、CountryRoad1（8.8 km）、ForestRoad1（1.6 km） | 静止 | 核心盲测，参与判定 |
| B | Highway1（12.1 km）、InnerCity1（1.3 km） | 温启动 | 参与判定 |
| D | Suburb1；Newer College 10 条（cloister、math-medium、math-hard、mine-easy、mine-medium、mine-hard、park、quad-easy、quad-medium、quad-hard）；A 组每条序列另加 1 次冷启动 | 冷启动 | 只报告 |

**温启动零偏**：取预先选定的纯 IMU 静止段内原始陀螺均值。数值由 `scripts/ie_v2/blind_compute_warm.py` 计算，C0_warm 和 IEV2 共用同一个值。
- Highway1：[576.5, 613.5] s，均值 [20.24, 267.12, 7.39] °/h，配置 sha `4fa2decf…`
- InnerCity1：[195.4, 213.2] s，均值 [57.72, 237.01, 15.17] °/h，配置 sha `172249ed…`

**Newer College 改入 D 组**（用户于 2026-12-08 在预锁前批准）：按纯 IMU 判据（手册白噪声 3σ，以及实测最安静 1 s 块噪声 3σ 两种阈值），10 条序列的起步静止时长都是 0.00 s，全程也没有 ≥ 5 s 的静止段（手持设备全程微晃），因此既不能按静止起步处理，也算不出温启动零偏。按本计划事先定下的规则，这 10 条改为只报告：没有静止段的手持数据不满足 IE-v2 的适用前提，论文中如实写明。原 C 组为空。依据见 `outputs/blind/prep/newer_college/sequences.json`。

## 矩阵
由 `configs/blind/matrix.yaml` 和 `scripts/blind/run_blind_batch.py` 执行（判定脚本为 `scripts/blind/judge_blind.py`，开发集自测误差为 0）；离线闭环直读，SLOT_MAX=8，同批交错，所有序列的 rep1 跑完再跑 rep2。

| 组 | 配置 × 次数 |
|---|---|
| A | C0、IEV2、IEV2_noTheta 各 ×3；IEV2_cold ×1 |
| B | C0、C0_warm、IEV2（温启动）、IEV2_noTheta（温启动）各 ×3 |
| D | Suburb1 与 Newer College 10 条：C0 ×3、IEV2_cold ×3 |

合计 130 次（A 40、B 24、D 66）。`run_blind_batch.py` 为此只加了一处改动：允许按数据集指定运行器，NC 用上述专用运行器，其余数据集不变。允许的唯一重跑：rc ≠ 0 或覆盖率 < 99.5% 的运行，归档后重跑一次，并如实记录。

## 判据（逐序列判定，各取 3 次重复的平均值，与同批 C0 比较）
温启动序列的基准取 min(C0, C0_warm)，与开发集 G4 同口径。
1. **倾角有界**：A 组 tilt_drift_max ≤ 1.0°；B 组取 t ≥ 10 s 的 max‖Δrot‖ ≤ 1.0°（与开发集 G4 同口径，判定脚本默认 `drot_t10`）。
2. **局部精度**：100 m RPE ≤ 1.05× 基准。B 组取 t ≥ 5 s 切片，门限为 1.15×，同时要求首段 0–100 m ≤ 2.0×。
3. **水平**：XY ≤ 1.10× 基准（B 组取 t ≥ 5 s 切片）。
4. **高程**：Z ≤ 1.00× 基准（B 组取 t ≥ 5 s 切片）。

**评测外参**：
- Odyssey 用冻结算子 `calib_gt_extrinsic.py --version final`。不过资格门的序列，按 `experiments/eval-calibration/README.md` 的兜底规则，只报告外参不变的指标；
- Boreas 沿用 VAG-final 的口径；
- Newer College（只报告）用官方标定外参：GT 在 Base 系，T_Base←os_imu 平移 [0.007253, −0.011775, 0.098645] m，R = I。

**关于 GT 的说明**：Boreas 视图的 Stage 0 检查（`check_view`）读取了 GT，只用于核对 IMU 轴向与时间对齐，与 VAG-final 的做法相同，没有计算任何精度指标。Odyssey 与 Newer College 的准备阶段没有读取 GT 位姿。

**结论口径**：
- "IE-v2 在跨数据集盲测上成立"，要求 A 组 4 条全部通过；
- B 组逐条报告通过与否，并给出通过率；
- 不用平均值掩盖单条失败。

**只报告的项**：noTheta、冷启动、运动段倾角 P90、NEES、ŵ_E、100 m |bend_z|、每条序列的 Θ̂ 轨迹。

**noTheta 预承诺**：若 noTheta 在 A 组全部通过，论文就弱化"Θ 必要"的论断，改为"在 A 组上非必要"，并如实报告。

## 预测（只为事后对照，不作为门限）
- A、B 组：Z 明显低于 C0（≤ 0.5×），RPE 0.85–1.05×，XY 0.9–1.05×。
- Newer College（只报告，冷启动）：动态起步下零偏初值误差大，IEV2_cold 的风险高于 C0。
- noTheta：Z 与 C0 相近，倾角漂移 > 1° 的情况出现在长距离序列上。

## 停止规则
结果出来后只报告、只做只读诊断，不改算法、不调参数、不重跑挑选。
- 不通过的序列在论文中写为局限，并附上诊断原因。
- 如果诊断发现是**评测或管线 bug**（例如外参方向、时间戳单位），可以修正评测并重新判定一次，原始结果保留并列出。
- 算法的二进制在任何情况下都不改。
