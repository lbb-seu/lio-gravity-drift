# 盲测集盘点与起步静止时长核查报告（9950x）

- **主机与仓库**：`9950x`，`/home/lbb/container_home/lio-gravity-drift`（容器 `lio-lab` 内 `/project`）
- **脚本与数据产物**：`scripts/paper/blind_inventory.py`、`outputs/paper/blind_inventory/inventory.json`
- **只读合规**：未跑 LIO、未构建、未改已有文件、未读取任何 GT 轨迹文件（Odyssey 里程取自 `metadata/summary_statistics.txt`、纬度与前 30 s 速度交叉验证仅读 `navsatfix.txt` 前 30 s；Boreas-RT 里程与前 30 s 轮速仅用 1D 脉冲计 `applanix/dmi.csv`）。

## 1. 数据集盘点与下载状态确认

### 1.1 传感器配置与高等级/低等级 IMU 说明
| 数据集 | 路径（9950x） | LiDAR | 主 IMU | 内置/低等级 IMU | 高等级参考 IMU |
|---|---|---|---|---|---|
| **Odyssey** (8 序列) | `/mnt/sata/datasets/odyssey/` | Ouster OS1-128 rev.7 (10 Hz) | iMAR iNAT M300-TLE-LN1 (250 Hz 车规 MEMS, `m300/imu.txt`) | 无（未提供 Ouster 内置 IMU） | iMAR iPRENA-M-II (200 Hz 导航级 RLG, `refsys/imu.txt`) |
| **Boreas-RT** (3 序列) | `/mnt/sata/datasets/boreas-rt/` | Velodyne Alpha-Prime VLS-128 (~9.65 Hz) | Silicon Sensing DMU41 (200 Hz 工业/战术 MEMS, `dmu_imu_infilled.csv`) | Aeva Aeries II 内置 IMU (~100 Hz, `aeva_imu.csv`；`freeway` 仅 23 B 空表头) | Applanix POS LV (200 Hz, `applanix/imu.csv`，禁止作算法输入) |
| **MulRan** | `/mnt/sata/datasets/mulran/` | — | **未下载**（仅含 `file_player_mulran` 播放器代码，无序列数据） | — | — |

### 1.2 额外确认（Newer College / Boreas skyway & freeway）
- **Boreas `skyway`**（`boreas-2024-12-04-11-45`）：**已下载并校验完成**（`.download_ok`，5650 文件，约 11.07 km，未建 view，从未跑过 LIO）。
- **Boreas `freeway`**（`boreas-2025-07-18-16-24`）：**已下载并校验完成**（`.download_ok`，31020 文件，约 55.88 km，未建 view，从未跑过 LIO）。
- **Newer College**：`/mnt/sata/datasets/` 下无，但**在盘上 `/mnt/nvme/newer_college/multi_cam/`**（2021 Multi-Cam 手持集共 10 序列：`cloister`、`math-hard/medium`、`mine-easy/medium/hard`、`park`、`quad-easy/medium/hard`，缺 `stairs`；均含 6-DoF GT；传感器为 Ouster OS0-128 + 内置 ICM-20948 100 Hz + Alphasense BMI085 200 Hz；牛津纬度 `51.75°N`；本仓库未跑过 LIO，仅 `gate0/newer_college_audit.json` 有空审计记录）。

## 2. 全量序列盘点、使用记录与静止段判定（11 条 `/mnt/sata/datasets/` 序列）

> **静止判据**（以首帧 LiDAR 为 `t=0`，1 s 滑窗步长 0.05 s）：陀螺三轴最大标准差 `< 3σ_white` 且 `|‖mean_1s(f)‖ − g(lat,alt)| < 0.05 m/s²`。
> Odyssey `m300` 采用仓库锁定白噪 `N_g=0.15°/√h → 3σ=2.07e-3 rad/s`（实测静噪 `3σ_emp` 复核结论完全一致）；Boreas-RT `DMU41` 怠速车振主导（远高于手册 ARW `0.02°/√h`），取静置底噪 `diff-MAD/√2` 的 `3σ=3.14–3.43e-3 rad/s` 并剔除原始 `dmu_imu.csv` 断档。Boreas 纬度采多伦多标称 `43.70°N`（未读 `gps_post_process.csv`）。

| 序列 | 时长 (s) | 里程 (km) | 6-DoF GT | 纬度 (°N) | 起步静止 / 交叉验证 (s) | 全程 ≥ 5 s 静止段（纯 IMU，相对 `t=0`） | LIO 使用记录与盲测状态 | 适用判定 |
|---|---:|---:|---|---:|---:|---|---|---|
| **Beltway1** | 230.3 | 1.76 | 有（官方） | 49.24 | **5.95** / GNSS 6.30 | `[0.0,6.0]`, `[138.2,191.3]` (2段) | **开发集**（`outputs/` 23 组实验 + 早期基线） | 静止起步 ≥ 2 s，可直接用 |
| **ParkingGarage1** | 224.1 | 0.60 | 有（官方） | 49.23 | **0.00** / GNSS 0.00 | `[107.3,121.5]` (14.2 s, 1段) | **开发集**（`outputs/` 19 组实验 + 早期基线） | 需温启动（有其他静止段可供预标定） |
| **CountryRoad1** | 691.4 | 8.77 | 有（官方） | 49.26 | **4.30** / GNSS 4.60 | `[69.5,76.5]` (7.0 s, 1段) | 仅早期基线/旧VAG（`odyssey-baselines`, `vag-online`）；`outputs/` 0 次，新方法未触碰 | 静止起步 ≥ 2 s，可直接用 |
| **ForestRoad1** | 346.4 | 1.62 | 有（官方） | 49.28 | **2.30** / GNSS 2.80 | 无（仅起步 2.3 s 及末段 `[343.8,346.2]` 2.5 s） | 仅早期基线/旧VAG（`odyssey-baselines`, `vag-online`）；`outputs/` 0 次，新方法未触碰 | 静止起步 ≥ 2 s，可直接用 |
| **Highway1** | 703.4 | 12.05 | 有（官方） | 49.22 | **1.60** / GNSS 1.80 | `[576.5,613.5]` (37.0 s, 1段) | 仅早期 `highway-blind`（KISS/FAST-LIO2/旧VAG/Auto-VAG）；`outputs/` 0 次，新方法未触碰 | 需温启动（有其他静止段可供预标定） |
| **HighwayTunnel2** | 872.4 | 19.46 | 有（重建*） | 49.45 | **0.00** / GNSS 0.00 | 无（最长仅 `[143.6,145.3]` 1.75 s） | **已消耗**：`highway-blind` + **VAG-final**（`outputs/final/HT2` ×3） | 无可用静止段 |
| **InnerCity1** | 295.0 | 1.26 | 有（官方） | 49.23 | **0.00** / GNSS 0.00 | `[50.5,57.0]`, `[137.7,142.8]`, `[195.4,213.2]`, `[242.4,256.1]` (4段) | 仅早期基线/旧VAG（`odyssey-baselines`, `vag-online`）；`outputs/` 0 次，新方法未触碰 | 需温启动（有其他静止段可供预标定） |
| **Suburb1** | 394.3 | 4.52 | 有（官方） | 49.28 | **0.00** / GNSS 0.00 | 无（仅 `[63.6,67.4]` 间断停约 3.8 s） | 仅早期基线/旧VAG（`odyssey-baselines`, `vag-online`）；`outputs/` 0 次，新方法未触碰 | 无可用静止段 |
| **Boreas tunnel** (`2024-12-04-14-28`) | 285.3 | 1.98 | 有（官方） | 43.70 | **4.75** / DMI 4.60 | `[70.2,75.3]`, `[141.9,185.1]`, `[185.4,201.6]`, `[210.4,244.1]` (4段) | **已消耗**：`boreas-adapter` 冒烟 + **VAG-final**（`outputs/final/Boreas_tunnel` ×3） | 静止起步 ≥ 2 s，可直接用 |
| **Boreas skyway** (`2024-12-04-11-45`) | 585.7 | 11.07 | 有（官方） | 43.70 | **9.30** / DMI 9.40 | `[0.0,9.3]`, `[501.9,509.5]`, `[534.1,547.7]` (3段) | **从未跑过 LIO**（纯未触碰一次性盲测，仅在 `PREREG_TEST.md` 提及） | 静止起步 ≥ 2 s，可直接用 |
| **Boreas freeway** (`2025-07-18-16-24`) | 3224.4 | 55.88 | 有（官方） | 43.70 | **12.20** / DMI 12.30 | 21 段，含 `[0.0,12.2]`, `[96.2,121.8]`, `[1787.7,1830.3]`, `[2066.7,2128.4]`, `[2763.2,2924.0]` 等（全表见 `inventory.json`） | **从未跑过 LIO**（纯未触碰一次性盲测，仅在 `PREREG_TEST.md` 提及） | 静止起步 ≥ 2 s，可直接用 |

*\*注：`HighwayTunnel2/refsys/` 无官方 `lidar_poses_ref.txt`，但已有由 `refsys` RLG+GNSS 重建的 6-DoF GT（`/home/lbb/container_home/lio/work/paper-odyssey/gt_reconstructed/HighwayTunnel2_lidar_poses_ref.txt`）。*

## 3. 盲测可用性汇总与工程提醒

1. **纯未触碰跨数据集盲测（首选，2 条，均静止起步 ≥ 9 s）**：
   - `Boreas skyway`（11.07 km，起步 9.30 s）与 `Boreas freeway`（55.88 km，起步 12.20 s）从未跑过任何 LIO；正式盲测前需先用 `scripts/boreas/make_view.py` 建视图并过 Stage 0。
2. **Odyssey 冻结测试集未触碰新方法序列（5 条，需披露 2026-12-04 早期基线/旧 VAG 历史）**：
   - **可直接用（≥ 2 s 静止起步）**：`CountryRoad1`（8.77 km，4.30 s）、`ForestRoad1`（1.62 km，2.30 s，实测 `3σ_emp` 为 2.05 s、GNSS 为 2.80 s，紧邻 2 s 门槛）。
   - **需温启动（有 ≥ 5 s 静止段）**：`Highway1`（12.05 km，起步仅 1.60 s，后段 `[576.5,613.5]` 37.0 s 静止）、`InnerCity1`（1.26 km，动态起步，4 个红绿灯停靠共 43.1 s）。
   - **无可用静止段**：`Suburb1`（4.52 km，动态起步，全程无 ≥ 5 s 静止段，仅能测冷启动/无预标定鲁棒性）。
3. **已消耗序列（2 条）与开发集（2 条）**：
   - `HighwayTunnel2`（19.46 km，无可用静止段）与 `Boreas tunnel`（1.98 km，起步 4.75 s）已被 `VAG-final` 冻结测试使用；`Beltway1`、`ParkingGarage1` 为开发集。
4. **DMI/GNSS 交叉核验备注**：
   - 全部 11 条序列的前 30 s 起步静止时长在 IMU 与 GNSS/DMI 间高度一致（差 `≤ 0.5 s`）。
   - Boreas-RT 全程纯 IMU `≥ 5 s` 段中，`skyway` 3/3 均为 `v_dmi < 0.05 m/s` 纯停车；`tunnel` 4 段中有 1 段（`[70.2,75.3]`）、`freeway` 21 段中有部分堵车缓行段（`v_dmi ≈ 0.06–0.51 m/s`），但 3 条 Boreas 序列起步即有 `4.75–12.20 s` 纯零速静止，不依赖中段温启动。
