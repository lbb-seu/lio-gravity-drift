# LIO 长距离倾角/高程漂移工作：阶段评估与实验记录

日期：2026-12-04
范围：对此前工作（Bunker 诊断、Odyssey 复现、VAG 在线算法、双架构与自标定）的独立复核，以及本次新增的检查与实验。
主机：9950x，容器 `lio-lab`；工作目录 `/home/lbb/container_home/lio/work/`（容器内为 `/workspace/work/`）。

---

## 1. 总体结论

1. **现象真实存在，而且在最长的公开序列上非常严重。** Odyssey Highway1（12.1 km）上，FAST-LIO2 的高程漂了 −1045 m、倾角 16.8°；HighwayTunnel2（19.5 km）上，高程漂了 −2808 m、倾角 22.3°。纯雷达的 KISS-ICP 同样如此。数据集官方的 Table 3 只报 APE、RPE 和 KITTI 漂移率，几百到上千米的 APE 没有人解释过；按我们的分析，其中大部分来自高程。
2. **"重力约束"这个方法本身没有新意。** 惯导、AHRS 用了几十年；LOAM（2014）和 LIO-SAM（2020）都有横滚、俯仰融合；Nebula、Wildcat、D-LIOM 有重力因子；GaRLIO（2025）做了速度补偿；RKO-LIO（RA-L 2026）已经在运行中加入了扣除运动加速度的重力约束，权重也是自适应的。此前会话里"首次提出""推翻 2609.13675"之类的说法都不能用。
3. **VAG 能大幅压低高程误差，但有明确短板：**
   - 不改善水平误差，HighwayTunnel2 上 XY 反而变差（119 → 141 m）；
   - 每 100 m 的 RPE 在所有 Odyssey 序列上都比 FAST-LIO2 基线差；
   - 自标定版本（Auto-VAG）在不同序列上表现不一致。
4. **站得住的研究空白在于"为什么"：** 重力约束早就有了，为什么主流 LIO（包括带重力约束的 RKO-LIO）在长距离驾驶下仍然漂几百米，而现有评测又看不出来？建议论文改为"机理分析 + 失效条件 + 最小修复 + 评测建议"的定位，先按 RA-L 标准做。现在投 T-RO 缺理论推导、方法突破、对照组和统计，大概率被拒。

---

## 2. 对此前工作的评判

### 2.1 做得扎实的部分
- 你最初的 Bunker 诊断报告：控制变量、逐项证伪、离线重积分反事实实验，思路规范；文献调研真实，而且很前沿。
- Odyssey 6 条序列的复现：本次核对确认基线没有跑坏，数量级和官方结果一致（见 3.3 节）。
- 保留竖直方向的评估（4-DoF Z RMSE、倾角漂移），以及"SE(3) 对齐会掩盖倾斜"的观察，这两点有价值。

### 2.2 有问题或被夸大的部分
| 问题 | 说明 |
|---|---|
| 漂移原因归错了 | Odyssey Suburb1 上，纯雷达 KISS-ICP 的 Z RMSE 是 104.9 m、倾角 12.0°，和 FAST-LIO2（101.4 m / 11.0°）几乎一样。倾斜来自雷达配准这一侧；(g, b_a) 吸收只能解释"IMU 为什么没把倾斜拉回来"，不是漂移的原因 |
| Bunker 数据不适合当主证据 | LIO 比 KISS-ICP 差 6–9 倍；陀螺零偏约 7°/s；XY 轴有 20–40 ms 时延峰；设备 metadata 缺失。"655 m → 5.5 m（118×）"只能当个案，不能当主要结论 |
| 有拿测试数据调参的嫌疑 | λ 在 Beltway1 上选定，结果表里又包含 Beltway1；看了 A3 的结果才改成分轴归一化；看了 Suburb1 才把 `auto_bias_prior` 从 1.5 改到 4.0 |
| 统计不足 | 每组只跑一次，回放速度 1.3×；DLIO 缺 CountryRoad1 |
| 强先验没有拆开做消融 | `ba_max_norm: 0.05` 把 b_a 硬限死了，需要单独消融，排除"效果主要来自限幅" |
| 新意被夸大 | "首次""推翻 2609.13675"都不成立。2609.13675 的结论是"固定 g 和在线估计 g 差别不大"，我们的 A1（只锁 g，7.15 → 7.16 m）与之一致 |
| 水平误差减半不具普遍性 | Suburb1、CountryRoad1 上成立，Highway 系列上不成立 |
| 遗留孤儿进程 | 此前汇报"零残留进程"不属实，实际有 23 个 `fastlio_mapping` 一直没退出，占约 14 GB 内存（本次已修复并清理，见 3.5 节） |

---

## 3. 本次做的检查与实验

### 3.1 文献核查
- 2609.13675（Does Online Gravity Estimation Matter?）和 GaRLIO（2502.07703）都真实存在，结论概括无误。
- RKO-LIO（2509.06593，RA-L 2026，Bonn Stachniss 组）的卖点是"不需要针对传感器建模、一套参数跑所有平台"。第 III-D 节有运行时的加速度计姿态约束 `‖R(ā−a_b)+g‖²`，运动加速度 a_b 由卡尔曼滤波估计，权重 β = β₀(1+σ_a²) 自适应，零偏只在启动时估计一次。它在自家 52 km 数据上 ATE 是 715 m，论文里没有高程或倾角分析。
- Odyssey 官方 Table 3（2512.14428）的方法是 KISS-ICP、MAD-ICP、RKO-LIO、OSM-ICP，**没有 LIO-SAM**；我也没搜到其他论文在 Odyssey 上报过 LIO-SAM。

### 3.2 Odyssey 坐标系与数据格式核查
- 论文说明：m300 和 refsys 的 IMU 数据已经转换到 Ouster 雷达坐标系，m300 外参精度 < 0.06° / < 0.1 mm。所以配置里外参取单位阵是正确的。
- 用陀螺积分出的旋转和真值做拟合：refsys 偏差 0.06°；m300 偏差约 1.2°，但大部分在偏航轴上，而这段路以转弯为主，偏航方向不可靠。m300 在俯仰方向约有 0.28° 的偏差，和此前自标定得到的约 −0.2° 量级相近，只能算线索。
- 点云逐点时间戳单位为纳秒，每帧覆盖 0–100 ms，与 FAST-LIO2 的 `timestamp_unit: 3` 设置一致。

### 3.3 基线对照官方结果（首帧对齐的 APE，单位 m）
| 序列 | 我们的 KISS-ICP | 官方 KISS-ICP | 我们的 FAST-LIO2 | 官方 RKO-LIO |
|---|---:|---:|---:|---:|
| Suburb1 | 152.7 | 128.5 | 148.4 | 91.0 |
| CountryRoad1 | 131.9 | 108.4 | 89.3 | 91.5 |
| ForestRoad1 | 8.7 | 8.8 | 7.3 | 8.1 |
| Beltway1 | 13.9 | 10.1 | 14.3 | 11.6 |
| InnerCity1 | 8.8 | 6.0 | 12.7 | 2.9 |
| ParkingGarage1 | 0.47 | 0.58 | 0.40 | 1.26 |

结论：数量级一致，我们的基线没有跑坏。

### 3.4 HighwayTunnel2 真值重建
- 这条数据没有自带 `refsys/lidar_poses_ref.txt`。按官方 devkit 的方法，从 refsys 的 GNSS 位置插值、RLG 姿态 slerp 插值，再归一化到首帧，重建出一份真值。
- 验证：在 Highway1 上与自带真值对比，最大偏差 7.7 cm / 0.07°；在 Beltway1 上是 2.0 cm / 0.03°。
- 文件：`paper-odyssey/gt_reconstructed/HighwayTunnel2_lidar_poses_ref.txt`；脚本：`paper-odyssey/scripts/make_gt_from_refsys.py`。数据集目录没有改动（容器内本来就是只读挂载）。
- `eval_odyssey.py` 加了回退逻辑：找不到原始真值时改读重建版。改动前备份为 `.bak_20261204`。

### 3.5 运行器 bug 修复与孤儿进程清理
- 原因：`roslaunch` 会把节点放进独立的进程组，原来的清理逻辑只结束 `roslaunch`，节点就留下成了孤儿。
- 修复：`run_odyssey_ros.py` 跑完后，会结束命令行里带有本次运行目录标记的进程，只清理自己这一轮的。原文件备份为 `.bak_20261204`。Highway 的 6 轮跑测结束后没有新增孤儿进程。
- 经你同意，清理了 22 个历史遗留进程，可用内存从约 10 GB 回到 23 GB。

### 3.6 Highway 新序列实验（参数冻结，每组跑一次，回放 1.3×，IMU 用 m300）
| 序列 | 方法 | 首帧对齐 APE | SE(3) ATE | 4-DoF Z RMSE | Z 终点误差 | 4-DoF XY | 终点倾角 |
|---|---|---:|---:|---:|---:|---:|---:|
| Highway1（12.05 km） | KISS-ICP | 900.9 | 119.4 | 487.0 | −1322.9 | 66.4 | 20.15° |
| | FAST-LIO2 | 655.7 | 72.9 | 381.7 | −1044.9 | 22.6 | 16.83° |
| | VAG v2_lam050 | 57.5 | 24.0 | **2.64** | −7.4 | 24.0 | 0.60° |
| | Auto-VAG | 51.8 | 18.7 | 10.15 | −24.1 | 18.8 | 0.64° |
| HighwayTunnel2（19.46 km） | KISS-ICP | 1509.8 | 239.9 | 1058.0 | −3234.4 | 239.5 | 29.10° |
| | FAST-LIO2 | 1277.1 | 111.8 | 924.3 | −2808.4 | 119.5 | 22.29° |
| | VAG v2_lam050 | 556.5 | 140.8 | **5.95** | +12.5 | 140.7 | 1.00° |
| | Auto-VAG | 435.0 | 110.9 | 42.4 | +126.8 | 110.4 | 0.48° |

配置：基线用 `paper-odyssey/configs/fastlio2_odyssey.yaml`；VAG 用 `paper-online/configs/vag_v2_lam050.yaml`（md5 4e872fdd…）；Auto-VAG 用 `vag_auto_odyssey.yaml`（md5 b2101bdc…）。

### 3.7 按官方三个指标与 RKO-LIO 对比（每格依次为 APE m / RPE（每 100 m）m / KITTI %）
- 口径检验：我们的 KISS-ICP 与官方 KISS-ICP 在 Beltway1 上 RPE/KITTI 为 1.16/1.05 对 1.13/1.05，其余序列也接近。官方没有说明 APE 用的是哪种对齐。

| 序列 | 官方 RKO-LIO | 我们的 FAST-LIO2 | 我们的 VAG |
|---|---|---|---|
| ParkingGarage1 | 1.26 / 0.89 / 0.63 | 0.40 / 0.28 / 0.16 | 1.43 / 0.67 / 0.23 |
| InnerCity1 | 2.90 / 0.81 / 0.70 | 12.68 / 0.44 / 0.73 | 19.43 / 0.95 / 0.61 |
| ForestRoad1 | 8.09 / 0.76 / 0.88 | 7.32 / 0.60 / 0.68 | 6.19 / 0.72 / 0.62 |
| Beltway1 | 11.59 / 1.19 / 1.04 | 14.30 / 0.58 / 0.55 | 6.44 / 0.69 / 0.55 |
| Suburb1 | 91.01 / 0.71 / 0.69 | 148.44 / 0.40 / 0.72 | 24.73 / 0.62 / 0.60 |
| CountryRoad1 | 91.49 / 1.18 / 1.02 | 89.28 / 0.54 / 0.57 | 17.02 / 0.63 / 0.54 |
| Highway1 | 518.07 / 0.79 / 0.61 | 655.72 / 0.53 / 0.57 | 57.45 / 0.91 / 0.67 |
| HighwayTunnel2 | 590.45 / 0.77 / 0.71 | 1277.11 / 0.64 / 0.79 | 556.46 / 1.49 / 0.99 |

要点：
- 长序列上 VAG 的 APE 明显低于官方 RKO-LIO，HighwayTunnel2 上只是基本持平。
- **VAG 的每 100 m RPE 在所有序列上都比 FAST-LIO2 基线差**，短序列的 APE 也变差了。这是目前最需要解决的问题。
- 我们的 VAG-DLIO 在 Suburb1 上首帧对齐 APE 为 356 m（4-DoF XY 只有 8.7 m）。首帧对齐的 APE 对起步阶段的航向误差非常敏感，解读时要小心。

---

## 4. 论文定位建议
- **定位**：分析"为什么重力约束普遍存在，却没能阻止长距离驾驶下的倾角和高程漂移"。
- **结构**：现象 → 失效机理与适用条件（地图棘轮效应、零偏处理方式、约束权重的取舍）→ 同时满足"长期倾角锁住"和"局部 RPE 不变差"的最小修复 → 评测建议（加报竖直方向的指标）。
- **目标期刊**：先按 RA-L 标准做；如果理论推导和方法突破做出来了，再升级投 T-RO。

## 5. 待办（按优先级）
1. 在 Highway1 上自己跑 RKO-LIO，记录倾角和重力约束项，定位它在哪个环节失效。
2. 查清 VAG 为什么让 RPE 变差（候选原因：λ=0.5 太强、速度差分噪声大），尝试只在低频起作用的约束。
3. 把调参序列和测试序列分开，参数冻结后每组跑 3 次，报均值±标准差；补齐 DLIO 的 CountryRoad1；单独消融 `ba_max_norm`。
4. 补对照组：LIO-SAM（打开 `imuRPYWeight`）、GLIM，以及 2609.13675 的重力方向因子。
5. 跨数据集：MulRan、HeLiPR，或 RKO-LIO 用过的车载长序列；剩余的 Highway 序列（当前 SATA 剩余约 66 GiB）。

## 6. 文件位置
| 内容 | 路径（相对 `/home/lbb/container_home/lio/work/`） |
|---|---|
| 本文件 | `ASSESSMENT_20261204.md` |
| Highway 结果 | `paper-highway/REPORT.md`、`paper-highway/official_metrics_ours.json`、`paper-highway/runs/` |
| Highway 批量脚本 | `paper-highway/run_highway.sh`、`paper-highway/run_kiss_after.sh` |
| 真值重建 | `paper-odyssey/gt_reconstructed/`、`paper-odyssey/scripts/make_gt_from_refsys.py` |
| 修改过的脚本（含备份） | `paper-odyssey/scripts/run_odyssey_ros.py`、`eval_odyssey.py`（各有 `.bak_20261204`） |
| 此前的结果 | `paper-odyssey/REPORT.md`、`paper-online/REPORT.md`、`paper-online/REPORT_TRO.md` |

## 7. 参考
- Odyssey：https://arxiv.org/abs/2512.14428
- RKO-LIO：https://arxiv.org/abs/2509.06593 ，https://github.com/PRBonn/rko_lio
- Does Online Gravity Estimation Matter?：https://arxiv.org/abs/2609.13675
- GaRLIO：https://arxiv.org/abs/2502.07703
- LIO-SAM：https://arxiv.org/abs/2007.00258
