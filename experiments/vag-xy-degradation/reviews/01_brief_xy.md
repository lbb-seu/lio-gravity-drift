# 独立调查：为什么 VAG 让水平 XY 误差变大（中文回答；只读诊断，不调参，不写文件）

## 背景
VAG（速度补偿重力锚定，FAST-LIO2 上的 S² 重力观测因子，λ=grav_weight_ratio=0.5，lock_gravity，ba_max_norm=0.05，norm_gate_sigma=0.6，gyro_comp_alpha=0.15）在长序列上把高程漂移压低 1–2 个数量级，但水平 XY 变差：
- Boreas-RT tunnel（2 km，冻结参数单次）：4-DoF XY RMSE FAST-LIO2 1.24 m → VAG 2.58 m；SE(3) ATE 1.79 → 2.57 m；VAG tilt_drift RMS 1.75°（基线 1.17°），但终点倾角 0.07°（基线 1.45°）——即中段有大的倾角偏离。
- Odyssey HighwayTunnel2（19.5 km，测试集，只读）：4-DoF XY 119.5 → 140.7 m；100 m RPE 0.64 → 1.49。
- Odyssey Highway1：XY 22.6 → 24.0 m；Suburb1/CountryRoad1 上 XY 反而减半（见 experiments/ASSESSMENT_20261204.md）。
用户关心：VAG 为什么会把 XY 弄差，机理是什么，怎么从原理上修。Claude 正在独立做同一调查，你们的结论会被交叉比对，请独立推理，不要猜 Claude 的答案。

## 数据（全部只读）
- 主机：`ssh 9950x '<命令>'`；仓库 `/home/lbb/container_home/lio-gravity-drift`（先读 `AGENTS.md`、`docs/guide/overview.md`、`docs/design/interfaces.md` 中 states.csv 列定义）。
- Boreas tunnel 结果：`outputs/boreas-smoke/stage2/{fastlio2,vag,kiss-icp,rko-lio}/`（`trajectory.tum`、`states.csv`、`eval.json`）；真值视图 `/mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-14-28/`（`refsys/lidar_poses_ref.txt` 为相对首帧 3x4，时间戳见 `metadata/lidar_timestamps.txt`，`refsys/gravity_up.txt`），原始 `/mnt/sata/datasets/boreas-rt/boreas-2024-12-04-14-28/applanix/`。
- Odyssey HighwayTunnel2 旧结果：`/home/lbb/container_home/lio/work/paper-highway/runs/HighwayTunnel2_{fastlio2_m300,vag_v2_lam050}/`（测试集：只许读已有结果诊断，不许重跑、不许据此调参）；真值重建 `/home/lbb/container_home/lio/work/paper-odyssey/gt_reconstructed/`。
- 开发集 Step 1 结果：`outputs/step1/`。
- VAG 源码：`algorithms/vag-fast-lio2/FAST_LIO/include/vag_gravity_anchor.hpp`、`src/laserMapping.cpp`、`src/IMU_Processing.hpp`。
- 可以用 `python3`（宿主机无 numpy；用 `/home/lbb/container_home/lio-gravity-drift/ws_rko/venv/bin/python` 或 heredoc 方式）做轻量分析；**禁止**启动 LIO/回放/slot.sh/docker 写操作，禁止写入仓库任何文件。

## 请回答
1. XY 误差在 Boreas tunnel 与 HighwayTunnel2 上**什么时候、在哪里**增长（时间/里程分段；隧道内外；与 VAG 倾角偏离、gate、速度补偿量、LiDAR 退化的时间对应）？用数字说话。
2. 机理：倾角误差如何转成水平误差（IMU 传播中 g·δθ 投到水平？还是重力因子与 LiDAR 在 IESKF 里通过协方差耦合把位置/航向拉偏？还是 LiDAR 差分速度在退化方向失真导致运动补偿错？）给出可证伪的判据并用数据检验。
3. 为什么 Suburb1/CountryRoad1 上 XY 反而变好？这与 2 的机理是否一致？
4. 原理性修复建议（例如：只在低频锚定倾角、按 LiDAR 退化方向降权运动补偿、重力因子与位置/航向的解耦），以及如何只在开发集上验证。
5. 列出你的结论中哪些已由数据证实、哪些是推测。
