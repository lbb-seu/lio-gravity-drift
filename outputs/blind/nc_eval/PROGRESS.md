# 任务 H-NC 进度记录（Host: 9950x）

- [Step 1] 已定位全部 10 条 Newer College 序列官方 GT 文件（`ground_truth_tum/*.csv`）：
  - 8 条为 8 列 TUM 格式（`t_sec x y z qx qy qz qw`）；`mine-easy`（`easy_gt_state_tum.csv`）与 `mine-medium`（`medium_gt_state_tum.csv`）为 9 列（`sec nsec x y z qx qy qz qw`）。
  - 全部 10 条 GT 单调递增、无 NaN、四元数单位化；全部 60 次运行（10 序列 × {C0, IEV2_cold} × 3 rep）`trajectory.tum` 与 `states.csv` 均完整存在。
  - 时间戳基准核查：GT 与视图 `lidar_timestamps.txt` 同属 Ouster/ROS 时钟；`trajectory.tum` 时间为 scan end（约 `scan_start + 0.096 s`），与最近邻 GT 时间差中位数约 `-3.5 ~ -4.7 ms`。
- [Step 2] 已完成 GT 坐标系与重力方向检验：
  - 比力重力检验：全段与近似匀速/低动态子集（最低 10% 加速度+角速度区间）的 `R_gt @ f_imu` 均指向 `+Z`，全段重力矢量相对 `+Z` 倾角在 `0.01°–0.14°` 之间，确认官方 GT 世界系为重力调平（`+Z` 向上）。
  - 角速度一致性检验：9/10 序列在零时移下 `w_gt` 与 `w_imu` 相关系数达 `0.995–0.999`（验证 `R_{Base<-os_imu} = I_3`）；`math-medium` 在 `+50 ms` 时移下相关性最高（`0.95–0.98` vs `0 ms` 下 `0.81–0.83`），提示其 GT 姿态约对应扫描中点，但零时移仍具有最低 SE3 ATE（`0.1278 m` vs `+0.10 s` 的 `0.1358 m`），评测严格按 `0.02 s` 时间戳关联执行并在报告中注明。
  - 外参杠杆臂验证：`T_{W\x27Base} = T_{W\x27imu} · T_{imu<-Base}`（`t_{imu<-Base} = [-0.007253, +0.011775, -0.098645] m`，`R = I_3`）在多数序列上较零偏移与反号偏移获得更低 ATE。
- [Step 3] 已创建评测脚本 `scripts/blind/eval_nc.py`（仅新增，未改 `judge_blind.py` 及任何已有文件），复用 `resolve_extrinsic_for_sequence`、`load_gt_cache_generic`、`eval_run_inmem`、`load_eg_generic`、`rpe_100m`、`compute_rpe_t5_and_bend_metrics`，对 `os_imu` 估计位姿左/右乘外参 `T_{W\x27Base} = T_{W\x27imu} · T_{imu<-Base}`，按 `0.02 s` 容差关联，对总长 >= 300 m 序列计算 100 m RPE、对 < 300 m 序列计算 10 m RPE。
- [Step 4] 已完成全部 10 条序列（60 次运行）评测，输出 `outputs/blind/nc_eval/nc_metrics.json` 与 `outputs/blind/nc_eval/REPORT.md`，并核实 `git diff --name-only` 为空（未修改任何既有文件）。
