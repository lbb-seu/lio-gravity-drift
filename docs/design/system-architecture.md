# 系统架构

## 系统边界

本仓库负责管理论文研究范围内的算法源码、实验配置、评测脚本、实验汇总结果与设计文档：

- **纳入本仓库**：
  - 修改后的 `VAG-FAST-LIO2` 与 `VAG-DLIO` 完整 C++ 源码（不含上游文档/演示资产与编译产物）。
  - Odyssey、Highway、Bunker Gate-0 的 YAML/Launch 配置与 Python/Bash 实验编排及评测脚本。
  - 各阶段实验报告（Markdown）与结构化汇总指标（JSON）。
  - VitePress 项目设计文档与 ADR。
- **不在本仓库内（外部依赖或忽略产物）**：
  - 原始 Odyssey / Boreas-RT / Bunker / Newer College 数据集（只读挂载自 `/mnt`）。
  - RKO-LIO 的 Python 虚拟环境 `ws_rko/`、Catkin 工作区 `ws/`、所有运行输出 `outputs/` 与全局闸门锁目录 `.slots/`。
  - Catkin 编译产物（`build/`、`devel/`、`logs/`）、单次运行的逐帧轨迹与 `states.csv`（`runs/`）、重建参考真值大文件（`gt_reconstructed/`）。
  - 宿主机通用实验平台 `/home/lbb/container_home/lio`（本仓库与其保持独立，不互相修改）。

## 模块与职责

| 模块路径 | 职责 | 关键依赖 |
| --- | --- | --- |
| `algorithms/vag-fast-lio2/` | 基于 FAST-LIO2 的 IESKF 重力锚定原型（核心头文件 `FAST_LIO/include/vag_gravity_anchor.hpp` 与 `src/laserMapping.cpp`），含 `livox_ros_driver` 消息包 | ROS Noetic, Eigen3, PCL 1.10, IKFoM |
| `algorithms/vag-dlio/` | 基于 DLIO 的可迁移重力锚定原型（`include/dlio/vag_gravity_anchor.hpp` 与 `src/dlio/odom.cc`） | ROS Noetic, Eigen3, PCL 1.10, nano_gicp |
| `algorithms/rko-lio/` | 上游 RKO-LIO `v0.4.3`（commit `78d1fbb`）源码快照，供机理拆解与后续开环改造；运行使用宿主机 `ws_rko/venv` 中的官方预编译 wheel | Python ≥ 3.11 |
| `configs/` | 按实验分组的参数文件（`odyssey/`、`vag/`、`gate0/`、`step1/` 逐项消融与 λ 扫描；`boreas/` 为冻结配置副本，仅改外参；`configs/eval/odyssey_gt_cal.json` 为 Odyssey 评测外参配置） | YAML / ROS launch / JSON |
| `scripts/odyssey/` | Odyssey 原始数据流实时回放（`odyssey_player.py`）、ROS 隔离端口运行器（`run_odyssey_ros.py`）、KISS-ICP 运行器、6-DoF 评测器（`eval_odyssey.py`，默认 `--gt-cal odyssey`）、评测外参单测（`test_gt_cal.py`）与 `refsys` 真值重建脚本 | Python 3, NumPy, SciPy, ROS Noetic |
| `scripts/eval_fix/` | 外参口径修复后的全量重评测与汇总脚本（`run_reeval.py`、`summarize_reeval.py`），对比 `none` 与 `odyssey` 两种口径（输出至 `outputs/eval_fix/`） | Python 3, NumPy |
| `scripts/online/` & `scripts/highway/` & `scripts/gate0/` | Bunker 在线 VAG 运行评测、Highway 批处理与 Gate-0 消融脚本 | Python 3, Bash |
| `scripts/common/slot.sh` | 全局 LIO 并发闸门：槽位锁 + `MemAvailable` 与全机 LIO 进程数检查 | Bash, `flock` |
| `scripts/step1/` | 开发集消融矩阵调度（`run_matrix.py`）、官方口径指标（`metrics_step1.py`、`official_metrics_ref.py`）、统计与诊断绘图 | Python 3, NumPy, Matplotlib |
| `scripts/rko/` | RKO-LIO Odyssey 离线适配（`odyssey_rko.py`）、机理矩阵（`run_mech_matrix.sh`）与 KF 镜像复算评测（`eval_mech_matrix.py`） | 宿主机 Python 3.12 venv |
| `scripts/analysis/segment_analysis.py` | 50/100/200 m 分段误差分解（纵向/横向/竖直）与运动特征相关性分析 | Python 3, NumPy, Matplotlib |
| `scripts/analysis/gt_pitch_offset.py` | 零里程计核查真值与 Ouster 系的刚性俯仰偏差：单帧地面法向 vs 真值速度、IMU 静止比力、陀螺旋转轴手眼标定 | Python 3, NumPy（宿主机 `ws_rko/venv`） |
| `scripts/analysis/{rot_update_spectrum,vag_gmeas_replay,tilt_xy_attribution,map_gravity_tracking}.py` | VAG 闭环诊断与地图规范漂移证据：每帧姿态更新频谱（2.1 Hz 振铃）、重力观测回放（后验速度 vs GT 速度）、倾角偏离与去航向反事实 XY 归因、FAST-LIO2 在线地图系重力跟踪与 NEES（见 `experiments/vag-xy-degradation/`） | Python 3, NumPy（`lio-lab` 容器） |
| `scripts/analysis/{e1_window_analysis,psd_ratio_check,roll_mode_check}.py` | E1：VAG 滑窗长度 `W` 扫描的相对功率谱比（相对 C0）、全局峰判定、事后主瓣/旁瓣与谱谷、轨迹指标汇总与出图（`experiments/e1-window/`）；独立 Welch 复核与横滚 `2.2–2.3 Hz` 固定峰 6 模块归因诊断（双 IMU 全采样率谱、杠杆臂、混叠核算、精确 VAG 离线回放与车速 STFT，见 `experiments/e1-roll-mode/`） | Python 3, NumPy, Matplotlib（`lio-lab` 容器） |
| `scripts/analysis/{make_exog_velocity,e1v2_model,e1v2_verdict,e1v2_bootstrap,e1v2_src22,e1v2_src22_imu}.py` | E1-v2：生成开环外部速度 CSV、探索性闭环模型与事前锁定预测、按锁定判据的判定、`CO` 自助置信区间、约 2.2 Hz 开环成分的溯源与双 IMU 杠杆臂检验（见 `experiments/e1-v2/`） | Python 3, NumPy（`lio-lab` 容器） |
| `tools/e2_subset_reg/`（C++17，构建于 `/project/outputs/e2/build`） | E2 子集配准工具：沿用 FAST-LIO2 的匹配规则（5 近邻平面、`s > 0.9`），用真值去畸变并拼接前 300 帧地图，6 自由度 Gauss–Newton；子集划分有 RAND、COMB、SPLIT 等；对照有 `SYN`、`POS`；消融开关有 `--freeze-normals`、`--corner-filter`、`--intra-half-maps`、`--shared-translation`；8 个单测 | C++17, Eigen3, PCL |
| `scripts/e2/{run_e2,gt_jitter_h,gt_slow_bound_h}.py`、`scripts/e2/run_*.sh` | E2 驱动（运行、外参与时间偏差定标、真值阶跃修复）；真值逐帧抖动与多时滞"真值 − 陀螺"残差；静止段调平 | Python 3, NumPy |
| `scripts/analysis/{e2_verdict,e2_final_v5,e2_g1_bound,e2_g1_refine,e2_g1_corr,e2_g2_nees,e2_g3_temporal,e2_g4_ablation,e2_g5_holdout,e2_g6_blocks}.py` | E2 判定与 v6 补救检验（见 `experiments/e2-common-mode/`） | Python 3, NumPy |
| `scripts/e3/run_e3_batch.py`、`configs/e3/matrix_e3.json`、`/project/ws_e3` | E3 运行器：使用 `ws_e3` 构建并检查 `rospack` 指向；按 JSON 矩阵经 `slot.sh` 调度；做健康检查。FAST-LIO2 新增参数均默认关闭：`preprocess/max_range`、`preprocess/cone_delta_deg`、`mapping/grav_proc_noise`、`mapping/map_stats_file`（逐帧记录入图数、`L_eff` 与匹配点年龄直方图）。`fastlio2_odyssey.launch` 不再硬编码体素大小 | Python 3, C++ |
| `scripts/analysis/{e3_predict,e3_selftest,e3_nees_g,e3_sg_heading_check,e3a2_formula,e3d_diff,e3l_linearity}.py`、`scripts/e3/{gt_z_check_h,run_e3_e2beta}.*` | E3 分析：地图棘轮递推的免参数预测（含合成自测）、重力 NEES 与 σ_g 坍缩、常值闭式、锥形畸变差分、线性前提、PG1 真值 Z 核查 | Python 3, NumPy |
| `scripts/analysis/{e3_predict_v2,e3_predict_dg_v2,e3_predict_x,e3p_sg_check,e3d_diff_*_v2}.py`、`scripts/e2/{run_e2_dg_v2,run_e2_vx}.py`、`scripts/e3/run_e3{dg_e2beta,p_mu,p_vx_e2}.sh` | E3+ 补强分析：
- IMU 恢复项 κ；
- SO(3) 非线性递推；
- 用 LIO 位姿建图的 E2（`--lio-states`）；
- 手眼标定扰动；
- 体素消融（`--filter-size-surf`）；
- σ_g 信息泛函检验。 | Python 3, NumPy |
| `scripts/e1v2/run_e1v2_batch.py`、`scripts/common/run_lio_matrix.py` | LIO 批量运行：前者为 E1-v2 专用（盲测、健康检查、资源采样）；后者为通用矩阵运行器（JSON 矩阵 → 配置与 diff → `slot.sh` 调度 → 评测与健康汇总，**尚未实跑验证**） | Python 3 |
| `scripts/gauge/`、`scripts/e4/` | E4 规范不变观测器核心（`scripts/gauge/observer_core.py`）与离线评测、敏感性分析及判定脚本（`scripts/e4/run_e4_{0..4}.py`、`run_e4_sensitivity.py`、`make_verdict_e4.py`、`e4_common.py`） | Python 3, NumPy |
| `wt_e5/`（Git 工作树，分支 `e5-insertion-hook`） | E5 入图钩子开发与神谕诊断独立工作树（与主工作区隔离编译与测试） | C++14/17, ROS Noetic, Python 3 |
| `scripts/boreas/` | Boreas-RT 选择性下载（aria2 / curl 并发）与 S3 体积统计；Odyssey 布局视图生成（`make_view.py`）、Stage 0 检查（`check_view.py`）、四算法冒烟（`run_smoke.sh`） | Bash, aria2/curl, Python 3, NumPy |
| `scripts/common/scan_io.py` | 统一读点云：Odyssey 原样，Boreas-RT 视图转为 Odyssey 列布局；播放器、KISS-ICP、RKO-LIO、T1 工具共用 | Python 3, NumPy |
| `experiments/` | 阶段性 Markdown 报告、独立评审文档与指标汇总 JSON | 无运行时依赖 |

## 核心数据流

1. **输入流**：Odyssey 原始点云与 IMU 数据由 `scripts/odyssey/odyssey_player.py` 按时间戳发布为 ROS 话题（或直接喂入 KISS-ICP）；Bunker 数据由 rosbag 回放。
2. **在线估计**：`VAG-FAST-LIO2` 或 `VAG-DLIO` 在独立隔离端口的 ROS Master 下执行前端配准与重力锚定估计，输出轨迹（`.tum`）与内部状态日志（`states.csv`，含 `b_g`、`b_a`、`g` 等）。
3. **离线评测**：`scripts/odyssey/eval_odyssey.py` 将估计轨迹与真值按时间对齐，默认应用 Odyssey 评测外参修正（`--gt-cal odyssey`，配置 `configs/eval/odyssey_gt_cal.json`，正在改为按序列标定），统一输出 4-DoF（平移 + 航向）对齐高程误差、首帧对齐 APE、SE(3) 对齐 APE、100 m RPE 与长期倾角统计，汇总写入 JSON/Markdown 报告。

> **修订（2026-12-06，评测外参口径与 E4/E5 模块补录）**：模块表补录 `configs/eval/odyssey_gt_cal.json`、`scripts/odyssey/test_gt_cal.py`、`scripts/eval_fix/` 重评测脚本、E4（`scripts/gauge/`、`scripts/e4/`）与 E5（`wt_e5` 工作树，分支 `e5-insertion-hook`）；离线评测流程同步注明默认启用 `--gt-cal odyssey`。原因：评测外参修复及 E4/E5 实验落地后同步设计基线。

## 运行与失败边界

- **容器与编译边界**：使用已构建的 `local/curl-lio-noetic-tools:20261008` 执行 Catkin 编译，使用常驻容器 `lio-lab`（镜像 `local/lio-lab:noetic`）运行 ROS 节点与评测脚本。通过在 `/home/lbb/container_home/lio/compose.override.yaml` 追加挂载，将本仓库以读写方式映射到 `lio-lab` 容器内 `/project`，原平台 `/workspace` 与只读数据集 `/mnt` 保持不变。
- **内存与进程边界**：宿主机总内存 30 GiB 且共享给其他容器。允许多个任务并行，但每个重型任务必须经 `scripts/common/slot.sh` 启动（默认 6 个槽位、`MemAvailable >= 6144 MiB`、全机 LIO 进程数 < 8）；单批实时回放并行上限 `P = 4`（`ParkingGarage1` 1.5x 实测：`eff_rate` 保持 1.50x，单个 `fastlio_mapping` 峰值 RSS 约 0.37 GiB），使用独立端口与输出目录。运行器退出或异常中断时只清理匹配本运行目录标记的 `fastlio_mapping`、`dlio_odom_node` 与 `roscore` 进程。
- **脚本路径**：`scripts/odyssey/` 已参数化（CLI 参数与环境变量，见 [接口与数据契约](./interfaces.md#脚本路径参数)），默认值仍指向原平台 `/workspace/work/paper-*`，以保证与历史结果可逐字节对比。
