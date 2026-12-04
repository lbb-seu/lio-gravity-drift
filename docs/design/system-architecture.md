# 系统架构

## 系统边界

本仓库负责管理论文研究范围内的算法源码、实验配置、评测脚本、实验汇总结果与设计文档：

- **纳入本仓库**：
  - 修改后的 `VAG-FAST-LIO2` 与 `VAG-DLIO` 完整 C++ 源码（不含上游文档/演示资产与编译产物）。
  - Odyssey、Highway、Bunker Gate-0 的 YAML/Launch 配置与 Python/Bash 实验编排及评测脚本。
  - 各阶段实验报告（Markdown）与结构化汇总指标（JSON）。
  - VitePress 项目设计文档与 ADR。
- **不在本仓库内（外部依赖或忽略产物）**：
  - 原始 Odyssey / Bunker / Newer College 数据集（只读挂载自 `/mnt`）。
  - Catkin 编译产物（`build/`、`devel/`、`logs/`）、单次运行的逐帧轨迹与 `states.csv`（`runs/`）、重建参考真值大文件（`gt_reconstructed/`）。
  - 宿主机通用实验平台 `/home/lbb/container_home/lio`（本仓库与其保持独立，不互相修改）。

## 模块与职责

| 模块路径 | 职责 | 关键依赖 |
| --- | --- | --- |
| `algorithms/vag-fast-lio2/` | 基于 FAST-LIO2 的 IESKF 重力锚定原型（核心头文件 `FAST_LIO/include/vag_gravity_anchor.hpp` 与 `src/laserMapping.cpp`），含 `livox_ros_driver` 消息包 | ROS Noetic, Eigen3, PCL 1.10, IKFoM |
| `algorithms/vag-dlio/` | 基于 DLIO 的可迁移重力锚定原型（`include/dlio/vag_gravity_anchor.hpp` 与 `src/dlio/odom.cc`） | ROS Noetic, Eigen3, PCL 1.10, nano_gicp |
| `configs/` | 按实验分组的参数文件（`odyssey/`、`vag/`、`gate0/`） | YAML / ROS launch |
| `scripts/odyssey/` | Odyssey 原始数据流实时回放（`odyssey_player.py`）、ROS 隔离端口运行器（`run_odyssey_ros.py`）、KISS-ICP 运行器、6-DoF 评测器（`eval_odyssey.py`）与 `refsys` 真值重建脚本 | Python 3, NumPy, SciPy, ROS Noetic |
| `scripts/online/` & `scripts/highway/` & `scripts/gate0/` | Bunker 在线 VAG 运行评测、Highway 批处理与 Gate-0 消融脚本 | Python 3, Bash |
| `experiments/` | 阶段性 Markdown 报告、独立评审文档与指标汇总 JSON | 无运行时依赖 |

## 核心数据流

1. **输入流**：Odyssey 原始点云与 IMU 数据由 `scripts/odyssey/odyssey_player.py` 按时间戳发布为 ROS 话题（或直接喂入 KISS-ICP）；Bunker 数据由 rosbag 回放。
2. **在线估计**：`VAG-FAST-LIO2` 或 `VAG-DLIO` 在独立隔离端口的 ROS Master 下执行前端配准与重力锚定估计，输出轨迹（`.tum`）与内部状态日志（`states.csv`，含 `b_g`、`b_a`、`g` 等）。
3. **离线评测**：`scripts/odyssey/eval_odyssey.py` 将估计轨迹与真值按时间对齐，统一输出 4-DoF（平移 + 航向）对齐高程误差、首帧对齐 APE、SE(3) 对齐 APE、100 m RPE 与长期倾角统计，汇总写入 JSON/Markdown 报告。

## 运行与失败边界

- **容器与编译边界**：使用已构建的 `local/curl-lio-noetic-tools:20261008` 执行 Catkin 编译，使用常驻容器 `lio-lab`（镜像 `local/lio-lab:noetic`）运行 ROS 节点与评测脚本。通过在 `/home/lbb/container_home/lio/compose.override.yaml` 追加挂载，将本仓库以读写方式映射到 `lio-lab` 容器内 `/project`，原平台 `/workspace` 与只读数据集 `/mnt` 保持不变。
- **内存与进程边界**：宿主机总内存 30 GiB 且共享给其他容器。严禁并行运行多个 LIO 节点；运行器需在任务启动前确认 `MemAvailable >= 4096 MiB`，并在退出或异常中断时强制清理匹配运行目录标记的 `fastlio_mapping`、`dlio_odom_node` 与 `roscore` 进程，避免僵尸进程滞留内存。
- **脚本路径迁移提示（待统一）**：当前 `scripts/` 中从历史 `lio/work/` 迁入的部分脚本仍包含旧绝对路径（`/workspace/work/paper-*`），后续在 Step 1 执行前需统一参数化为基于本仓库根目录或显式 CLI 参数，并同步更新本页与接口文档。
