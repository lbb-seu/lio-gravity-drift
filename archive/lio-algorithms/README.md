# lio/algorithms 归档

- 来源：9950x 旧本地仓库 `/home/lbb/container_home/lio/algorithms/`（2026-12-09 归档）。
- 筛选规则：对含 `.git` 的仓库仅记录远端 URL、提交号、工作区状态（必要时生成 patch），不复制仓库主体；其余目录按扩展名（`md json yaml yml txt png pdf py sh cpp hpp h c cc launch xml cmake diff patch tum` 及 `CMakeLists.txt`/`package.xml`）且单文件 <= 5 MiB 复制，排除 `build/ devel/ install/ log/ logs/ .git/ __pycache__/`、`*/data/*`、`csv/log/pcd/bag` 与二进制文件。

| 算法 | 来源 URL | 提交号 | 本地改动 | Patch 文件 | 归档处理方式 |
| --- | --- | --- | --- | --- | --- |
| `akf-lio` | `https://github.com/xpxie/AKF-LIO` | `45fc811ba6fe849e78485076cd0e0c15655e5791` | 否（上游源码无改动，含本地 `config/`） | 无 | 无 `.git`，按规则复制源码与配置（71 个文件，11.85 MiB） |
| `bievr-lio` | `https://github.com/ethz-asl/BIEVR-LIO` | `2306022e341e98ce84244f92ba7d26f047b41dbc` | 否（上游源码无改动，含本地 `config/`、`deps/`） | 无 | 无 `.git`，按规则复制源码与配置（775 个文件，10.15 MiB） |
| `dlio` | `https://github.com/vectr-ucla/direct_lidar_inertial_odometry.git` | `fc8d183f18cdcfb9bb4fc754c6d373cedc4cbd04` | 否（`src/direct_lidar_inertial_odometry` `.git` 状态 0 行） | 无 | 跳过上游 `.git` 仓库，仅复制外层 `source.json` 与 `config/`（17 个文件，0.02 MiB） |
| `fastlio2` | `https://github.com/hku-mars/FAST_LIO`（`livox_ros_driver`：`https://github.com/Livox-SDK/livox_ros_driver`） | `7cc4175de6f8ba2edf34bab02a42195b141027e9`（`livox`：`3d240d5666129e1a3052e78ee8487a04b08fdda3`） | 否（上游源码无改动，含本地 `config/`） | 无 | 无 `.git`，按规则复制源码与配置（98 个文件，32.61 MiB） |
| `fastlio2-covariance` | `https://github.com/hku-mars/FAST_LIO`（`livox_ros_driver`：`https://github.com/Livox-SDK/livox_ros_driver`） | `7cc4175de6f8ba2edf34bab02a42195b141027e9`（`livox`：`3d240d5666129e1a3052e78ee8487a04b08fdda3`） | 是（`src/FAST_LIO/src/laserMapping.cpp` 已修改） | `config/instrumentation.patch` | 无 `.git`，按规则复制源码、配置与 patch（93 个文件，31.28 MiB） |
| `kiss-icp` | `https://github.com/PRBonn/kiss-icp`（v1.3.0） | `b16835283aee62f7d5e2bdf6c1c3bb2930de74ff` | 否（上游源码无改动，含本地锁文件及环境小文件） | 无 | 无 `.git`，按规则复制源码与环境小文件（2145 个文件，20.86 MiB） |

- 顶层 `algorithms/README.md` 已一并复制。

## 原 algorithms/README.md 内容

# 算法工作空间

DLIO 已接入并编译通过，配置与依赖版本位于 `dlio/config/`；管理入口为 `./start.sh dlio-build` 和 `./start.sh dlio-run`，使用说明见 `docs/development/dlio.md`。每个算法使用独立源码/构建目录。

建议每个目录保存纳入版本管理的依赖清单、锁文件、配置和安装/运行脚本；上游源码固定仓库 URL 与提交号，下载到 `src/`，不将整个上游仓库直接纳入本项目 Git。

推荐布局：`src/`（上游源码）、`ws/`（ROS 工作空间）、`deps/`（专属依赖）、`pixi.toml` 和 `pixi.lock`（适用时）、`scripts/`、`config/`。

公共 ROS 来自基础镜像。使用独立依赖前核对 PCL、pcl_ros、Boost 等传递依赖的 ABI；不同版本不能仅靠切换搜索路径保证兼容。Pixi 尚未安装，环境清单将在逐算法依赖审计后添加。

运行输出写入容器 `/workspace/results/<algorithm>/<run-id>/`。每次只加载一个算法环境，不在全局 shell 配置中累积 source 所有工作空间。
