# 环境与启动

## 环境要求

- **文档站**：Node.js 18+、npm（宿主机 `9950x` 可通过 `~/.nvm/versions/node/` 加载）。
- **统一启动入口**：Bash、Git。
- **算法编译与运行**：Docker，宿主机已存在以下镜像与容器：
  - 编译镜像：`local/curl-lio-noetic-tools:20261008`（预装 `g++`、`cmake`、`catkin`、`pcl-1.10`、`eigen3`）。
  - 运行容器：`lio-lab`（镜像 `local/lio-lab:noetic`，ROS Noetic + 评测 Python 环境）。
- **容器内路径映射**：
  - `/project` → 宿主机 `/home/lbb/container_home/lio-gravity-drift`（读写，通过 `/home/lbb/container_home/lio/compose.override.yaml` 挂载）
  - `/workspace` → 宿主机 `/home/lbb/container_home/lio`（原通用实验平台）
  - `/mnt` → 宿主机 `/mnt`（只读数据集）

## 统一启动入口

```bash
./start.sh
./start.sh docs       # 第 1 项：启动本地 VitePress 文档站
./start.sh shell      # 第 2 项：进入 lio-lab 容器（默认工作目录 /project）
./start.sh --list
```

文档站固定为第 `1` 项。首次启动通过 `npm ci` 安装锁定版本的 VitePress 依赖，开发服务仅监听本机回环地址。

## 文档命令

```bash
npm ci
npm run docs:dev
npm run docs:build
npm run docs:preview
```

## 在 `lio-lab` 中运行与隔离编译

进入 `lio-lab` 容器后直接操作 `/project`：

```bash
# 进入容器（等价于 ./start.sh shell）
docker exec -it -w /project lio-lab bash --rcfile /opt/lio/bashrc -i

# 单进程运行前检查宿主机内存与残留 ROS 进程
free -h
pgrep -af "fastlio_mapping|dlio_odom_node|roscore" || true
```

C++ 编译可使用 `local/curl-lio-noetic-tools:20261008` 将本仓库挂载到 `/project` 并在被 `.gitignore` 忽略的 `ws/` 或 `ws_dlio/` 中构建，避免污染宿主机或原 `lio/` 目录。

> **收尾清理说明（2026-12-09）**：项目收尾时，宿主机上的全部 `wt_*` 工作树与全部 `ws` / `ws_*` 构建目录均已删除（见 [ADR-0005](../decisions/0005-project-closure.md)）。如需从任意功能分支重建工作树与 catkin 构建环境：
> 1. 在宿主机仓库根目录执行 `git worktree add wt_x <branch>`；
> 2. 在挂载了 `/project` 的编译容器（`local/curl-lio-noetic-tools:20261008` 或 `lio-lab`）中新建对应的 `ws_*` 工作区（如 `ws/src`），引入对应分支源码后执行 `catkin_make` / `catkin build`。

### 开发集消融矩阵（Step 1）

```bash
# 容器内，先 source /opt/ros/noetic/setup.bash 与 /project/ws/devel/setup.bash
python3 scripts/step1/run_matrix.py --max-parallel 4 --rate 1.5 --repeats 3   # 只允许开发集序列
python3 scripts/step1/analyze_step1.py                                       # 汇总、出图
```

调度脚本对已有 `eval.json` 的运行自动跳过，可中断后续跑；输出位于被忽略的 `outputs/step1/`。

### 分段误差分析

```bash
python3 scripts/analysis/segment_analysis.py --seq Beltway1 --step1-root outputs/step1 --baseline-config C0_base --configs L050
```

### 真值俯仰偏差核查（零里程计）

```bash
# 宿主机即可，无需容器；只允许开发集序列
P=ws_rko/venv/bin/python; D=/mnt/sata/datasets/odyssey; O=outputs/analysis/gt-pitch-offset
$P -I scripts/analysis/gt_pitch_offset.py ground $D/Beltway1 $O/Beltway1_ground.csv
$P -I scripts/analysis/gt_pitch_offset.py ground $D/ParkingGarage1 $O/ParkingGarage1_ground.csv --vmin 1 --rings 3,7,11
$P -I scripts/analysis/gt_pitch_offset.py summary $O/Beltway1_ground.csv
$P -I scripts/analysis/gt_pitch_offset.py imu $D/Beltway1
```

## 增加核心服务

1. 在 `start.sh` 菜单第 `3` 项及以后登记（第 `1` 项固定为文档站，第 `2` 项为 `lio-lab` 容器终端）。
2. 增加启动函数，并在分发中支持序号与短名称。
3. 在本页同步记录依赖、环境变量、端口、参数、启动顺序和停止方式。

## 验证

```bash
npm run docs:build
bash -n start.sh
git diff --check
```

改动 C++ 源码时，需在 `local/curl-lio-noetic-tools:20261008` 中执行对应包的 `catkin_make` / `catkin build` 验证；改动评测或运行脚本时，需执行 `python3 -m py_compile` 及开发集冒烟验证。

## RKO-LIO 离线 Python 环境（宿主机 `ws_rko/venv`）

RKO-LIO `v0.4.3` 源码位于 `algorithms/rko-lio/`，因其 Python 包要求 `Python >= 3.11`（`lio-lab` 容器为 Python 3.8），离线运行环境安装在被 `.gitignore` 忽略的宿主机虚拟环境 `ws_rko/venv`（Python 3.12）中。启动前仍须经全局闸门 `scripts/common/slot.sh`：

```bash
./scripts/common/slot.sh ./ws_rko/venv/bin/python ./scripts/rko/odyssey_rko.py \
  --seq ParkingGarage1 --out outputs/rko/ParkingGarage1
```

## Boreas-RT 数据

- 存放：`/mnt/sata/datasets/boreas-rt/`（只下载 `lidar/`、`imu/`、`applanix/`、`calib/`）。首批序列：`boreas-2024-12-04-14-28`（tunnel，11.5 GiB）、`boreas-2024-12-04-11-45`（skyway，18 GiB）、`boreas-2025-07-18-16-24`（freeway 57 km，约 132 GiB）。2026-12-05 三条序列均已下载完成，日志逐条记为 `VERIFIED OK`（freeway 实际 118 GiB），合计约 148 GB。
- 下载（宿主机，可断点续传、逐文件大小校验）：

```bash
# aria2 静态解包目录、代理与目标目录均可覆盖
ARIA2_TOOLS=/home/lbb/container_home/lio/work/download-tools \
BOREAS_PROXY=http://127.0.0.1:7890 BOREAS_DIR=/mnt/sata/datasets/boreas-rt \
nohup bash scripts/boreas/get_boreas.sh > get_boreas.log 2>&1 &
python3 scripts/boreas/s3size.py boreas-2024-12-04-14-28   # 统计各子目录对象数与体积
# aria2 在部分代理节点上 TLS 握手全部失败时，改用 curl 并发版（同样断点续传、逐文件校验，BOREAS_PAR 默认 8）
BOREAS_PAR=12 nohup bash scripts/boreas/get_boreas_curl.sh > get_boreas.log 2>&1 &
```

- 实测（2026-12-05）：直连 S3（us-west-2）多连接合计约 4 MB/s；经本机代理 7890 约 10 MB/s，但并发 20 时代理出现大量 TLS 握手失败，脚本使用 12 个连接并最多重试 40 轮。代理节点失效时下载会停滞，需更换节点后脚本自动恢复。
- Boreas-RT 只用于跨数据集冻结测试（ADR-0002），不得据其结果调参。适配与冒烟（每条新序列先生成视图并通过 Stage 0）：

```bash
P=ws_rko/venv/bin/python; S=/mnt/sata/datasets/boreas-rt; V=/mnt/sata/datasets/boreas-rt-view
$P -I scripts/boreas/make_view.py $S/<seq> $V/<seq>          # 默认 --imu infilled
$P -I scripts/boreas/check_view.py $V/<seq>                  # Stage 0，失败则退出码 1
scripts/boreas/run_smoke.sh <seq> <max_scans|0> outputs/boreas-smoke/<tag> 1.0   # 宿主机：FAST-LIO2/VAG/KISS-ICP/RKO-LIO + 评测，经 slot.sh，ROS 端口 11600–11601
```

## LIO-SAM 基线（6 轴开环，2026-12-08）

- **源码与构建（已清理，2026-12-09）**：原放在 `third_party/`（被 git 忽略）的 GTSAM 4.0.3 与 LIO-SAM 源码、`third_party/install` 安装前缀以及 `ws_liosam/` 构建目录已在项目收尾时一并删除，不安装系统包。
- **重建步骤**：
  1. 在 `third_party/` 下重新 clone GTSAM（tag 4.0.3）与 LIO-SAM；
  2. 对 LIO-SAM 应用 `experiments/baselines-liosam/liosam_6axis.patch`；
  3. 在容器 `lio-lab` 内按 `experiments/baselines-liosam/REPORT.md` 中的 cmake / `catkin_make` 步骤重新构建到 `third_party/install` 与新的 `ws_liosam/`。
- **配置与运行**：配置 `configs/baselines/liosam/odyssey_liosam.yaml`；运行与评测脚本在 `scripts/baselines/liosam/`，经 `scripts/common/slot.sh` 启动。
- **公平性约束与结果**：见 `experiments/baselines-liosam/README.md`。
