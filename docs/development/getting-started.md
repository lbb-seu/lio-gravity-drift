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

> 完整的单命令编译与 Step 1 参数扫描脚本将在统一改造 `scripts/` 路径后补充到本页及 `start.sh`。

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
