# LIO 长距离重力与倾角漂移研究

面向多公里级激光惯性里程计（LIO）的长期倾角与高程漂移机理分析、速度补偿重力锚定（VAG）原型与可复现实验基准。

本项目由模板 `lbb-seu/moban` 初始化，遵循“文档作为设计基线、实现与文档同步、统一入口启动、中文 Git 规范”的工作流，独立于通用实验平台目录 `/home/lbb/container_home/lio`。

## 目录结构

- `algorithms/`：完整算法源码（已剔除上游 `doc/`、`.git/`、`build/`、`devel/`、`Log/`、`PCD/`）：
  - `algorithms/vag-fast-lio2/`：集成 `vag_gravity_anchor.hpp` 的 `FAST_LIO` 与 `livox_ros_driver` 消息定义。
  - `algorithms/vag-dlio/`：集成 `vag_gravity_anchor.hpp` 的 `direct_lidar_inertial_odometry`。
- `configs/`：Odyssey 基线、VAG 消融与在线配置、Gate-0 Bunker 消融配置。
- `scripts/`：Odyssey 数据流回放与评测脚本、KISS-ICP/ROS 运行器、Highway 与 Bunker 运行脚本。
- `experiments/`：各阶段实验汇总报告、JSON 数据与独立评审记录（大体积轨迹、日志与构建产物由 `.gitignore` 排除）。
- `docs/`：VitePress 设计基线文档、实验流程、接口契约与架构决策记录（ADR）。

## 快速开始

```bash
./start.sh docs              # 启动本地 VitePress 文档站（菜单第 1 项）
./start.sh --help
```

Docker 编译与实验运行方式见 [环境与启动](docs/development/getting-started.md)；当前研究状态与开发/测试集冻结规范见 [项目概览](docs/guide/overview.md) 与 [ADR-0001](docs/decisions/0001-dev-test-split-and-repo-scope.md)。

## 常用检查

```bash
npm ci
npm run docs:build
bash -n start.sh
git diff --check
```

文档构建和静态校验不代替 C++ 编译与 LIO 评测。

模板来源：`https://github.com/lbb-seu/moban`，提交 `037e6fe8ba372ee202bb937e77ba328bbebfbaa7`，初始化日期 2026-12-04（Asia/Shanghai）。新项目不继承模板 Git 历史与远程地址。
