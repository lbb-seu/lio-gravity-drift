# 第一阶段 step 2：Bunker metadata / 实际配置只读核验

结论：当前搜索范围未找到可归属于 Bunker 采集设备的 Ouster sensor metadata、工厂 LiDAR–IMU 变换、采集驱动版本或 IMU profile。不能验证单位外参正确，也不能据此断言其错误。所有设备实测缺项在 comparison.json 为 null；没有套用官方样例或其他数据集标定。未修改参数、代码、原文档或 results。

## 搜索范围和边界

先阅读 AGENTS.md、项目概览、Bunker 开发文档及 input-audit.json（后者较大，初次合并输出截断；本项引用其已记录索引/抽样结论，未重新全读 115GiB）。有界文件名搜索完整范围、深度、文件计数和命中路径保存在 search-audit.json。磁盘顶层先列目录，仅进入 Bunker、学校数据集、datasets 与已知 LIO 研究工作区 lio/CE_nav/CURL-LIO/Ultra-Fusion；排除 .git、build、devel、install、node_modules 等。未读取私人目录或密钥、未扫描网络、未连接传感器、未安装/启动驱动、未更改 Docker/代理。

`/mnt/nvme/Bunker` 当前有 11.txt 和四个 bag：原审计三包之外另有 `20260720_163241.bag`。本阶段不扩大三包诊断对象，未读第四包内容；同目录没有 metadata sidecar。11.txt 是 MEI 相机内参，不含雷达外参。学校数据集目录只有13个 split_campus bag；未读内容。其他 filename 命中包括 FAST-LIO 上游 ouster64 配置、Newer College OS0 适配和其他实验的 metadata/driver.log；路径所属均是其他数据集/软件/实验，未认作 Bunker 设备资料。此为有界搜索，不能证明整台主机绝无另存元数据。

容器中 `/opt/ros/noetic/share` 与 `/workspace` maxdepth 4 的 `*ouster*` 路径查询未命中；进程 argv 未发现 ouster、os_cloud_node 或 rosmaster。没有可读的既有 live ROS 参数/设备 metadata。这只描述本机当前复现环境，不代表录包机未安装驱动。

## 已知与待确认

| 项目 | 已知 | 待确认/限制 |
| --- | --- | --- |
| 输入 | 已有审计：points 为 os_sensor、IMU 为 os_imu；64 ring、约10Hz/100Hz | 不能反推 OS0/OS1/OS2 型号、序列号、固件或 profile |
| 话题 | 三包既有索引审计无 TF/metadata；标准 sensor_msgs 消息 | schema 和 frame 字符串不能证明录包驱动已施加哪一变换 |
| metadata | 当前未找到属于本设备的文件 | imu_to_sensor_transform、lidar_to_sensor_transform、方向及平移单位均未知；不填通用 mm 默认值 |
| 同步 | 算法当前操作值可查 | 传感器 timestamp_mode、驱动时钟/变换/IMU profile 和采集驱动版本未知 |
| 标定假设 | 用户“内置IMU坐标重合”作为当时操作假设 | 不是工厂标定或实测，不以算法运行结果追认 |

## 三算法配置对照

comparison.json 保存每个当前配置与长包归档配置的路径、SHA256 和逐字节相等结果。三者当前 bunker.yaml 与实际长包归档 bunker.yaml 均一致：R=I、t=0；平移按米、R 为无量纲行主序3×3矩阵。归档 rosparams 同时交叉核对 DLIO/FAST；BIEVR 直接读取 YAML，其 rosparams.yaml 只有 ROS 全局参数，不能用其缺项否定已加载标定。

- DLIO 的 `baselink2imu` 和 `baselink2lidar` 在应用代码中的含义分别是 IMU→base、LiDAR→base（不能按变量英文名误读逆方向）。因此 `T_imu_sensor = inverse(T_base_imu) * T_base_sensor`，当前为 I/0。`odom.computeTimeOffset=true` 是点时间与扫描参考时间的对齐代码，不是已标定的 IMU–LiDAR 时间偏移，也不能写作“所有时间对齐关闭”。未找到该配置的在线外参估计字段。
- FAST 的 `extrinsic_R/T` 为 LiDAR→IMU，代码 `p_imu=R*p_lidar+t`；`time_sync_en=false`、`time_offset_lidar_to_imu=0 s`、`extrinsic_est_en=false`。IMU 回调实现把该 offset 从 IMU header 秒数扣除；当前零值未造成数值调整。
- BIEVR 的 calibration 为 `T_I_L`（LiDAR→IMU）；config_loader 明确这一方向。未在 Bunker YAML 发现 time_sync/time_offset/在线外参估计字段，记作不存在/未知，不虚填 false/0。

代码证据：DLIO `src/dlio/odom.cc:225–249, 579, 666–668, 1390–1403`；FAST `src/laserMapping.cpp:190–216, 341–347, 769–770`；BIEVR `BIEVR/include/bievr_lio/config_loader.h:296–301`（均在各算法 src 源码目录下）。这些说明本机算法使用语义，不能说明采集驱动是否对原始 IMU/点云转换。

## 完成本项所需的外部原始证据

应补该 Bunker 设备带型号/序列号关联的 sensor_info/metadata 原件，包含 imu_intrinsics（imu_to_sensor_transform）及 lidar_intrinsics（lidar_to_sensor_transform）并保留单位定义；另需录包时 Ouster 驱动版本/commit、launch/参数/日志，以及 IMU/UDP profile、timestamp_mode、点云 frame 与 transform 配置。取得后才可按方向和单位组合变换，比较是否与当前 I/0 一致；本阶段不建议调参。

## 验证

新增 JSON 可解析；归档与当前配置的 SHA256/字节相等检查已执行。仅生成本目录小型诊断产物，无业务代码变更、无新运行实验。项目统一 docs:build、bash -n、git diff --check 由主任务汇总执行。
