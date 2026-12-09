# BLIND-A 进度记录

- 主机：9950x（容器 lio-lab，/project）
- 任务：为 Boreas-RT skyway (boreas-2024-12-04-11-45) 与 freeway (boreas-2025-07-18-16-24) 建立离线视图并完成 Stage 0 冒烟

## 进度日志
- [DONE] 检查冻结二进制 /project/ws_iev2/devel/lib/fast_lio/fastlio_mapping sha256 = 677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d（核验一致）
- [DONE] 核对外参标定文件 T_applanix_lidar.txt 与 T_applanix_dmu.txt：skyway 与 freeway 同 tunnel (boreas-2024-12-04-14-28) 完全一致
- [DONE] skyway (boreas-2024-12-04-11-45) 离线视图构建完成：5627 帧（丢弃 2 帧），117165 条 IMU 样本（200.00 Hz，最大间隔 0.0050 s）
- [DONE] skyway check_view.py 校验通过：STAGE0 PASS（静止重力夹角 0.577 deg，gyro z 相关 0.9995 / 斜率 0.9990，起步静止 9.39 s，静止 |f|=9.7968 m/s^2）
- [DONE] skyway 600 帧离线闭环 Stage 0 冒烟通过：rc=0，eff=1.829x，覆盖率 597/600 (99.50%)，all_finite=true，trajectory.tum 与 states.csv 均无 NaN/Inf，无残留进程
- [DONE] freeway (boreas-2025-07-18-16-24) 离线视图构建完成：30999 帧（丢弃 1 帧），713842 条 IMU 样本（200.00 Hz，最大间隔 0.0050 s）
- [DONE] freeway check_view.py 校验通过：STAGE0 PASS（静止重力夹角 0.155 deg，gyro z 相关 0.9969 / 斜率 0.9941，起步静止 12.16 s，静止 |f|=9.7885 m/s^2）
- [DONE] 三序列一致性核对完成：skyway 与 freeway 的 LiDAR/IMU 时间戳单调、全覆盖、+Z 比力朝向、外参及起步静止时长均与 tunnel 视图及 inventory.json 相符
- [DONE] freeway 600 帧离线闭环 Stage 0 冒烟通过：rc=0，eff=1.707x，覆盖率 597/600 (99.50%)，all_finite=true，trajectory.tum 与 states.csv 均无 NaN/Inf，无残留进程
- [DONE] 生成 outputs/blind/prep/boreas/views.json 与 REPORT.md（含盲测评测入口说明，未运行评测）
