# Newer College (2021 Multi-Cam) 盲测准备进度 (Host: 9950x)

- [x] 检查所有 10 条序列的 rosbag 话题、`/tf_static` 外参、点云字段/时间单位与时间戳单调性
- [x] 生成配置文件 `configs/blind/nc_c0.yaml`（基于 `c0_ie.yaml` 仅修改传感器相关字段并逐项注明来源）
- [x] 编写 `scripts/newer_college/make_view_nc.py` 并生成 `/mnt/nvme/newer_college_view/<seq>/` 全部 10 条序列视图（56 MB，只读无复制点云）
- [x] 复制并扩展离线运行器 `scripts/newer_college/run_nc_offline.py` 与流式泵 `scripts/newer_college/nc_bag_pump.py`
- [x] 运行 `scripts/newer_college/analyze_nc_static.py` 完成起步静止时长与 ≥5 s 静止段分析
- [x] 通过 `scripts/common/slot.sh` (`SLOT_MAX=2`) 完成全 10 条序列前 300 帧 Stage 0 冒烟测试（10/10 通过）
- [x] 汇总生成 `outputs/blind/prep/newer_college/sequences.json` 与 `REPORT.md`
