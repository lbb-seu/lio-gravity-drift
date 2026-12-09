# IEV3-D3 进度日志

- [2026-12-08 10:55:19] 启动任务：已阅读 D2 报告、IE_V3_DESIGN、T0B、FINAL3.1、PRELOCK_IEV2，正在调研 E3/FINAL 入图设计背景与 wt_iev3 源码。
- [2026-12-08 11:05:02] 完成 C2/F1/F2/F1+F2 理论推导（含 FINAL3.1/T0B 入图溯源、F1 棘轮与输出系分析、F2 约束最小方差推导及 50/50 分配定理），开始 D2 trace 离线反事实分析。
- [2026-12-08 11:09:45] 完成 D2 trace 全部 5 个静止段与行驶对照的离线反事实（outputs/ie_v3/d3/offline_cf.json）：证实 F2 静止段 dB=0 但强制 50/50 分配，行驶段 dphi RMS 放大 16x；开始在 wt_iev3 实现 ie/v3_variant 开关并在 ws_iev3 构建。
- [2026-12-08 11:17:11] wt_iev3 接入 ie/v3_variant 开关（none|C2|F1|F2|F1F2）并在 ws_iev3 Release 编译通过；默认值 none 逐位一致验证通过（BW1 298/298、IC1 0-54.99s 548/548 逐位一致，55.09s 处 1 点差为 ikd-Tree 异步重建线程）；启动 16 组闭环对比实验（4 方案 x 4 序列，SLOT_MAX=4）。
- [2026-12-08 11:28:10] 闭环实验进度：Highway1 全部 4 组与 InnerCity1 前 2 组已完成（rc=0），其余 10 组运行中。
- [2026-12-08 11:33:29] 全部 16 组闭环实验完成（rc=0，满帧率），开始运行 d3_eval.py 汇总全量指标。
- [2026-12-08 11:49:02] 完成全部评测（d3_eval.json）、VARIANTS.diff 与最终论证对比报告 DESIGN_COMPARE.md，所有交付产物与规则审计通过，任务 IEV3-D3 完成。
