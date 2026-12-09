# IEV3-D2 进度（9950x）

- 2026-12-08 09:45 开始。读完 diag/REPORT.md §4a、IE_V3_DESIGN.md C2/C5、esekfom.hpp update_iterated_dyn_share_ie、laserMapping.cpp IE 主循环、ie_ikfom.hpp（B2、F）。计划：新增 include/ie_v3_trace.hpp + esekfom/laserMapping 中只读 trace 钩子（IEV3_TRACE=1）。
- 2026-12-08 02:03 完成 include/ie_v3_trace.hpp 及 esekfom.hpp/ie_ikfom.hpp/laserMapping.cpp 只读 trace 钩子（IEV3_TRACE=1），ws_iev3 Release 编译通过；启动 notrace 逐位一致验证 + InnerCity1 0-76s 两次 trace 运行。
- 2026-12-08 02:16 完成全部验证与分析：notrace 与盲测 r1 757/757 逐位一致；两次 trace 复现（1.73°/1.56°）及 InnerCity1 全部 5 个静止段、行驶段、Highway1 起步静止段对照完成；51-54 s 账本闭合误差 0.0009%（主推手 LiDAR it=-1 S_BD*HTr_D +101.0%，源头为停车 Q_theta=0 叠加 IMU 传播 P_{phi,bg+wE} 致 reg→+24.2，再经 map_incremental 世界系插图形成 cos=+0.989 指数正反馈）；产出 TRACE_PATCH.diff、REPORT.md、d2_analysis.json。
