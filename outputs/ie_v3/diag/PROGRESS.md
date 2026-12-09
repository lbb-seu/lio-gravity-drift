# IE-v3 诊断进度

- 2026-12-08 08:17 开始任务 IEV3-D1（只诊断+方案，不改算法代码、不编译）
- 08:25 A1 静止段统计完成（scripts/ie_v3/a1_static.py → a1_static.json）；陀螺 std 门 0% 帧通过（中位 7.1×/8.3× 阈值）
- 08:27 启动诊断运行 Boreas_freeway×2、Boreas_skyway×2（IEV2 + ie/warm_bg_rad_s=静止段原始陀螺均值），SLOT_MAX=4
- 08:40 A2 起步跳变统计完成（a2_jump.py → a2_jump.json/txt）
- 08:29 A3 b_gz 真值反推（a3_bgz.py → a3_bgz.json）；A3b 泄漏回归（a3b_leak.py → a3b_leak.json）
- 08:33 A4 ForestRoad1 外参混淆检验与逐段相关（a4_theta.py c → a4_theta_c.json）；InnerCity1 逐帧（a4_theta.py a）
- 08:36 A4 InnerCity1 点云体素差分（a4_theta.py b）与 R_W/R_M 倾角（a4d_frames.py）
- 08:40 Boreas_skyway warmstat ×2 完成并评测（a1b_eval_runs.py → a1b_eval_runs.json）；A5 逐序列检查（a5_checks.py）；A2b 静止 B2 伪倾角（a2b_static_b2.py）
- 08:50 等待 Boreas_freeway warmstat ×2（约 09:05 完成），开始撰写 REPORT.md
- 08:44–08:52 A4e InnerCity1 逐段 RPE（a4e_innercity_rpe.py）；A5b B2 χ² 离线拒绝率（a5b_b2_chi2.py，含开发集 BW1-M/PG1/BW1-E 只读）
- 08:55 Boreas_freeway warmstat ×2 完成（rc=0，timeouts=0）并评测：tilt_drift_max 0.929°×2（盲测 IEV2 1.266°）
- 08:58 REPORT.md、IE_V3_DESIGN.md 写入 outputs/ie_v3/diag/；无残留 LIO/roscore 进程（pgrep=0）
