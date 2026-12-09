# IE-v2 T0c 预锁定阈值（Pre-lock）

主机：9950x
仓库：/home/lbb/container_home/lio-gravity-drift（容器 lio-lab 内 /project）

## 锁定阈值（Carbon 预设，原样写入 PRELOCK）
- 核查 1：BW1-M、BW1-E（15 种子均值）、PG1-A 须同时满足以下各项，任一不过即判"慢跟踪不成立"：
  - t≥5 s 时，max‖e_W‖ ≤ 0.50°；
  - 运动段 P90 ≤ 0.25°；
  - 全程 ‖δb_g,xy‖ 的 P90 ≤ 12.0 °/h；PG1 螺旋段峰值 ≤ 20.0 °/h；
  - t≥10 s 时，100 m 段 |bend_z| ≤ 0.05 m。
  
  PG1-B 若出现 max‖e_W‖ > 1.0° 或 |bend_z| > 0.15 m，判定"冷启动螺旋起步须有短静置或温启动初值"（只记录，不判失败）。
- 核查 2：5 s 滑窗均值 ‖δf_B2,xy‖/g ≤ 0.15°（约 2.6 mg），且 PG1-B 在 30 s 时零偏误差 < 70 °/h。超限则判"B2 在螺旋段有偏"。
- 核查 3：
  - IE3S_M：RMS ≤ 8.0 °/h，最大值 ≤ 15.0 °/h；
  - IE3S_E：RMS(|μ|) ≤ 6.0 °/h，且比 noTheta_E 至少衰减 5 倍；
  - std/σ_rep 落在 [0.7, 1.4] 内。
