# PRELOCK_VS3：VS-2 同构建确认（判据与 VS-2 相同，只修正基线来源）

## 起因
VS-2 判 FAIL，只差 XY（`outputs/vs2/verdict.json`）。VS-2D 与 VS-2E 查明了原因：
- VS-2 的基线 C0 来自旧构建 ws_e1，而 VS-2 本身用的是 ws_vs2。
- ws_vs2 多了 E3 加入的 preprocess/max_range = 150 m 过滤，这是两者唯一的运行时生效差异。
- 换成同构建的 C0 后（outputs/vs2e），V2 与 C0 的 XY 比值为 1.03。

这个结论是事后得到的，所以在此锁定判据，另做一次同批、同构建的确认运行。VS-2 的 FAIL 记录保留，不改。

## 矩阵（ws_vs2 二进制 sha 58a7a14c…，SLOT_MAX = 4，1.5x，同一批交错提交）
- Beltway1：C0 × 3，V2 × 3（交错提交）；
- PG1：C0_PG × 3，V2_PG × 3（交错提交）；
- 配置文件与 VS-2 / VS-2E 完全相同，不改任何参数。

## 判定（基线一律取本批同构建 C0 均值；任一不过即 FAIL）
- **P1，Beltway1 V2（3 次均值）**：
  - 4-DoF Z ≤ 1.30 m；
  - 100 m RPE ≤ 1.05 × C0；
  - 4-DoF XY ≤ 1.10 × C0。
- **P2，Beltway1 V2**：
  - 横滚、俯仰 1.5–3.0 Hz 占比都 ≤ 45%；
  - ‖Δrot‖ 均值 ≤ 0.035°；
  - 3 次 tilt_drift_max 都 ≤ 1.0°。
  - 度量口径同 VS-2，即 Welch(256, Hann, 50%, v_gt ≥ 0.5 m/s)。
- **P4，PG1 V2_PG（3 次均值）**：
  - 100 m RPE ≤ 1.15 × C0_PG；
  - 首段 0–100 m RPE ≤ 2 × C0_PG 首段；
  - 4-DoF Z ≤ 1.02 × C0_PG（考虑运行间波动，留 2% 容差）。
- **运行资格门**同 VS-1：eff_rate ≥ 1.45x，coverage ≥ 99.5%。
- 压力测试（P3）沿用 VS-2 结果，已 PASS，不重跑。
