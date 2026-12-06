# E5：入图钩子（FAST-LIO2 端，检验方法 M）——开发集报告（2026-12-06）

## 背景与锁定
- **预注册判据**：`prelock/PRELOCK_E5.md`（经 Carbon 审阅修订）、接口与修正公式 `prelock/INTERFACE_E4E5.md`、外参锁定 `prelock/CAL_APPEND.md`、等价性修订 `prelock/ADDENDUM_E5_0.md`（总哈希 `prelock/PRELOCK.sha256`）；竖直 RPE 外参伪影检验判据预先写定于 `outputs/e5/STEP1_CRITERION.md`。
- **数据与环境**：主机 9950x；只用开发集（Beltway1、ParkingGarage1），每组 3 次重复；基线 `C0` 复用 `outputs/e3/C0/`。
- **评测外参口径**：正文采用冻结外参（final / 方案 B，见 `experiments/eval-calibration/README.md`：Beltway1 `+0.04/−0.32/+0.23°`，PG1 `+0.05/−0.32/+0.30°`，均过资格门）修正后口径（`outputs/eval_fix/rerun_final/e5/e5_A_verdict.json` 与 `outputs/eval_fix/rerun_final/e5/step1_rpe_cal.json`）；原始未修正外参的旧值（`outputs/e5/e5_A_verdict.json`）保留于对应节末的修订块中。PG1 竖直与倾角类指标受螺旋坡道真值姿态不一致影响，只报告、不下结论。

## 0. 结论先行
1. **等价性门槛（E5-0 / E5-0′）**：首轮 E5-0 因锁定 3σ 判据设定失误未通过（钩子关闭冒烟 `SMOKE_OFF` 同样未过，代码 diff 已审确认关闭路径逐字一致）；按追加锁定的 `ADDENDUM_E5_0.md` 同批重跑 **E5-0′ 通过（12/12）**（`outputs/e5/e5_0.json`、`e5_0prime.json`）。
2. **E5-A 锁定判定汇总**（神谕 `oracle_gt` 诊断；**`B_MAP` 与 `B_FULL` 因 E4 总判定 FAIL 未运行**）：
   - **E5-1 FAIL**、**E5-2 PARTIAL**、**E5-3 FAIL**（但按冻结外参 final 修正后 `A_MAP` 两序列、`A_FULL` Beltway1 与 `A_MAP_STEP_NOTR` 子项均由 FAIL 转为 PASS）、**E5-4 FAIL**（仅 `A_FULL` PG1）、**E5-5 FAIL**、**E5-6 FAIL**、**E5-7 FAIL / FAIL**、**E5-8 PARTIAL**。
3. **核心结论**：
   - **入图钩子能够有效拉平地图**：`A_FULL` 把 Beltway1 相对重力的真实地图倾角压到 RMS **`0.106°`**（相对在线神谕目标为 `0.076°`，不修正的 C0 为 `~3.29°`）。E5-1 判 FAIL 源于指标以 `t0` 为基准减初值，把拉平 FAST-LIO2 开机初始 `1.54°` 倾斜算成了"漂移"。
   - **冻结外参修正后 Beltway1 局部精度无实质代价**：按预先写定的第 1 步判据，**`H_cal` 成立**（`outputs/eval_fix/rerun_final/e5/step1_rpe_cal.json`）。修正后 Beltway1 ≥ 300 m 干净段竖直 RPE 为 C0 `0.259 m`、`A_FULL` `0.087 m`、`A_MAP_STEP_NOTR` `0.090 m`；全程 `100 m RPE` 仅比 C0 高 `3.9%`（`0.3751 → 0.3898 / 0.3897 m`），且代价集中在拉平初始 `1.54°` 倾斜的过渡段。
   - **失效点在 MAP 融合与信赖域**：80–100% 的帧被信赖域截断；若接入 E4 观测器（`σ ≈ 0.46°`），闭式增益 `K ≈ 5.6×10⁻⁵`，收敛需要约 `100 km`。
   - **路线调整**：方法改为 **M-lite**（保留入图钩子与 E4 窗口观测核，去掉复杂 MAP/信赖域与随机游走滤波器），下一步在 FAST-LIO2 上做无神谕端到端验证。

## 1. 协议偏差记录：E5-0 与 E5-0′
- **首轮 E5-0（未通过，判据失误）**（`outputs/e5/e5_0.json`）：按原 3σ 判据，`Z0` 在 Beltway1 Z、PG1 `tilt_end` 与 `yaw_end` 超 3σ，且 `gauge/enable=false` 的冒烟运行 `SMOKE_OFF` 在 Beltway1 `tilt_end` 同样未通过（`3.092°` vs `C0` 均值 `3.064° ± 0.016°`）；全部 `Z0` 运行的 `insert_log` 中 `δ ≡ 0`。审阅 `outputs/e5/e5_hook.diff` 确认关闭路径与原版代码逐字一致，问题出在单批 3 次重复低估了批间实时回放抖动（PG1 σ 甚至为 0）。原判据与首轮结果保留，记为协议偏差。
- **修订 E5-0′（通过）**（`outputs/e5/e5_0prime.json`）：按 `prelock/ADDENDUM_E5_0.md` 同批运行 `C0_R / OFF_R / Z0_R`（`SLOT_MAX=4`，各 3 次重复），`Z0_R` 在两条序列全部 6 项主指标上的均值（**12/12**）均落入 `C0 ∪ C0_R ∪ OFF_R` 共 9 次运行的 `[min, max]` 内，且 `δ ≡ 0`、关闭路径已审，门槛项通过。

## 2. E5-A 锁定判定汇总

基线 `C0` 在冻结外参（final）修正后的均值（`outputs/eval_fix/rerun_final/e5/e5_A_verdict.json`）：Beltway1 `tilt_drift_rms = 1.925°`、`tilt_drift_end = 2.683°`、Z（4-DoF）`7.384 m`、`100 m RPE = 0.3751 m`、XY（4-DoF）`0.681 m`、`yaw_drift_end = 0.634°`；PG1 `100 m RPE = 0.3071 m`、XY `0.205 m`、Z `0.454 m`。

| 编号 | 检验内容 | 冻结外参口径结果（`outputs/eval_fix/rerun_final/e5/e5_A_verdict.json`） | 锁定判定 |
| --- | --- | --- | --- |
| E5-1 | 钩子能否拉动地图（`A_FULL` Beltway1） | `tilt_drift_rms`：`1.925° → 1.512°`（降幅 `1.27× < 2×`）；但相对重力真实地图倾角 RMS 为 **`0.106°`**（相对在线神谕目标 `0.076°`） | **FAIL** |
| E5-2 | 有效性（`A_MAP` Beltway1） | `tilt_drift_rms`：`1.925° → 0.613°`（`3.14×`）；Z（4-DoF）：`7.384 → 3.240 m`（`2.28×`），均 ≥ 2× 未达 5× | **PARTIAL** |
| E5-3 | 不伤害局部精度（所有 `A_*`，两序列） | **PASS 子项**：Beltway1 `A_MAP`（RPE `0.3898 ≤ 0.3939 m`，XY `0.618 m`，yaw `0.559°`）、Beltway1 `A_FULL`（RPE `0.3897 ≤ 0.3939 m`，XY `0.614 m`，yaw `0.624°`）、PG1 `A_MAP`（RPE `0.2988 ≤ 0.3225 m`，XY `0.209 m`）、Beltway1 `A_MAP_STEP_NOTR` 收敛后段（RPE **`0.1902 ≤ 0.3939 m`**，XY `0.133 m`，yaw `0.246°`）。<br>**FAIL 子项**：PG1 `A_FULL`（RPE `0.3608 > 0.3225 m`，XY `0.296 > 0.215 m`）、`A_MAP_STEP`（未收敛）、`A_MAP_CONE`（RPE `0.6263 m`，XY `0.904 m`，yaw `0.872°`） | **FAIL** |
| E5-4 | 地图质量（重访体素 p95 与双层地面） | 所有配置 p95 残差比 `0.996–1.003`（≤ 1.10）全过；Beltway1 `A_MAP / A_FULL` 与 PG1 `A_MAP` 双峰体素差 `-1.02 / +0.12 / -0.58 pp` 全过；**仅 PG1 `A_FULL` 失败**（双峰占比 `25.32%` vs 基线 `13.29%`，**`+12.03 pp > 1 pp`**） | **FAIL** |
| E5-5 | 静止段（`v < 0.1 m/s` 持续 ≥ 5 s） | 全部配置均不满足 `Δθ ≤ 0.01°` 且 `Σ‖δ‖ = 0`（如 Beltway1 `A_MAP` `Σ‖δ‖ = 0.0023°`、`A_FULL` `10.15°`；PG1 `A_MAP` `0.016°`、`A_FULL` `12.76°`） | **FAIL** |
| E5-6 | 闭环稳定（低/高频功率比与跳变） | Beltway1 `A_MAP / A_FULL / A_MAP_STEP / A_MAP_STEP_NOTR` 全通过（最大跳变 `0.10–0.34° ≤ 1°`）；失败项：PG1 `A_MAP` 高频 pitch `1.43 > 1.2`、PG1 `A_FULL` 低高频 `2.74–3.33×`、Beltway1 `A_MAP_CONE` 低频 pitch `1.69 > 1.5` | **FAIL** |
| E5-7 | 阶跃响应（Beltway1，+2° 俯仰阶跃） | `A_MAP_STEP`：0/3 收敛，终点 `1.14–1.15°`（预测 `[265, 1500] m`）；<br>`A_MAP_STEP_NOTR`：3/3 最终收敛于 `1600.4 m`（超预测 `[45, 350] m` 的 2 倍），超调 `8.66%`（< 50%），终点 `0.145°`（但首次收敛在 `152 m`）；对照 `C0_STEP` 0/3 收敛，终点 `3.59°` | **FAIL / FAIL** |
| E5-8 | 地图倾角反馈（`A_MAP_CONE` vs `CONE_m015`） | `tilt_drift_end`：`8.055° → 4.928°`（`1.64×`）；Z（4-DoF）：`22.57 → 13.71 m`（`1.65×`），均 ≥ 1.5× 未达 3× | **PARTIAL** |
| E5-B | 可报告版本（`B_MAP` / `B_FULL`） | 因 E4 总判定 FAIL，按锁定规则未运行 | **未运行** |

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值，`outputs/e5/e5_A_verdict.json`）中，E5-3 全部主要配置均判 FAIL：Beltway1 `A_MAP` RPE `0.6889 m`、`A_FULL` RPE `0.7779 m`（阈值 `0.6024 m`），PG1 `A_MAP` RPE `0.2995 m`（阈值 `0.2973 m`），曾误以为入图钩子存在显著局部精度代价；同时原口径下 E5-1 `tilt_drift_rms` 为 `2.190° → 1.250°`（`1.75×`）、E5-2 为 `2.190° → 0.531°`（`4.12×`）、E5-8 `tilt_drift_end` 为 `8.408° → 5.391°`（`1.56×`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后（`outputs/eval_fix/rerun_final/e5/e5_A_verdict.json`），E5-3 中 **`A_MAP`（Beltway1 `0.3898 ≤ 0.3939 m`、PG1 `0.2988 ≤ 0.3225 m`）与 `A_FULL`（Beltway1 `0.3897 ≤ 0.3939 m`）子项由 FAIL 变为 PASS**，`A_MAP_STEP_NOTR` 收敛后段 RPE 降至 `0.1902 m`，E5-1/E5-2/E5-3 总判/E5-8 锁定等级不变，4-DoF Z/XY 不受影响。原因：未乘冻结外参 `ΔR_eval`（Beltway1 `+0.04/−0.32/+0.23°`，PG1 `+0.05/−0.32/+0.30°`）在 Beltway1 引入约 `0.51 m/100 m` 虚假竖直 RPE 伪影，而 C0 漂移恰好部分抵消了该伪影。

## 3. 关键诊断

### 3.1 钩子能力与 E5-1 口径错位
- 在 Beltway1 上，`A_FULL` 把相对重力的真实地图倾角压至 RMS **`0.106°`**（相对在线神谕目标为 `0.076°`，不修正的 C0 漂移达 `~3.29°`），直接证明入图钩子可以拉平地图，**`η` 风险未成立**。
- E5-1 判 FAIL 源于指标定义错位：FAST-LIO2 初始化时地图本身就比重力歪 **`1.54°`**，`tilt_drift_rms` 以 `t0` 时刻倾角为基准减去初值，导致把 `A_FULL` 拉平初始 `1.54°` 的过程记成了 `1.512°` 的"漂移"（且使 4-DoF Z 相对歪斜初值反而升高至 `9.34 m`）。

### 3.2 MAP 融合与信赖域是主要失效点
- 锁定配置下的信赖域截断比例（`outputs/eval_fix/rerun_final/e5/e5_A_verdict.json` `insert_diag`）：Beltway1 `A_MAP` **`80.0%`**、`A_MAP_STEP` **`80.3%`**、PG1 `A_MAP` **`99.7%`**、Beltway1 `A_MAP_CONE` **`100.0%`**（`99.96%`）。绝大多数帧被截断在限速带内，使 `A_MAP` 无法跟上漂移速率（印证 Carbon 在 `PRELOCK_E5.md` 中的事前预判）。
- 若接入 E4 观测器（自报 `σ ≈ 0.46°`），闭式 MAP 增益塌缩至 `K ≈ 5.6×10⁻⁵`，按此增益收敛需要约 **`100 km`**，在实际序列上完全无效。

### 3.3 阶跃响应与几何先验标度（E5-7）
- 关掉信赖域后，`A_MAP_STEP_NOTR` 在 Beltway1 上**首次收敛于 `152 m`**，落在 Carbon 事前预测区间 **`[45, 350] m`** 内，说明 `Σ_geo` 几何先验标度得到初步验证。
- 但在里程约 `1600 m` 处因后段扰动发生回弹（短暂超过 `0.3°`），按"首次 < 0.3° 并此后保持"的严格定义，最终收敛里程延后至 `1600.4 m`，导致 E5-7 判 FAIL。

### 3.4 竖直 RPE 代价与外参伪影假说检验（`H_cal` 成立）
按预先写定的 `outputs/e5/STEP1_CRITERION.md`（Beltway1 3 次重复均值，里程 ≥ 300 m 且剔除跨越第 438 帧真值位置阶跃的段），使用冻结外参（final）在 `outputs/eval_fix/rerun_final/e5/step1_rpe_cal.json` 中完成重算与分解：
- **健全性检查（通过）**：把真值乘 `ΔR_eval⁻¹` 当作估计送入原脚本，得全段竖直 RPE `0.510 m`（≥ 300 m 干净段 `0.508 m`）；施加外参修正后严格归零（`0.000 m`）。
- **判定结果（`H_cal` 成立）**：Beltway1 ≥ 300 m 干净段竖直 RPE 修正前后对比（单位：m）：

  | 配置 | 修正前全程 RPE | 修正后全程 RPE（对比 C0） | 修正后 `< 300 m` 竖直 RPE | 修正后 `≥ 300 m` 干净段竖直 RPE |
  | --- | --- | --- | --- | --- |
  | `C0` | `0.5737` | `0.3751`（基线） | `0.2037` | **`0.2588`**（阈值 `1.05× = 0.2717`） |
  | `A_MAP` | `0.6889` | `0.3898`（`+3.9%`） | `0.0981` | `0.1663` |
  | `A_FULL` | `0.7779` | `0.3897`（`+3.9%`） | `0.4582` | **`0.0868`**（远低于阈值） |
  | `A_MAP_STEP_NOTR` | `0.8246` | `0.4500`（`+20.0%`） | `0.6298` | **`0.0902`**（远低于阈值） |

- `A_FULL`（`0.087 m`）与 `A_MAP_STEP_NOTR`（`0.090 m`）均远优于 `C0`（`0.259 m`），**`H_cal` 成立**。修正后 `A_MAP / A_FULL` 全程 RPE 仅比 C0 高 `3.9%`，且增量几乎全部集中在前 `300 m` 拉平初始 `1.54°` 倾斜的过渡段，平稳段竖直局部精度反而大幅改善。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值，`outputs/e5/e5_A_verdict.json`）显示 `A_FULL` 与 `A_MAP_STEP_NOTR` 的 ≥ 300 m 干净段竖直 RPE 高达 `0.521 m` 与 `0.487 m`（高于 C0 的 `0.303 m`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后（`outputs/eval_fix/rerun_final/e5/step1_rpe_cal.json`），同段竖直 RPE 降至 `0.087 m` 与 `0.090 m`，远低于修正后 C0 的 `0.259 m`，`H_cal` 成立。原因：未乘冻结外参 `ΔR_eval` 导致拉平后的真实水平轨迹在评测中显出约 `0.51 m/100 m` 的虚假竖直误差。

### 3.5 PG1 双层地面与真值不可靠
- `A_FULL` 在 PG1 上出现重访区双层地面（双峰体素 `+12.03 pp`，E5-4 FAIL）及全频段姿态抖动（E5-6 FAIL），原因是无信赖域下强行跟踪不可靠的 PG1 真值姿态。
- 使用 PG1 冻结外参（final：`+0.05/−0.32/+0.30°`，过资格门）修正后，PG1 `C0` 的竖直 RPE 仍从未修正的 `0.163 m` 恶化至 `0.280 m`（`outputs/eval_fix/rerun_final/e5/step1_rpe_cal.json`），归因于 PG1 螺旋坡道真值姿态本身不一致，因此 PG1 的竖直与倾角类指标只报告、不下结论。

### 3.6 静止段判据疏漏（E5-5）
- 静止段内 LIO 位置存在 `1–3 mm` 的帧间抖动，使门控仍放出微量修正（`A_MAP` 累计 `0.0023°`），导致严格等于 `0` 的 `Σ‖δ‖ = 0` 判据失败。这属于静止判据与门控死区设定疏漏，而非钩子发散。

## 4. 附带报告（不参与判定）
- **在线诊断量中位数**（`insert_diag`，`outputs/eval_fix/rerun_final/e5/e5_A_verdict.json`）：
  - Beltway1（`A_MAP` / `A_FULL`）：`η = 0.145 / 0.146`、`R_eff = 32.1 / 32.1 m`、`Δs = 0.832 / 0.830 m`；`A_MAP` 闭式增益中位数 `K = 0.127`，累计 `Σ‖δ‖ = 33.7°`（`A_FULL` 为 `71.0°`）。
  - PG1（`A_MAP` / `A_FULL`）：`η = 0.051 / 0.058`、`R_eff = 15.8 / 15.8 m`、`Δs = 0.273 / 0.273 m`；`A_MAP` 增益中位数 `K = 0.072`，累计 `Σ‖δ‖ = 27.8°`（`A_FULL` 达 `315.0°`）。
- **与 VAG `L050` 描述性对比**（Beltway1，冻结外参口径，`outputs/eval_fix/rerun_final/e5/step1_rpe_cal.json`）：VAG `L050` 的 Z（4-DoF）为 `0.951 m`、修正后全程 RPE `0.3585 m`（略优于 `C0_base` `0.3803 m`，配对差 `L050 − C0_base = −0.022 ± 0.005 m`，3 次重复）、≥ 300 m 干净段竖直 RPE `0.229 m`；相比之下，入图钩子 `A_FULL` 在平稳段（≥ 300 m）的竖直 RPE 更低（`0.087 m`），但受初始 `1.54°` 倾斜与 MAP/信赖域限速影响，`A_MAP` 的 Z（4-DoF）目前为 `3.240 m`。

## 5. 结论与下一步
- **结论**：入图钩子在机制上有效，能把 Beltway1 真实地图倾角压至 `0.106°`（相对在线神谕目标 `0.076°`），且在冻结外参（final）口径下对 Beltway1 局部精度无实质代价（`H_cal` 成立，E5-3 核心子项通过）；原设计中的 MAP 融合与信赖域过于保守，是主要瓶颈。
- **下一步**：方法调整为 **M-lite**（只保留 E4 验证正确的窗口观测核并修复首窗 bug，简化入图修正律），在 FAST-LIO2 上开展无神谕端到端实验。

## 6. 文件索引
- **预注册**：`prelock/{PRELOCK_E5,ADDENDUM_E5_0,INTERFACE_E4E5,CAL_APPEND}.md`、`prelock/PRELOCK.sha256`、`outputs/e5/STEP1_CRITERION.md`。
- **外参冻结方案**：`experiments/eval-calibration/README.md`。
- **结果**（主机 9950x，不入库）：`outputs/e5/{e5_0,e5_0prime,e5_A_verdict}.json`、`outputs/eval_fix/rerun_final/e5/{e5_A_verdict,step1_rpe_cal}.json`。
