# VAG 水平 XY 变差机理诊断报告

日期：2026-12-05
主机：`9950x`，`lio-lab` 容器内的轻量 Python 分析，没有新跑任何 LIO。
诊断对象：
- 已有运行结果（只读）：Boreas-RT tunnel 冒烟（`outputs/boreas-smoke/stage2/`），Odyssey 开发集 Step 1（`outputs/step1/`）。
- 测试集上的已有结果（只做只读诊断，不据此调参）：`HighwayTunnel2`、`Highway1`（`/home/lbb/container_home/lio/work/paper-highway/runs/`）。
诊断方式：Claude 与 Gemini 4 Neon 各自独立诊断，再交叉核对。Neon 原文存于 `reviews/`，本报告只采用 Claude 复算核实过的数字。

---

## 1. 结论摘要

1. **根因是 VAG 的重力观测本身构成了闭环。**
   - 闭环的路径：VAG 从滤波器自己的后验位置做差分得到体速度，再做 5 帧中心斜率得到运动加速度，用来构造重力方向观测 `u_meas`。
   - 一旦重力行把姿态拉偏，IESKF 会通过旋转与平移之间的耦合同步改动位置。改动后的位置经过差分，又变成一个虚假的加速度，进一步污染 `u_meas`。
   - 范数门控只检查 `‖g_raw‖ − G`，对水平方向的误差是二阶不敏感的，拦不住这条闭环。
2. **用真值速度重算时，重力观测本身是好的。** 用 GT 速度离线重算 `u_meas`，误差中位数在 1° 左右，说明"重力锚定"这个思路成立，坏在观测的构造方式。
   - 换成后验速度后，误差会先于状态倾角发散：Boreas 第 124–126 s，观测误差 19° → 21° → 49°，而状态倾角误差此时才 3.6° → 5.5° → 12°。
3. **闭环在开发集上表现为约 2.1 Hz 的振铃，平时不发散。**
   - Beltway1 横滚/俯仰两轴每帧更新量的谱峰：C0 基线没有这个峰，`λ=0.5` 时出现在 2.10 / 2.11 Hz。
   - 1.5–3 Hz 频段的能量占比从 29.9% / 33.7% 升到 56.3% / 66.5%。
   - 每帧平均姿态更新量从 0.0127° 增至 0.0864°，平均有效特征数从 6177 降到 5484（−11%），每帧平均位置更新量从 0.0039 m 增至 0.0087 m。
4. **少数开阔路段会发散成十几度的失控。**
   - Boreas tunnel：123.8–133.6 s 出现 4 段倾角超过 3° 的偏离，最大 14.4°；全程 3.3% 的时间倾角超过 3°。
   - `HighwayTunnel2`：17 段偏离，最大 18.2°（测试集未重算，待冻结评测时按序列外参重算）。
5. **XY 的损失主要通过永久性航向误差传递出来。** 把航向误差从每段位移中去掉后重新积分（NoYaw 反事实）：
   - `HighwayTunnel2`：4-DoF XY 从 FL2 128.96 m / VAG 140.96 m，变为 FL2 114.24 m / VAG **12.74 m**。终点航向误差 FL2 +7.43°，VAG +11.71°（4-DoF XY 对外参不变；NoYaw 与航向误差为测试集未重算值，待冻结评测时按序列外参重算）。
   - Boreas tunnel：从 1.26 m / 2.61 m 变为 0.19 m / 0.67 m。终点航向误差 +1.08° / +2.26°。这条序列去掉航向后 VAG 仍然更差，说明 Boreas 上不全是航向的问题。
   - 也就是说，VAG 确实修好了倾角，但失控期间留下的航向偏差把收益抵消了。
6. **一个附带发现：原版 FAST-LIO2 的在线重力状态其实在跟踪地图倾斜，但滤波器严重过度自信。**
   - FAST-LIO2 的 S² 重力状态表达在地图坐标系下。重力没有过程噪声，`σ_g` 从 0.181° 坍缩到 0.011°，估计在约 130 s 后基本冻结，实际误差停在 1.42°（`outputs/eval_fix/rerun_final/vagxy/map_gravity_Beltway1_C0_rep1_odyssey.txt`）。
   - 按单自由度近似的 NEES（归一化估计误差平方，用来检验估计器是否一致；一致时应接近自由度数）在终点约为 1.6×10⁴。
   - 对设计的意义见 [地图规范漂移设计](../../docs/design/map-gauge-drift.md)。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）核心机理（后验速度闭环、约 2.1 Hz 共振、开阔段失控、NoYaw 反事实）不变；§1.4–1.5 中 `HighwayTunnel2` 的倾角偏离、NoYaw 与航向误差属测试集未重算值，待冻结评测时按序列外参重算（4-DoF XY 对外参不变）；§1.6 中 Beltway1 在线重力终点误差原为 1.70°、终点 NEES 原为 2.3×10⁴；按冻结外参（final，见 experiments/eval-calibration/README.md）修正后分别为 1.42° 与 1.6×10⁴（`outputs/eval_fix/rerun_final/vagxy/map_gravity_Beltway1_C0_rep1_odyssey.txt`）。原因：原评测未对 Odyssey 真值施加逐序列冻结外参 `ΔR_eval`（Beltway1 RPY +0.04/−0.32/+0.23°）。

---

## 2. 关键数据

### 2.1 Boreas tunnel：误差增长与失控（冻结参数，单次运行）

| 指标 | FAST-LIO2 | VAG |
| --- | --- | --- |
| 4-DoF XY RMSE（全程对齐） | 1.26 m | 2.61 m |
| NoYaw 反事实 XY | 0.19 m | 0.67 m |
| 航向误差 RMS / 终点 | 0.81° / +1.08° | 1.68° / +2.26° |
| `tilt_drift` p50 / p95 / max | 1.46° / 1.51° / 1.62° | 0.12° / 1.10° / 14.36° |
| 倾角 >3° 的时间占比 | 0% | 3.3%（123.8–133.6 s，4 段） |
| `g_meas` 误差中位数 / p95（后验速度） | 1.09° / 3.13° | 1.57° / 8.18° |
| `g_meas` 误差中位数 / p95（GT 速度） | 0.86° / 2.47° | 0.86° / 2.47° |

失控段的时间线（`vag_gmeas_replay.py`，每秒一行）：

| t (s) | 有效特征 | g 观测误差（后验速度） | g 观测误差（GT 速度） | 状态倾角误差 |
| --- | --- | --- | --- | --- |
| 117–121 | 4490–6600 | 3.5–4.6° | 1.2–2.9° | 0.34–0.48° |
| 122 | 5663 | 8.74° | 1.31° | 0.50° |
| 123 | 3326 | 13.11° | 1.28° | 1.43° |
| 124 | 2809 | 18.98° | 0.87° | 3.60° |
| 125 | 2421 | 21.06° | 1.20° | 5.49° |
| 126 | 3145 | 48.77° | 1.21° | 12.08° |
| 127–131 | 2374–5779 | 19.7–24.5° | 1.1–1.8° | 14.0° → 4.1° |

在 0–120 s 区间（覆盖整段隧道 88–116 s），VAG 的水平误差并不比基线大：以前 20 s 做 SE(3) 对齐，120 s 时 VAG 为 6.0 m，FL2 为 6.9 m。

### 2.2 开发集：振铃与地图质量（Step 1 已有结果，`rep1`）

| 配置 | 横滚/俯仰两轴 1.5–3 Hz 占比 | 谱峰 | 平均 \|Δrot\| | 最大 \|Δrot\| | 平均 \|Δp_upd\| | 平均有效特征 |
| --- | --- | --- | --- | --- | --- | --- |
| C0_base | 29.9% / 33.7% | 4.52 / 4.91 Hz | 0.0127° | 0.075° | 0.0039 m | 6177 |
| L050（λ=0.5） | 56.3% / 66.5% | 2.10 / 2.11 Hz | 0.0864° | 0.609° | 0.0087 m | 5484 |

在开发集上，λ=0.5 的 VAG 未出现闭环失控：Beltway1（3 次重复）最大 `tilt_drift` 为 0.54°，无 >3° 偏离（`outputs/eval_fix/rerun_final/vagxy/tilt_xy_Beltway1_odyssey.txt`）；ParkingGarage1（3 次重复）最大 `tilt_drift` 为 3.58–3.60°（>3° 时间占 8.1–8.4%，33–34 次偏离；`outputs/eval_fix/rerun_final/vagxy/tilt_xy_ParkingGarage1_odyssey.txt`），原因是起步重力初值偏差叠加 PG1 坡道真值姿态不一致（`outputs/eval_fix/pgcal/pgcal.json`），不是闭环失控（PG1 倾角类指标只报告、不下结论）。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）称 Beltway1 / ParkingGarage1 上 L050 最大 `tilt_drift` 为 1.10° / 2.99° 且均无 >3° 偏离；按冻结外参（final，见 experiments/eval-calibration/README.md）修正后，Beltway1 降为 0.54° 且无 >3° 偏离（`outputs/eval_fix/rerun_final/vagxy/tilt_xy_Beltway1_odyssey.txt`），PG1 为 3.58–3.60°、>3° 时间占 8.1–8.4%（33–34 次偏离，`outputs/eval_fix/rerun_final/vagxy/tilt_xy_ParkingGarage1_odyssey.txt`），归因于起步重力初值与 PG1 坡道真值姿态不一致，并非闭环失控（PG1 倾角类指标只报告、不下结论）。原因：原评测未对 Odyssey 真值施加逐序列冻结外参 `ΔR_eval`（Beltway1 RPY +0.04/−0.32/+0.23°、PG1 +0.05/−0.32/+0.30°），且 PG1 真值存在姿态不一致。

### 2.3 原版 FAST-LIO2 的在线重力（Beltway1 C0_base rep1，`map_gravity_tracking.py`）

| t (s) | 地图倾角（真实向上方向 vs 初始 g） | 在线 g 误差 | 自报 σ_g | NEES（单自由度近似） |
| --- | --- | --- | --- | --- |
| 0 | 0.06° | 0.06° | 0.181° | 0.1 |
| 98 | 1.43° | 0.92° | 0.015° | 3.6×10³ |
| 131 | 2.41° | 1.60° | 0.014° | 1.4×10⁴ |
| 230 | 2.67° | 1.42° | 0.011° | 1.6×10⁴ |

只作诊断：用在线 g 对输出轨迹做逐帧增量调平后（来源：`outputs/eval_fix/rerun_final/vagxy/map_gravity_{Beltway1,ParkingGarage1}_C0_rep1_odyssey.txt`）：
- Beltway1：4-DoF Z RMSE 7.15 → 5.89 m，倾角 RMS 1.89° → 1.18°，XY 0.59 → 0.60 m。
- ParkingGarage1：Z 0.45 → 0.15 m（对外参不变），倾角 RMS 2.60° → 0.48°、起步初始重力误差 2.70°（PG1 倾角类指标只报告、不下结论）。

用户已明确否决"只在输出端调平"作为方法：它不修正地图，本质上等同于后处理。这组数据只用来说明 FAST-LIO2 的重力状态确实携带了地图倾斜的信息。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）中 Beltway1 地图倾角为 0.28 / 1.57 / 2.67 / 2.88°、在线 g 误差为 0.28 / 1.19 / 1.80 / 1.70°、NEES 为 2.4 / 6.1×10³ / 1.7×10⁴ / 2.3×10⁴，增量调平倾角 RMS 为 2.09° → 1.39°（PG1 原为 2.59° → 0.48°，起步误差 2.37°）；按冻结外参（final，见 experiments/eval-calibration/README.md）修正后，Beltway1 地图倾角为 0.06 / 1.43 / 2.41 / 2.67°、在线 g 误差为 0.06 / 0.92 / 1.60 / 1.42°、NEES 为 0.1 / 3.6×10³ / 1.4×10⁴ / 1.6×10⁴，增量调平倾角 RMS 为 1.89° → 1.18°（Z、XY 不变）；PG1 倾角 RMS 为 2.60° → 0.48°、起步误差为 2.70°（PG1 倾角类指标只报告、不下结论；来源：`outputs/eval_fix/rerun_final/vagxy/map_gravity_{Beltway1,ParkingGarage1}_C0_rep1_odyssey.txt`）。原因：原评测未对 Odyssey 真值施加逐序列冻结外参 `ΔR_eval`，滤波器严重过度自信的结论不变。

---

## 3. 两方独立诊断的异同

- **一致的部分**：闭环来自后验位置差分；范数门控对水平误差不敏感；失控发生在开阔路段；XY 损失主要经由航向传递。
- **Neon 补充、已由 Claude 复算证实的部分**：开发集上普遍存在 2.1 Hz 共振峰；NoYaw 反事实；有效特征下降 11%；NEES 约 1.6×10⁴。
- **Neon 的说法中未复算、仍属"待验证"的部分**：
  - 杠杆臂 `L_eff` 的临界值 4.59 m/rad 及各路段实测值；
  - 隧道内外的分段统计；
  - 航向误差的逐项预算；
  - "2.1 Hz 是延迟微分造成的相位穿越"。最后这一条要用滑窗长度扫描来证伪，见设计文档中的 T2B。
- **Claude 自我更正**：初稿中"失控期间 XY 误差从 8.6 m 涨到 13 m"一说有误。当时脚本错误地解包了 `align_yaw_xyz` 的返回值，导致没有做对齐，该数字作废。同样被推翻的还有"倾角 12° → 2 m/s² 水平加速度 → 积分成 XY 误差"这一机理：Neon 实测，失控期间 IMU 传播产生的位移比 IESKF 更新造成的位置跳变小 10–80 倍。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）中 Beltway1 终点 NEES 为 2.3×10⁴；按冻结外参（final，见 experiments/eval-calibration/README.md）修正后为 1.6×10⁴（`outputs/eval_fix/rerun_final/vagxy/map_gravity_Beltway1_C0_rep1_odyssey.txt`）。原因：同 §2.3。

---

## 4. 复现

脚本位于 `scripts/analysis/`，在 `lio-lab` 容器的 `/project` 目录下运行：

```bash
python3 scripts/analysis/rot_update_spectrum.py outputs/step1/C0_base/Beltway1/rep1 outputs/step1/L050/Beltway1/rep1
python3 scripts/analysis/tilt_xy_attribution.py /mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-14-28 \
    outputs/boreas-smoke/stage2/fastlio2 outputs/boreas-smoke/stage2/vag
python3 scripts/analysis/vag_gmeas_replay.py /mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-14-28 \
    outputs/boreas-smoke/stage2/vag 112 138
python3 scripts/analysis/map_gravity_tracking.py /mnt/sata/datasets/odyssey/Beltway1 outputs/step1/C0_base/Beltway1/rep1
```

`HighwayTunnel2` 的数字由 `tilt_xy_attribution.py` 读取 `/home/lbb/container_home/lio/work/paper-highway/runs/HighwayTunnel2_{fastlio2_m300,vag_v2_lam050}` 得到。这些是测试集上的已有结果，只做只读诊断，不用于调参。

## 5. 局限

- Boreas tunnel 只有单次运行。HighwayTunnel2 只读，不能重跑。
- 开发集上不出现失控，所以失控本身只能在测试集的已有结果上观察。开发集上能用来判断修复效果的代理指标是：2 Hz 频段占比、每帧姿态更新量、有效特征数。
- 本报告不提出修复参数。修复方向见 [地图规范漂移设计](../../docs/design/map-gauge-drift.md)，所列内容均为待验证假设。
