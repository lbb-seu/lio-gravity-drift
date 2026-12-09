# BLIND-C 报告：IE-v2 盲测 IMU 参数推导与验证

- **主机与路径**：`9950x`（容器 `lio-lab`，仓库 `/project`）
- **配置草案**：`configs/blind/imu_params.yaml`（**DRAFT**，待 Claude 审定后进盲测预锁）
- **开发集基准**：`configs/ie_v2/iev2.yaml`（冻结二进制 `sha256: 677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`）
- **合规声明**：全过程未读取任何盲测序列传感器数据或 GT 位姿，未计算任何盲测精度指标，未修改 `wt_iev2/`、`ws_*`、`prelock/` 与 `configs/ie_v2/` 已有文件。

---

## 1. 开发集（iMAR iNAT-M300）推导公式还原

### 1.1 仓库溯源与最早提交
通过核查 `scripts/ie2/run_ie2_batch.py`、`scripts/ie/run_ie_batch.py`、`scripts/ie/judge_ie.py`、`scripts/tr/run_tr_batch.py`、`wt_tr/algorithms/vag-fast-lio2/FAST_LIO/include/ctf_tilt_filter.hpp`、`experiments/tr-prototype/prelock/PRELOCK_TR.md`、`experiments/ieskf-redesign/` 全系列文档及 `git log -p`，得出如下溯源链：

1. **最早引入数值的提交**：`git log -S "1.9039e-9" -p --reverse` 与 `git log --oneline` 均指向提交 `d5fa7909`（`2026-12-07 07:29:37 +0800`，`feat✨(ie): IE-2/IE3S 预锁、诊断与离线回放框架，T-RO 论文规划`）。该提交首次在 `configs/ie/IE_M_rep*.yaml`、`scripts/ie/run_ie_batch.py`、`scripts/tr/run_tr_batch.py` 与 `ctf_tilt_filter.hpp` 中写入这组数值，后续 `IE-2`、`IE3S`、`IE-v2`（`configs/ie_v2/iev2.yaml`）一脉沿用。
2. **原始规格来源文件**：`scripts/tr/run_tr_batch.py:142-144` 与 `wt_tr/algorithms/vag-fast-lio2/FAST_LIO/include/ctf_tilt_filter.hpp:53-64, 168-178` 明确给出了 M 场景（`m300`）底层的 7 个物理参数：
   - `arw = 0.15`（$^\circ/\sqrt{\text{h}}$）
   - `bg_m = 0.5`（$^\circ/\text{h}$），`tau_g = 300.0`（$\text{s}$）
   - `ba_m = 0.1`（$\text{mg}$），`tau_a = 600.0`（$\text{s}$）
   - `ba_c = 0.5`（$\text{mg}$），`bg_c = 0.5`（$^\circ/\text{h}$）
3. **官方手册对照**（iMAR `iNAT-M300` 系列官方数据手册，如 `DS_iNAT-M300_TLN-1_single-pages.pdf`）：
   - 陀螺 Angular Random Walk / Noise (AV)：`$0.15^\circ/\sqrt{\text{h}}$`（与 `arw = 0.15` 一致）
   - 陀螺 Bias Instability (Allan Variance)：`$< 0.5^\circ/\text{h}$`（与 `bg_m = 0.5` 一致）
   - 加计 Bias Instability (Allan Variance)：`$< 50\ \mu\text{g}$`（`$0.05\text{ mg}$`）；Filtered Bias：`$< 0.5\text{ mg}$`（TLN-1）；Initial Bias：`$< 2\text{ mg}$`（TLN-1）。仓库在 `run_tr_batch.py` 中对加计 OU 稳态标准差取了较保守的 `ba_m = 0.1 mg`（`2×` 手册下界）。

### 1.2 通用换算常数与 5 个参数的计算公式
代码中统一常数（见 `ie_imu_processing.hpp:153-155`、`ctf_tilt_filter.hpp:150-152`）：
$$g = 9.81\text{ m/s}^2,\quad d_r = \frac{\pi}{180},\quad \text{dph2rads} = \frac{\pi}{180 \times 3600},\quad \text{arw\_unit} = \frac{\pi}{180 \times 60}$$

| 参数名 | 公式 | M300 输入参数 | 脚本精算值 | `iev2.yaml` 锁定值 | 相对误差 |
| --- | --- | --- | ---: | ---: | ---: |
| `gyr_cov` ($\text{rad}^2/\text{s}$) | $(N_g \cdot \frac{\pi}{180\times 60})^2$ | $N_g = 0.15^\circ/\sqrt{\text{h}}$ | `1.903859e-9` | `1.9039e-9` | `2.16e-5` |
| `b_gyr_cov_z` ($\text{rad}^2/\text{s}^3$) | $2(\sigma_{b_g,m}\cdot \text{dph2rads})^2 / \tau_g$ | $\sigma_{b_g,m}=0.5^\circ/\text{h},\,\tau_g=300\text{ s}$ | `3.917405e-14` | `3.92e-14` | `6.62e-4` |
| `b_gyr_cov_xy` ($\text{rad}^2/\text{s}^3$) | $\max(Q_{b_g,\text{device}},\, 1.4\times 10^{-12})$ | 地球自转下限 `1.4e-12` | `1.400000e-12` | `1.4e-12` | `0.00` |
| `b_acc_cov` ($\text{m}^2/\text{s}^5$) | $2(\sigma_{b_a,m}\cdot 10^{-3} g)^2 / \tau_a$ | $\sigma_{b_a,m}=0.1\text{ mg},\,\tau_a=600\text{ s}$ | `3.207870e-9` | `3.208e-9` | `4.05e-5` |
| `init_sigma_ba_mg` ($\text{mg}$) | $\sqrt{\sigma_{b_a,\text{const}}^2 + \sigma_{b_a,m}^2}$ | $\sigma_{b_a,\text{const}}=0.5\text{ mg},\,\sigma_{b_a,m}=0.1\text{ mg}$ | `0.509902` | `0.51` | `1.92e-4` |

*(注：以上公式亦在 `run_ie2_batch.py` 的 E 场景上交叉验证通过——E 场景注入 `ARW=0.20` 合成 $\sqrt{0.15^2+0.20^2}=0.25^\circ/\sqrt{\text{h}} \Rightarrow 5.2885\times 10^{-9}$、$\sigma_{b_g,m}=3^\circ/\text{h},\tau_g=300\text{ s} \Rightarrow 1.410\times 10^{-12}$ 叠 M300 得 $1.45\times 10^{-12}$、$\sigma_{b_a,m}=3\text{ mg},\tau_a=600\text{ s} \Rightarrow 2.887\times 10^{-6}$、$\sqrt{18+9}=5.196\text{ mg}$，均逐项一致。)*

### 1.3 重点问题说明

1. **为什么 `b_gyr_cov_xy`（`1.4e-12`）和 `b_gyr_cov_z`（`3.92e-14`）不同？**
   - **IE-1 起源（`PRELOCK_IE.md` §8、`CARBON_REVIEW.md` #7、`scripts/ie/judge_ie.py:523`、`outputs/ie/verdict_summary.md:70`）**：IE-1 未显式建模地球自转 $\omega_{ie}$。中纬度水平地球自转分量约 $10\text{–}12^\circ/\text{h}$，车辆 180° 掉头时在机体系造成 $\sim 20\text{–}24^\circ/\text{h}$ 速率变化。若水平轴直接用 M300 器件本身的 `3.92e-14 rad²/s³`，`b_g` 会被过度锁定而无法随航向跟踪 $\omega_{ie,\text{horiz}}$，留下 $\sim 24^\circ/\text{h}$ 偏差。因此对水平轴设下限 **`1.4e-12 rad²/s³`**（对应 $K_g \approx 0.244\text{ (}^\circ/\text{h})/\sqrt{\text{s}}$，重力闭环追踪时间常数 $\tau_b \sim 58\text{ s}$，5 s 重力闭环下姿态滞后 $< 0.04^\circ$）；而垂直轴 $z$ 无地球自转水平分量进入重力倾角观测，故保留器件规格 `3.92e-14`。
   - **IE-v2 沿用原因（`PRELOCK_IEV2.md`）**：尽管 IE-v2 已新增世界系水平地球自转状态 $w_{E,xy}$，但 `PRELOCK_IEV2.md` 规定 *"除下文所列改动外，一律沿用 IE3S 的设定：…… 锁定的 M、E 两档 IMU 连续谱"*，故 `configs/ie_v2/iev2.yaml` 继续保留 `b_gyr_cov_xy: 1.4e-12`。

2. **`init_sigma_ba_mg = 0.51` 来自哪条规格？**
   - 直接来自 `PRELOCK_TR.md`（*"初始方差 = 常值方差 + σ_m²"*）、`scripts/tr/run_tr_batch.py:143`（`ba_c = 0.5, ba_m = 0.1`）与 `ctf_tilt_filter.hpp:168-171`（`var_ba = sigma_ba_const_mg² + sigma_ba_m_mg²`）：
     $$\sqrt{0.5^2 + 0.1^2} = \sqrt{0.26} = 0.509902\text{ mg} \approx \mathbf{0.51\text{ mg}}$$
   - 对应的 M300 手册规格为 **Filtered Bias `< 0.5 mg`（iNAT-M300/TLN-1）**，而非冷开机原始 Initial Bias（`< 2 mg`）。`experiments/ieskf-redesign/IE_V2_DESIGN_REV1_carbon.md`（L10、L40、L117）与 `CARBON_REVIEW_IE3S.md`（L3）也专门审定过此点：在无额外核实的冷开机手册条款前，M 场景严格维持已预锁的 `0.51 mg`（不以实验集反推）。

---

## 2. 盲测 IMU 规格检索、缺失项处理与参数推导

### 2.1 Silicon Sensing DMU41（Boreas-RT `dmu_imu`）

- **官方手册**：Silicon Sensing *DMU41 High Performance MEMS Inertial Measurement Unit Datasheet*，文档编号 **`dmu41-00-0100-131-rev-3.pdf`**（Technical Specifications / Inertial Performance Table）。
- **逐项推导与单位换算**：

| 参数 | 手册条款与原文数值 | 缺失项与唯一处理方式 | 单位换算与算式 | 草案值 |
| --- | --- | --- | --- | ---: |
| `gyr_cov` | **Gyroscope Angle Random Walk (ARW)**：`< 0.02 °/√hr`（Specification Table） | 无缺失（直接给出 ARW） | $0.02 \times \frac{\pi}{180 \times 60} = 5.817764\times 10^{-6}\text{ rad}/\sqrt{\text{s}}$；$(5.817764\times 10^{-6})^2 = 3.384638\times 10^{-11}$ | **`3.385e-11`** ($\text{rad}^2/\text{s}$) |
| `b_gyr_cov_z` | **Gyroscope Bias Instability (In-Run)**：`< 0.1 °/hr`（Mean，Specification Table） | 缺失相关时间 $\tau_g$ → **沿用开发集同一 OU 假设 $\tau_g = 300\text{ s}$** | $\sigma_{b_g,m} = 0.1 \times \frac{\pi}{180 \times 3600} = 4.848137\times 10^{-7}\text{ rad/s}$；$\frac{2\sigma_{b_g,m}^2}{300} = 1.566962\times 10^{-15}$ | **`1.567e-15`** ($\text{rad}^2/\text{s}^3$) |
| `b_gyr_cov_xy` | 同上（器件值 `1.567e-15`） | **套用开发集同一规则 $\max(Q_{b_g,\text{device}}, 1.4\times 10^{-12})$**（见下方审定注） | $\max(1.567\times 10^{-15},\; 1.4\times 10^{-12}) = 1.4\times 10^{-12}$ | **`1.4e-12`** ($\text{rad}^2/\text{s}^3$) |
| `b_acc_cov` | **Accelerometer Bias Instability**：`0.015 mg`（`15 µg` $1\sigma$ 典型值；max `30 µg`，Specification Table） | 缺失相关时间 $\tau_a$ → **沿用开发集同一 OU 假设 $\tau_a = 600\text{ s}$**；取典型值 `0.015 mg` | $\sigma_{b_a,m} = 0.015\times 10^{-3}\times 9.81 = 1.4715\times 10^{-4}\text{ m/s}^2$；$\frac{2\sigma_{b_a,m}^2}{600} = 7.217708\times 10^{-11}$ | **`7.218e-11`** ($\text{m}^2/\text{s}^5$) |
| `init_sigma_ba_mg` | **Accelerometer Bias Over Temperature**：`±1.7 mg`（`1σ`，$-40^\circ\text{C}$ 至 $+85^\circ\text{C}$） | 缺失 25°C 独立 Turn-on/Filtered Bias 条款 → **直接取手册唯一给出的 $1\sigma$ 静态/全温零偏 `1.7 mg` 套入合成公式** | $\sqrt{1.7^2 + 0.015^2} = \sqrt{2.890225} = 1.700066\text{ mg}$ | **`1.70`** ($\text{mg}$) |

- **提请 Claude 审定备注（DMU41）**：
  1. `b_gyr_cov_xy`：按开发集 `iev2.yaml` 的同一规则保留 `1.4e-12` 下限；由于 IE-v2 已显式建模 $w_{E,xy}$，若审核认定不再需要 IE-1 的地球自转下限，则可改为纯器件值 `1.567e-15`。

---

### 2.2 TDK InvenSense ICM-20948（Newer College Ouster OS0-128 内置 IMU）

- **官方手册**：TDK InvenSense *ICM-20948 World's Lowest Power 9-Axis MEMS MotionTracking™ Device Datasheet*，文档编号 **`DS-000189`**（Rev 1.3–1.6），**Section 3.1 Table 1（Gyroscope Specifications）** 与 **Section 3.2 Table 2（Accelerometer Specifications）**。
- **手册缺失说明**：`DS-000189` 为消费级芯片手册，**未提供**陀螺/加计零偏不稳定性（Bias Instability）、角速率/加速度随机游走（Bias RW / RRW）及 Allan 方差曲线，仅提供白噪声谱密度、初始零偏容差（Initial Tolerance）与温漂系数（vs. Temperature）。
- **逐项推导与唯一不看实验结果的处理方式**：

| 参数 | 手册条款与原文数值 | 缺失项与唯一处理方式 | 单位换算与算式 | 草案值 |
| --- | --- | --- | --- | ---: |
| `gyr_cov` | **Table 1 — Gyroscope Noise Performance — Rate Noise Spectral Density**：`0.015 dps/√Hz`（典型值，Low-Noise Mode，NBW = 10 Hz） | 无缺失（按手册 NSD 与 `IE_V2_DESIGN_FINAL3_carbon.md` §2.3 口径 $N_g = 60\cdot\text{NSD} = 0.90^\circ/\sqrt{\text{h}}$） | $\text{ARW} = 0.015 \times \frac{\pi}{180} = 2.617994\times 10^{-4}\text{ rad}/\sqrt{\text{s}}$；$(2.617994\times 10^{-4})^2 = 6.853892\times 10^{-8}$ | **`6.854e-8`** ($\text{rad}^2/\text{s}$) |
| `b_gyr_cov_z` | **手册缺失**（`DS-000189` 无陀螺 Bias Instability 与 $\tau_g$） | **沿用本仓库预锁前文档 `IE_V2_DESIGN_FINAL3_carbon.md` §2.3 对 Ouster 内置 ICM-20948 预先登记的同级器件公开典型范围**（`σ_BI ≈ 20–50 °/h`, `τ_BI ≈ 50–100 s`），取中值 $\sigma_{b_g,m} = 30^\circ/\text{h}$、$\tau_g = 100\text{ s}$ | $\sigma_{b_g,m} = 30 \times \frac{\pi}{180\times 3600} = 1.454441\times 10^{-4}\text{ rad/s}$；$\frac{2\sigma_{b_g,m}^2}{100} = 4.230797\times 10^{-10}$ | **`4.231e-10`** ($\text{rad}^2/\text{s}^3$) |
| `b_gyr_cov_xy` | 同上（`4.231e-10 > 1.4e-12`） | 套用同一规则 $\max(Q_{b_g,\text{device}}, 1.4\times 10^{-12})$ | $\max(4.231\times 10^{-10},\; 1.4\times 10^{-12}) = 4.231\times 10^{-10}$ | **`4.231e-10`** ($\text{rad}^2/\text{s}^3$) |
| `b_acc_cov` | **手册缺失**（`DS-000189` Table 2 仅给 NSD = `230 µg/√Hz` 与温漂 `±0.80 mg/°C`，无加计 BI 与 $\tau_a$） | **沿用同级消费级 MEMS（ICM-20948 / MPU-9250 类）公开 Allan 典型范围（`0.1–1.0 mg`）的中低值 $\sigma_{b_a,m} = 0.3\text{ mg}$** 与同组相关时间 $\tau_a = 100\text{ s}$（处于 Kalibr 对 Ouster ICM-20948 常用 RW 区间 `1e-8 ~ 2.5e-7 m²/s⁵` 内） | $\sigma_{b_a,m} = 0.3\times 10^{-3}\times 9.81 = 2.943\times 10^{-3}\text{ m/s}^2$；$\frac{2\sigma_{b_a,m}^2}{100} = 1.732250\times 10^{-7}$ | **`1.732e-7`** ($\text{m}^2/\text{s}^5$) |
| `init_sigma_ba_mg` | **Table 2 — Zero-G Output — Initial Tolerance (Board-level, all axes)**：`±50 mg`（Component-level：`±25 mg`） | `DS-000189` 给出的是板级出厂容差限值 `±50 mg`，而代码中 `init_sigma_ba_mg` 为 $1\sigma$ 标准差（`ie_imu_processing.hpp:171` 门限已显式乘 `3.0`）；**唯一处理方式：按半导体出厂容差 $\pm 3\sigma$ 惯例折算 $\sigma_{b_a,\text{const}} = 50/3 = 16.667\text{ mg}$** | $\sqrt{(50/3)^2 + 0.3^2} = \sqrt{277.8678} = 16.66937\text{ mg}$ | **`16.67`** ($\text{mg}$) |

- **提请 Claude 审定备注（ICM-20948）**：
  1. `gyr_cov`：单边谱直接换算为 `6.854e-8`（对应 `N_g = 0.90 °/√h`）；若按 $S_2 = S_1/2$ 折半则为 `3.427e-8`，待审定。
  2. `b_gyr_cov_*` 与 `b_acc_cov`：因手册缺失 BI 与相关时间，统一取同级器件公开典型值（`30 °/h, 100 s` 与 `0.3 mg, 100 s`），未读取任何 Newer College 静态/动态数据；若要求改为开发集 `τ_g=300 s, τ_a=600 s`，则对应 `1.410e-10` 与 `2.887e-8`，待审定。
  3. `init_sigma_ba_mg`：将板级容差 `±50 mg` 按 `±3σ` 折算为 `16.67 mg`（若直接当 `1σ` 取 `50.0 mg`，或仅取芯片级 `25/3 = 8.33 mg`，均待审定）。

---

## 3. 汇总对比表（草案 `configs/blind/imu_params.yaml`）

| 参数 (`ie:` 段) | `m300` (Odyssey, 开发集复核) | `dmu41` (Boreas-RT, 手册) | `icm20948` (Newer College, 手册+同级典型) | 单位 |
| --- | ---: | ---: | ---: | --- |
| `gyr_cov` | `1.9039e-9` | `3.385e-11` | `6.854e-8` | $\text{rad}^2/\text{s}$ |
| `b_gyr_cov_xy` | `1.4e-12` | `1.4e-12` | `4.231e-10` | $\text{rad}^2/\text{s}^3$ |
| `b_gyr_cov_z` | `3.92e-14` | `1.567e-15` | `4.231e-10` | $\text{rad}^2/\text{s}^3$ |
| `b_acc_cov` | `3.208e-9` | `7.218e-11` | `1.732e-7` | $\text{m}^2/\text{s}^5$ |
| `init_sigma_ba_mg` | `0.51` | `1.70` | `16.67` | $\text{mg}$ |
