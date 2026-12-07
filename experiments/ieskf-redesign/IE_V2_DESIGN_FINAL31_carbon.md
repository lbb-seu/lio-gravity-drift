**A 选用方案**：采用**世界系倾角/航向正交子空间先验解耦 + 全 3 维 $b_g$ 与 $w_{E,xy}$ 零点面增益**——仅在点面增益求解中将先验投影为 $\tilde P=\Pi_{\text{tilt}}P^-\Pi_{\text{tilt}}+\Pi_{\text{nav}}P^-\Pi_{\text{nav}}$，以 $\tilde S_L=\tilde P(I+M_L\tilde P)^{-1}$ 更新状态，并对全协方差 $P^-$ 执行 $25\times 25$ Joseph 更新。
**选用理由**：仅改坐标系在坡道下沿 $u_z=\hat R_W^\top e_z$ 更新会篡改机体 $b_{g,xy}$；仅置零 $b_{g,z}$ 增益在任意各向异性 $P$（如重力收敛后 $\sigma(b_{g,xy})\ll\sigma(b_{g,z})$）下仍由 $\hat R_W P_{b_g}\hat R_W^\top$ 诱发 $P_{\phi_{W,xy},\phi_{W,z}}^-\neq 0$；对状态–观测耦合中的 $\tilde P$ 做子空间解耦可在**任意 $P$ 比例与 3D 姿态**下消除先验跨轴泄漏，零新增参数且免求 $P^{-1}$。
**相对 FINAL3 改动**：① 点面步由增益截断 $\Pi S_L$ 改为子空间耦合解耦 $\tilde S_L$，并将 $b_{g,z}$ 并入 5 维保护子空间；② 明示“开机静置数秒或温启动零偏”输入条件，统一静置（$\kappa=1$）与温启动（$\kappa=0$）先验，PG1 全方法（含 C0）共用屋顶预标定初值，冷启动降为只报压力测试；③ 以 T0e S3 与已知离线–实跑偏差更新预测，硬门恢复 IE3S 口径（XY `1.10×`、PG1 `max‖Δrot‖ 1.0°`，新增倾角 P90 等转只报），无依据预测均改为“待测”。
---

# IE-v2 设计终稿（FINAL3.1）：FAST-LIO2 内生地图倾角通用止漂重设计

## 1. 基础、明示输入条件与保留项

本稿在 [IE_V2_FINAL3.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE_V2_FINAL3.md) 基础上，依据离线预演 [T0D_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0D_REPORT.md) 与初值消融 [T0E_results.json](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0E_results.json) 修订。[IE3S_VERDICT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE3S_VERDICT.md) 原 FAIL 判定不变。
- **明示输入条件**：要求**开机静止数秒（$\ge 1.0\text{ s}$），或提供预标定陀螺零偏（温启动）**；纯动态零初值冷启动非论文目标，仅作压力测试报告。开发集 PG1 全对比方法（含 `C0_main`、`C0_ie`、`VF`、`IE-v2`、`noTheta`）统一使用屋顶静置段 `[111, 118] s` 同一预标定初值，论文中明示。
- **前置证据链与保留项**：沿用 [T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0_REPORT.md)（删常参 $\Gamma_k$，恢复 $\sigma_p^2=0.001\text{ m}^2$）、[T0B_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0B_REPORT.md)（删自报 $P$ 门控、缓存与 $\Theta$ 冻结，自 $t=0$ 按 $\hat R_W^+$ 直接入图输出）、[T0C_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0C_REPORT.md) 与 [carbon_bgsep2.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/carbon_bgsep2.md)（保留 B2 重力核 $W=7,\sigma_{\text{vsm}}=0.3182^\circ,R_{g,c}=2.159\times 10^{-5}\text{ rad}^2\cdot\text{s}$、锁定 M/E IMU 连续谱、`acc_cov=0.25`、分段 $Q_{\Theta,k}=q_\Theta\Delta s_k I_2$，$q_\Theta=2.5\times 10^{-3}\text{ deg}^2/\text{m}$，$\|v_W\|<0.05\text{ m/s}$ 时为 $0$，`ie/enable=false` 逐位一致）。

---

## 2. 核心设计

### 2.1 根因①原理修复：子空间耦合先验解耦与 3D 零偏保护

- **跨轴泄漏机理**：右扰动 $\delta\phi_W=\hat R_W\delta\phi_{\text{rot}}$ 下，$\delta\dot\phi_W=-\hat R_W\delta b_g-E_{xy}\delta w_{E,xy}-\hat R_W n_g$。当机体零偏协方差各向异性（$\sigma_{xy}\neq\sigma_z$）且存在滚俯仰（$\hat R_W e_z\neq e_z$）时：
  $$\hat R_W P_{b_g}\hat R_W^\top=\sigma_{xy}^2 I_3+(\sigma_z^2-\sigma_{xy}^2)(\hat R_W e_z)(\hat R_W e_z)^\top$$
  其非对角块持续向世界水平倾角与偏航注入先验互协方差 $P_{\phi_{W,xy},\phi_{W,z}}^-\neq 0$；因偏航无 $\Theta$ 扩散、新息方差极小，T0d 冷启动下跨轴增益 $K_L[\text{rot}_{xy},r_{M,z}]$ 高达 `0.65–0.94`（而 $K_L[\text{rot}_z,r_{M,z}]$ 仅 `0.048`），将转向偏航残差放大为虚假滚俯仰率推飞 $\hat b_{g,xy}$ 至 `884.4 °/h`。
- **三思路辨析与最少机制选定**：
  1. *仅将 $\Pi$ 改至世界系作用在 $b_g$*（排除）：传感器零偏在机体系恒定，坡道上沿 $u_z=\hat R_W^\top e_z$ 更新仍以 $-\sin\theta$ 篡改机体 $\hat b_{g,xy}$，破坏其对 LiDAR 的不变性。
  2. *仅在增益 $\Pi K_L$ 中增置零 $b_{g,z}$*（必要但不充分）：温/静置起步下 $\hat b_{g,z}(0)$ 已初始化（`≤15 °/h` 单帧 `0.1 s` 偏航漂移 `<0.0005°`，由姿态偏航每帧吸收），置零 $b_{g,z}$ 点面增益可阻断走廊偏航共模 $\beta_z$ 污染；但若仅做增益截断，重力将 $\sigma(b_{g,xy})$ 压至 `2.4 °/h` 后反有 $\sigma_z\gg\sigma_{xy}$（或任意各向异性初值 $P_0$），坡道上仍满足 $\sigma_z^2-\sigma_{xy}^2\neq 0$，跨轴增益依旧非零。
  3. *作用在状态–观测耦合先验上*（**选定**）：因 $H_L$ 在 $(b_g,w_E)$ 列恒为零，仅投影 $H_L$ 无效；泄漏源于进入 $P^-H_L^\top$ 的跨子空间先验项。在 25 维切空间 $[p_W,\text{rot},R_{LI},t_{LI},v_W,b_g,b_a,\Theta,w_E]$ 定义正交对称投影阵（$\Pi_{\text{tilt}}+\Pi_{\text{nav}}+\Pi_0=I_{25}$）：$\Pi_{\text{tilt}}$ 在 `rot` 取世界水平面 $I_3-u_z u_z^\top$、在 $\Theta$ 取 $I_2$（秩 4）；$\Pi_{\text{nav}}$ 在 `rot` 取世界竖直轴 $u_z u_z^\top$、在 $(p_W,R_{LI},t_{LI},v_W,b_a)$ 取 $I$（秩 16）；$\Pi_0$ 覆盖全 3 维 $b_{g,xyz}$ 与 $w_{E,xy}$（秩 5）。令点面步解耦先验为 $\tilde P=\Pi_{\text{tilt}}P^-\Pi_{\text{tilt}}+\Pi_{\text{nav}}P^-\Pi_{\text{nav}}$，结合信息阵 $M_L=\sigma_p^{-2}H_L^\top H_L$：
     $$\tilde S_L=\tilde P(I+M_L\tilde P)^{-1},\qquad \delta x_L=\tilde S_L\sigma_p^{-2}H_L^\top r_L$$
     $$P_L^+=(I-\tilde S_L M_L)P^-(I-\tilde S_L M_L)^\top+\tilde S_L M_L\tilde S_L^\top$$
     （IEKF 第 $j$ 步迭代为 $\delta x^{(j+1)}=\tilde S_{L,j}(\sigma_p^{-2}H_{L,j}^\top r_{L,j}+M_{L,j}\delta x^{(j)})$）。$I+M_L\tilde P$ 特征值恒 $\ge 1$，免求 $P^{-1}$，耗时同为 `<3 µs`/帧，收敛后顺序执行 B2 全状态更新。
- **对 T0e S3 的影响**：BW1 S3 静置起步后 $\sigma(b_g)$ 小且路面近水平，$\Pi_{\text{tilt}}P^-\Pi_{\text{nav}}\approx 0$，结果不变；PG1 S3 在 T0e 中仍放开 $b_{g,z}$，螺旋坡道 `[8,60] s` 内 $\sigma(b_{g,z})\to 4\text{ °/h}<\sigma(b_{g,xy})\approx 15\text{ °/h}$ 残留轻微机理 A，使其 `bg_max`（`59.5 °/h`）与 `tilt_p90`（`0.441°`）高于 T0c 纯重力扣 $\omega_E$ 的 `PG1-A`（`11.7–14.2 °/h`、`0.071°`），根除跨轴泄漏后只会持平或更好（具体改善幅度在重跑含本修复的回放前属待测）。
- **离线可检验指标**：① **13D 跨轴零增益检验**：在 `t0d_narrow_replay.py` 注入任意极端比例 $P^-$（如 $\sigma_{b_g,xy}:\sigma_{b_g,z}\in\{100:1,1:100\}$、$\sigma_{\phi,xy}:\sigma_{\phi,z}=100:1$ 及随机互协方差）与任意 $\hat R_W\in SO(3)$，世界系跨轴增益 $\|E_{xy}^\top\hat R_W\tilde K_{L,\text{rot}}\hat R_W^\top e_z\|_\infty<10^{-15}$ 且反向 $<10^{-15}$；② **25D 不变量检验**：$\|\Pi_0(P_L^+-P^-)\Pi_0\|_\infty<10^{-14}$，$P_L^+$ 对称差 $<10^{-14}$、$\lambda_{\min}>0$，对称点云下纯世界偏航残差诱发水平倾角步进 $<10^{-14}$（注：25D 非对称视场下保留完整 $M_L$ 以维持前视地面 $\delta p_{W,z}$–俯仰物理几何，不另加 Schur 补丁）。

### 2.2 世界系 $w_{E,xy}$ 与温启动/静止起步统一先验

保留必选 `latitude_deg`（$\varphi$，$\Omega_E=15.041\text{ °/h}$）与 2 维世界系常向量 $w_{E,xy}$（$\dot w_{E,xy}=0,Q_{w_E}=0$，先验 $\hat w_{E,xy}(0)=0,P_{w_E}(0)=\sigma_w^2 I_2,\sigma_w=\Omega_E\cos\varphi/\sqrt{2}$；$49.24^\circ\text{ N}$ 下为 `6.94 °/h`）。
- **预标定零偏误差分解与 $w_E$ 相关性**：标定静置窗 $T_{\text{cal}}$（姿态 $R_{\text{cal}}$，扣竖直自转 $b_{\text{cal}}=\bar\omega_{\text{cal}}-R_{\text{cal}}^\top e_z\Omega_E\sin\varphi$）实测值为 $b_{\text{cal}}=b_{g,\text{sens}}(t_{\text{cal}})+R_{\text{cal}}^\top E_{xy}w_{E,xy}+\bar n_{g,\text{cal}}$。如 PG1 屋顶预标定水平值 `(57.34, 203.82) °/h` 与 T0b 惯性真值 `(61.63, 212.62) °/h` 之差 `(-4.29, -8.80) °/h` 模长恰为 `9.79 °/h ≈ Ω_E cos 49.24° (9.82 °/h)`。记使用时刻纯传感器方差：
  $$\sigma_{\text{sens}}^2=P_{22,\infty}+\frac{Q_{\text{gyr}}}{T_{\text{cal}}}+\sigma_{\text{drift}}^2,\qquad \sigma_{\text{drift}}=\begin{cases}K_g\sqrt{\Delta t_{\text{age}}} & (\text{同次上电间隔 }\Delta t_{\text{age}},\text{ OU 受 }\sigma_{\text{BI}}\text{ 截断})\\ \sigma_{\text{r2r}} & (\text{跨重启，由 run-to-run 重复性及温漂决定})\end{cases}$$
  （M/E 稳态底 $\sqrt{P_{22,\infty}}=2.39/2.56\text{ °/h}$）。当标定与使用航向差 $\Delta\psi$ 未知（$\text{Unif}(-\pi,\pi]$）时，$\mathbb{E}[R_{\text{cal},22}^\top]=0$，混入的水平地球自转与当前 $\mathcal{W}$ 系 $w_{E,xy}$ **统计不相关**，二阶矩各向同性并入 $P_{b_{g,xy}}(0)$（T0e 取总 $\sigma_{\text{warm}}=\sqrt{\sigma_{\text{sens}}^2+\sigma_w^2}=15\text{ °/h}$ 即对应 $\sigma_{\text{sens}}\approx 13.3\text{ °/h}$）。
- **静置与温启动统一先验**：引入姿态同系指示量 $\kappa\in\{0,1\}$（温启动未知 $\Delta\psi$ 取 $\kappa=0$；$t=0$ 在线连续静置 $T_{\text{stat}}\ge 1.0\text{ s}$ 则 $\Delta t_{\text{age}}=0,R_{\text{cal}}=\hat R_W$，取 $\kappa=1$）：
  $$\hat b_g=b_{\text{cal}},\quad \hat w_{E,xy}=0,\quad \begin{bmatrix}P_{b_{g,xy}} & P_{b_{g,xy},w_E}\\ P_{w_E,b_{g,xy}} & P_{w_E}\end{bmatrix}=\begin{bmatrix}(\sigma_{\text{sens}}^2+\sigma_w^2)I_2 & -\kappa\sigma_w^2\hat R_{W,22}^\top\\ -\kappa\sigma_w^2\hat R_{W,22} & \sigma_w^2 I_2\end{bmatrix}$$
  （$P_{b_{g,z}}=\sigma_{\text{sens},z}^2+(1-\kappa)\sigma_{w,z}^2$，水平标定时 $\sigma_{w,z}=0$）。二者本质统一为对先验执行同一纯 IMU 静置线性观测 $z_{\text{stat}}=\bar\omega-\hat R_W^\top e_z\Omega_E\sin\varphi=b_g+\hat R_W^\top E_{xy}w_{E,xy}+\nu_{\text{stat}}$ 的贝叶斯更新（若温启动后在 $t=0$ 又遇静置段，直接做该更新即可无缝融合；在线判静采 T0d 验证的 `0.5 s` 位移速度 `<0.05 m/s` 且单帧三轴陀螺标准差 `≤3σ_white`）。

### 2.3 IMU 等级转折与全等级窄版默认

5 s 停车下窄版优于全增益的临界点在室外（$\sigma_\beta=0.022^\circ,\tau_{\text{int}}=3.16\text{ s}$）/ 室内（$0.054^\circ,4.26\text{ s}$）约为 $K_g^*\approx 3.8 / 9.5\text{–}12\text{ (°/h)}/\sqrt{\text{s}}$。因 $K_g^*\propto\sigma_\beta^{4/3}$ 依赖不可观环境常数，且差 IMU 放开点面零偏增益易诱发百 `°/h` 摆动，而维持窄版时 $\sigma_{\phi,\text{narrow}}\propto K_g^{1/4}$ 仍 $\le 0.12^\circ$，故**全等级统一维持 §2.1 解耦**（明示超差 IMU 上诊断量 $b_g$ 稳态方差增大）。

---

## 3. 实跑预测、消融与冷启动压力测试

以 [T0E_results.json](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0E_results.json) `S3` 为基准，计入已知离线–实跑偏差（BW1 `N0` Z 离线 `0.420 m` vs 实跑 `0.570 m`，放大 `1.36×`/`+0.15 m`；RPE 校准比 BW1 `0.9970`、PG1 `0.9721`；PG1 `N0` Z 离线 `0.269 m` vs 实跑 `0.217 m`）及未模拟的 25 维速度/建图耦合不确定度：

| 序列（初值条件） | T0e `S3` 离线基准 | 实跑 100 m RPE 预测 | 实跑 Z RMSE 预测 | 报告项：运动 tilt P90 | 报告项：`‖δb_g,eff‖` max |
| --- | --- | --- | --- | --- | --- |
| **Beltway1-M**（静置） | RPE `0.331 m`，Z `0.284 m`，P90 `0.054°` | **`0.32–0.35 m`** (`0.86–0.94× C0`) | **`0.38–0.55 m`** | `0.06–0.12°` (GT) | `12–20 °/h` (S3 `14.2`) |
| **Beltway1-E**（15 种均，静置）* | T0e 未跑（`IE3S_E` 实跑 Z `0.72 m`） | **`0.88–0.94× C0`** | **`0.45–0.72 m`** | `0.10–0.22°` | 待测（T0c P90 `9.3`） |
| **PG1-M**（`t≥5 s`，同温初值）** | RPE `0.271 m`，Z `0.114 m`，P90 `0.441°` | **`0.25–0.30 m`** (`0.90–1.08× C0_PG`) | **`0.07–0.16 m`** | `0.08–0.35°` (RLG) | `15–55 °/h` (S3 未修① `59.5`) |
| **Newer College**（盲测） | 无前置数据（Allan 参数待测） | **待测** | **待测** | **待测** | **待测**（只报有界性） |

*\*注：`BW1-E` 区间由 `IE2_E/IE3S_E` 实跑（RPE `0.335 m=0.90×`、Z `0.67–0.72 m`）结合 `S3/N0` Z 降幅（`0.68×`）与 T0c 6D 扣 $\omega_E$（P90 `0.131°`）外推，不确定度高于 M。 \*\*注：冷 `C0_ie_PG` 实跑 RPE 为 `0.2967 m`（Z `0.2532 m`）；同温初值下 `C0_PG` 实跑基线本身属**待测**（可能略优于冷 `C0`），且 §2.1 修复在 PG1 S3 上的额外改善幅度待测。*

- **唯一消融 `IE-v2_noTheta`**（$\Theta\equiv 0,Q_\Theta\equiv 0$）：无 $\Theta$ 隔离下点面仍锁死旧地图棘轮（`IE3S_noTheta_M/E` 实跑 Z 为 `7.24 / 6.69 m`）；若 `noTheta` 过全部硬门，即撤回“$\Theta$ 必要”主张。
- **冷启动压力测试（只报告，不设硬门）**：T0d 证实冷启动（$\sigma_{b_g,0}=300\text{ °/h}$）受机理 B（点面擦除 $P_{\text{rot},b_g}$ 致收敛慢 `2–3×`）与机理 C（PG1 上行螺旋 $P_{b_g}\gg P_{w_E}$ 致 `90 s` $w_E$ 不可观）限制；消除跨轴泄漏后（`PG1_N2_zero_bgz`）离线校准 RPE `0.293 m`、Z `0.080 m`、`bg_max` `173.7 °/h`、`w_E@180s` `2.00 °/h`，25 维 C++ 冷启动实跑表现**待测**并如实报告。

---

## 4. 判据草案（严格沿用 IE3S 预锁口径，绝不自行收紧）

同批交错运行 `C0_main, C0_ie, VF, IE-v2, IE-v2_noTheta`（PG1 统一加载屋顶温初值）：
- **P0**：25 维流形/$\omega_E$ 雅可比差 `<1e-6`，§2.1 两项离线解耦检验全过，`ie/enable=false` `bit_id=True`；同批 `C0_ie` vs `C0_main`（M 与同初值 PG1）Z 差 `≤3.0%`、XY 差 `≤8.0%`。
- **G1（Beltway1-M）**：`Z ≤ 1.30 m`，`tilt_drift_max ≤ 1.0°`，`100 m RPE ≤ 1.05× C0_ie`，**`XY ≤ 1.10× C0_ie`**。
- **G2（Beltway1-E，15 种子均值）**：运动段 `tilt P90 ≤ 0.60°`，`Z ≤ 1.50 m`（RPE/XY 若考核亦维持 `≤1.05× / 1.10× C0_ie`）。
- **G4（PG1-M，同温初值）**：**$t\ge 10\text{ s}$ `max‖Δrot‖ ≤ 1.0°`**；`t≥5 s` 口径 `Z ≤ 1.05× C0_PG`、`100 m RPE ≤ 1.15× C0_PG`、首段 `0–100 m RPE ≤ 2.0× C0_PG`。
- **G5（回访双层门）**：$\eta_k<0.15$ 持续 $\ge 15\text{ s}$ 或层间重叠区，双层地面分裂厚度 `≤0.10 m` 且重访段 100 m RPE `≤1.15× C0`。
- **G_NC（Newer College 盲测，开发集冻结后单次执行）**：实测静态 Allan 锁参（算法参数零改动），无发散/NaN，`100 m RPE ≤ 1.10× C0_NC`、`XY ≤ 1.10× C0_NC`、`Z ≤ 1.05× C0_NC`（绝对 Z 与 Leica GT 倾角在审计 GT 抖动后报告）。
- **只作为报告项（不作通过门）**：BW1-M 与 PG1（`R_rlg`）运动段 tilt P90 及 `max|e_W|`、E 单种子峰值、`‖δb_g,eff‖`、`100 m |bend_z|`、`NEES_raw/NEES_eval`、$\hat w_{E,xy}$ 轨迹及 PG1/BW1 冷启动压力测试。

---

## 5. 任务拆分与停止规则

- **任务拆分**：**T1**（`ie_ikfom.hpp`：25 维流形与 §2.1 $\tilde P$-$\tilde S_L$ Joseph 更新）；**T2**（`ie_imu_processing.hpp`：`latitude_deg`、温启动配置与 §2.2 $\kappa\in\{0,1\}$ 统一先验）；**T3**（`ie_gravity_obs.hpp`：B2 旋转积分扣 $\hat R_W^\top\hat\omega_{E,W}$）；**T4**（`laserMapping.cpp`：顺序点面与 B2 更新、$\hat R_W^+$ 直接入图、全方法同初值接口）；**T5**（`judge_ie_v2.py`：IE3S 预锁硬门 + G5 + G_NC + 报告项分离）。
- **停止规则**：① 编码前不再引入环境常数或时间冻结补丁；② 开发集仅跑一次预锁矩阵（纯违背公式的代码 Bug 准修一次），全过并冻结 `sha256` 后方跑盲测；③ P0 通过下若违反 G1/G2/G4/G5 任一硬门（冷启动压力测试除外），即判单状态内生 IESKF 原理不成立并永久退守外挂 `M-lite`；若仅 `G_NC` 失败，则撤回“与 IMU 等级无关”论断并收缩适用域。
