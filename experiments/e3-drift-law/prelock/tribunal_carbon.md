# Carbon 独立提案：E3 理论修正与防证伪实验设计

## 1. 理论修正：T1-2′ 漂移律与 T1-3′ 协方差坍缩

- **单帧配准倾角误差分解（基于 E2 事实）**：第 $k$ 帧（帧率 $f\approx 10\text{ Hz}$ 待验证，车速 $v$，步长 $\Delta s=v/f$）机体系倾角误差写为 $e_k^b = \mu_\beta + \tilde{\beta}(t_k) + \varepsilon_{\text{ind},k}$：
  - $\mu_\beta\in\mathbb{R}^2$：准静态机体系偏置（物理因素 + 体素离散 + 迭代重关联；题干 E2 证实外参误差将 $\beta$ 放大 $3.5\text{–}4.4$ 倍）；
  - $\tilde{\beta}(t)\in\mathbb{R}^2$：零均值慢变共享过程，单轴方差 $\sigma_{\beta,a}^2$（$a\in\{r,p\}$，Beltway1 上 $\sigma_\beta\approx 0.02^\circ$），双边积分相关时间 $\tau_{\beta,a}\triangleq\int_{-\infty}^\infty\rho_{\beta,a}(\tau)d\tau=\frac{1}{f}[1+2\sum_{m\ge 1}\rho_{\beta,a}(m)]$（Beltway1 上 $\tau_{\text{int}}\approx 3\text{ s}$，单边尺度 $\tau_{c,a}=\tau_{\beta,a}/2\approx 1.5\text{ s}$；由题干 $1.76\text{ km}/230\text{ s}$ 得 $\bar{v}\approx 7.65\text{ m/s}$，空间相关长度 $\ell_\beta=\bar{v}\tau_\beta\approx 23\text{ m}$）；
  - $\varepsilon_{\text{ind},k}$：帧间独立高频项，方差 $\gamma_{N,a}\sigma_{\text{LIO}}^2$（题干 E2：$\gamma_N=5.2/11.1$，自报 $\sigma_{\text{LIO}}=0.0019^\circ$）。
- **T1-2′ 修正漂移律**：设单位里程棘轮耦合率 $g_{\text{rat}}=\bar{\eta}/L_{\text{map}}\;[\text{m}^{-1}]$（$L_{\text{map}}\triangleq\sqrt{\langle\|(r\times n)_\perp\|^2\rangle}$ 为匹配面元实测水平力臂而非名义 `max_range`，$\bar{\eta}$ 为新点有效信息占比，均待验证），偏航角速度 $\omega_z=\dot{\psi}$，窗口帧数 $M=\Delta s\cdot f/v$，则：

$$\mathbb{E}\|\Delta\Theta(\Delta s)\|^2 = \sum_{a\in\{r,p\}} D_{\theta,a}(\omega_z)\,\phi_a(M)\,\Delta s + D_{\text{ind}}\,\Delta s + \left\| c_{\text{bal}} \int_s^{s+\Delta s} R_z(\psi(u))\,\mu_\beta\,du \right\|^2$$

  - **系数表达式**：弹道项系数 $c_{\text{bal}}=\frac{\bar{\eta}}{L_{\text{map}}}$；慢变扩散系数 $D_{\theta,a}(\omega_z)=\left(\frac{\bar{\eta}}{L_{\text{map}}}\right)^2\frac{v\,\sigma_{\beta,a}^2\tau_{\beta,a}}{1+(\omega_z\tau_{c,a})^2}$；独立项扩散系数 $D_{\text{ind}}=\left(\frac{\bar{\eta}}{L_{\text{map}}}\right)^2\frac{v}{f}(\gamma_{N,r}+\gamma_{N,p})\sigma_{\text{LIO}}^2$；有限窗过渡因子 $\phi_a(M)=\frac{1+2\sum_{m=1}^{M-1}(1-m/M)\rho_{\beta,a}(m)}{f\tau_{\beta,a}}$（$\Delta s\ll\ell_\beta$ 时 $\phi_a\Delta s\propto\Delta s^2$ 呈假弹道效应；$\Delta s\gg\ell_\beta$ 时 $\phi_a\to 1$）。
  - **T1′ 的三点关键推论**：(1) **慢变项绝对主导**：$\sum_a D_{\theta,a}/D_{\text{ind}}\approx\frac{2\sigma_\beta^2\tau_\beta}{(\gamma_{N,r}+\gamma_{N,p})\sigma_{\text{LIO}}^2/f}\approx\frac{2.4\times 10^{-3}}{5.9\times 10^{-6}}\approx 4\times 10^2$（按 $f=10\text{ Hz}$ 待验证计，与题干 5 s 时空高估 $\Gamma=112/375$ 一致），原 T1 独立点噪声公式失效；(2) **转弯洛伦兹抑制**：螺旋急弯（$\omega_z\tau_c\sim 1$）除抵消弹道项外，还以 $[1+(\omega_z\tau_c)^2]^{-1}$ 压低 $D_\theta$；(3) **Beltway1 主导项判别**：$230\text{ s}$ 约含 $77$ 个 $3\text{ s}$ 相关块，若 $g_{\text{rat}}\ell_\beta\sim 1$（待验证），纯零均值扩散仅约 $\sqrt{77}\times 0.02^\circ\approx 0.18^\circ\text{/轴}$，远小于基线终点误差 $1.5^\circ\text{–}1.70^\circ$ 且 3 次重复极稳（题干），说明 Beltway1 终点误差主要由 $\mu_\beta$ 弹道项（或超慢分量，待验证）贡献。
- **T1-3 要不要改？（保留渐近阶数，必须补三处修正）**：
  1. **渐近阶数保留**：持续运动（$s_k\asymp k$）且 $k\gg f\tau_\beta\approx 30$（待验证）时，$Q_g\equiv 0\implies\sigma_g=\mathcal{O}(k^{-1/2})$，无偏扩散 $\text{NEES}_g=\Omega(k s_k)=\Omega(k^2)$、直道有偏 $\Omega(k s_k^2)=\Omega(k^3)$ 不变（驻车 $v=0$ 时 $P_g$ 随 $k$ 降而 $s_k$ 不变，写 $k s_k$ 更严密）。
  2. **短程拐点修正**：$k\lesssim f\tau_\beta$ 内即使 $\mu_\beta=0$，$\tilde{\beta}$ 局部准恒定也会呈暂态 $\propto k^3$（题干滞后 49 帧仍有 $\rho=0.28$），阶数拟合须取 $k>100$。
  3. **全雅可比坐标系修正**：`grav`（$^G\hat{g}$）定义在初始地图系，直接拿倾角误差除 $P_g$ 易遭审稿人质疑状态混用；应改算机体系重力误差 $e_{g^b}=({}^G\hat{R}_I^\top{}^G\hat{g})\ominus{}^I g_{\text{GT}}$ 及传递协方差 $P_{g^b}=J_R P_{\text{rot}} J_R^\top+J_g P_g J_g^\top$。由题干数字，$\sqrt{0.011^2+0.0019^2}\approx 0.0112^\circ$，$\text{NEES}_{g^b}=(1.70/0.0112)^2\approx 2.31\times 10^4$，与题干 $2.3\times 10^4$ 精确吻合且无懈可击。

## 2. E3 实验设计（仅开发集，28 次新 LIO 运行，4 路并行约 20 min + 离线约 15 min）

- **测量量**：(1) 闭环 `rms_dtilt(Δs)`、航向解旋累积倾角 $\int R_z(-\psi)d\hat{\Theta}$ 与 4-DoF Z RMSE；(2) E2 离线工具测得的实测力臂 $L_{\text{map}}$、$(\mu_\beta,\sigma_{\beta,a},\rho_{\beta,a},\gamma_{N,a})$ 与单步开环增益 $g_{\text{rat}}$；(3) `states.csv` 中 $\sigma_g(k)$ 与全雅可比 $\text{NEES}_{g^b}(k)$。
- **LIO 配置矩阵（固定关闭 VAG 即 `L000`，`slot.sh` 闸门限 4 路并行，单次 2–3 min）**：
  - **E3-1 力臂与体素缩放（Beltway1，10 次新运行 $\approx 8\text{ min}$）**：默认体素下扫 `max_range` $\in\{25,40,60,80,100\}\text{ m}$（默认配置若为 `100 m/0.5 m` 待验证则复用 `C0_base` 3 次基线，`25 m` 跑 3 次验确定性，余各 1 次 $\to 6$ 次）；默认距离下扫 `voxel_size` $\in\{0.25,0.5,1.0,1.5\}\text{ m}$（3 次新运行；`0.25 m` 限 2 路并发防超 23 GB 内存）+ `C3_lockg` 对照（1 次）。
  - **E3-2 弹道 vs 螺旋抵消微扰实验（Beltway1 + PG1，10 次新运行 $\approx 8\text{ min}$）**：施加对称外参倾角微扰 $\delta\theta_{\text{ext}}\in\{0^\circ,\pm 0.15^\circ,\pm 0.30^\circ\}$（Beltway1 新跑 4 次非零档；PG1 跑全部 5 档 + PG1 `C3_lockg` 1 次）。
  - **E3-3 协方差坍缩与 $Q_g$ 消融（Beltway1 + PG1，8 次新运行 $\approx 5\text{ min}$）**：扫 $Q_g\in\{0,10^{-10},10^{-8},10^{-6},10^{-4}\}\;\text{rad}^2/\text{s}$（代码是否已有 $Q_g$ 接口待验证；两序列各跑 4 个非零档共 8 次）。
- **事前锁定协议（零自由参数，防循环论证）**：
  1. **开环物理标定**：用 E2 离线工具在 Beltway1 **真值位姿局部地图**上做单帧匹配（绝不读取 LIO 闭环漂移轨迹），提取 $(\mu_\beta,\sigma_{\beta,a},\rho_{\beta,a})$；再对单帧入图注入合成微扰 $\delta\theta_0=0.05^\circ$，由下一帧匹配偏移直接读出单步开环增益 $\kappa\implies g_{\text{rat}}=\kappa/\Delta s$。
  2. **时序折半交叉锁定**：因 $\rho_{49}=0.28$，短窗估计 $\hat{\mu}_\beta,\hat{\tau}_\beta$ 方差大；将 Beltway1 对半分（前半 $0\text{–}115\text{ s}$ 约 $38\tau_\beta$ 与后半 $115\text{–}230\text{ s}$），在前半开环标定并写入带 SHA256 哈希的 `e3_locked.json`，零调参盲测后半段及全部消融配置（再反向交叉核验）。
- **证伪判据**：(1) **幅值**：Beltway1 留出段（$\Delta s\ge 70\text{ m}\approx 3\ell_\beta$）锁定预测 `rms_dtilt_pred(Δs)` 与实测比值超出 $[1/3,\,3]$（均方误差差逾 1 个数量级）；(2) **力臂缩放**：漂移率对**实测力臂 $L_{\text{map}}$** 双对数斜率的 95% 块自助法（block $\ge 10\text{ s}$）置信区间不含 $-1$（或斜率 $>-0.3$）；(3) **几何抵消**：差分倾角 $\|\hat{\Theta}_{\text{pert}}\ominus\hat{\Theta}_{\text{base}}\|$ 在 Beltway1 上双对数斜率 $<0.75$，或在 PG1 连续 $\ge 3$ 圈螺旋上斜率 $>0.3$；(4) **坍缩与反事实**：$Q_g=0$ 时 $\sigma_g(k)$（$k\ge 100$）对数斜率偏离 $-0.5$ 超 $\pm 0.1$，或 $\text{NEES}_{g^b}(k)$（$k>100$）斜率未达 $\ge 1.5$（去偏）/ $\ge 2.5$（含偏）；或仅调大 $Q_g>0$ 即消除 Beltway1 上 $>50\%$ 的 4-DoF Z RMSE（基线 $7.12\text{ m}$）。
- **PG1 怎么用**：**严禁直接与真值比倾角**（螺旋漂移仅约 $0.1^\circ\text{–}0.3^\circ$，被真值 $0.1^\circ$ 慢变误差淹没）。**正确用法**：(1) **同序列差分法（主力）**：取 $\Delta\hat{\Theta}(s)=\hat{\Theta}_{\text{pert}}(s)\ominus\hat{\Theta}_{\text{base}}(s)$，真值误差**精确对消为零**，干净检验螺旋抵消与 $\omega_z\tau_c$ 抑制；(2) **无真值内态检验**：由 `states.csv` 验证 $\sigma_g(k)\propto k^{-1/2}$；(3) **Z 轴先验后用**：先用同 $(x,y)$ 跨层立柱/坡道点云配准核验真值 Z 是否受 $0.1^\circ$ 姿态连带污染（待验证），干净则报 4-DoF Z，否则改报立柱/墙面垂直度自洽误差。

## 3. 致命风险：审稿人否定路径与预防

1. **批“单轨迹过拟合 / 弹道与扩散共线”**：Beltway1 仅 1 条轨迹且重复极稳，事后拟合必被拒。**预防**：E2 真值图开环标定 + 前后半程交叉哈希锁定 + 外参微扰差分正交分离弹道项，并明示泛化检验交由冻结测试集（其余 Odyssey + Boreas-RT）盲测。
2. **批“`max_range` 饱和假证伪与体素混杂”**：高速路 $>60\text{ m}$ 地面点稀疏使名义距离与力臂脱钩，改体素也同时改变 $\beta(t)$。**预防**：纳入 $25\text{–}60\text{ m}$ 敏感区，横轴取实测 $L_{\text{map}}$，并补画代入各配置开环 $(\sigma_\beta,\mu_\beta,g_{\text{rat}})$ 后的无量纲主曲线坍缩图。
3. **批“既然 $Q_g=0$ 致病，调大 $Q_g>0$ 即可，何必用方法 M？”**：**预防**：用 E3-3 实证 $Q_g>0$ 仅使 $^G\hat{g}$ 顺从倾斜地图旋转（消除坍缩假象），但入图棘轮未断，4-DoF Z 漂移仍在 $\sim 7\text{ m}$ 量级，直接锁死方法 M 的必要性。
4. **批“$\text{NEES}_g$ 跨系混算”与“PG1 脏真值”**：**预防**：全程报全雅可比 $\text{NEES}_{g^b}$；PG1 绝不画对真值倾角曲线，只画无真值差分 $\Delta\hat{\Theta}(s)$。

## 4. 最小可行版本（MVP：只做 3 件事，共 10–11 次新运行 / 约 9 min 回放）

1. **Beltway1 开环事前锁定预测 + `max_range` 四档消融（`25/40/60/100 m`，3–4 次新运行）**：前半程真值图开环锁定全部参数，零调参预测后半程及 4 档力臂的 `rms_dtilt(Δs)`，坐实 T1-2′ 幅值与 $L_{\text{map}}^{-1}$ 律。
2. **Beltway1 vs PG1 对称外参微扰差分实验（$\delta\theta_{\text{ext}}=\pm 0.2^\circ$，4 次新运行）**：用 $\hat{\Theta}_{+}\ominus\hat{\Theta}_{-}$ 零真值依赖地呈现“高速直道弹道发散 vs 螺旋坡道有界抵消”。
3. **Beltway1 全雅可比 $\text{NEES}_{g^b}(k)$ 阶数 + $Q_g\in\{10^{-8},10^{-6},10^{-4}\}$ 消融（3 次新运行）**：验证 $k>100$ 增长阶数，并证明单开 $Q_g>0$ 治标（修协方差）不治本（救不了 4-DoF Z 漂移）。
