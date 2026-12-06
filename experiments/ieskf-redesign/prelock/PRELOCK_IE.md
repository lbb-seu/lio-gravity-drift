# PRELOCK_IE：T-RO 线——重设计 FAST-LIO2 IESKF（IE）判定标准

状态：锁定后只可追加。设计以 `IESKF_DESIGN.md` v1 为基础，并以 Carbon 审阅（ier_c_out.txt）的 7 条必改项为准；两者冲突时，以本文件为准。

## 设计（实现于 wt_ie / ws_ie，基于 main 9149a5e；新开关 `ie/enable` 默认关闭，关闭时与 main 逐位一致）

### 1. 状态（use-ikfom）
- 删除 S2 grav，重力取常量 g_w = (0, 0, −g)；
- 新增 vect2 Θ（地图系相对重力系的水平倾角）与过程噪声 ntheta；
- 维度：state::DIM 24 → 23，DOF 仍为 23，process_noise_dof 12 → 14；
- pos 存地图系位置 t_M；rot、vel 在重力系；ṫ_M = R(Θ)ᵀ·v。
- 依 Carbon 第 1、4 条，按其中列出的 get_f、df_dx、df_dw、h_share_model、IMU_Processing 函数清单实现。

### 2. 点变换与入图
- 当前点：p_m = t_M + R(Θ)ᵀ·R·(R_LI·p + t_LI)；配准、入图、ikd-tree 检索和切框都用 p_m；
- 点到面残差对 Θ 的雅可比，按 Carbon 第 4 条给出的形式；
- 对外输出：
  - 姿态直接用 R（重力系）；
  - 位置按增量积分：p_W,k = p_W,k−1 + R(Θ_k)·(t_M,k − t_M,k−1)；
  - 评测使用这个输出。

### 3. esekfom
- update_iterated_dyn_share_modified 中硬编码的 12 列，全部改为状态自由度；
- 重力残差按 W_g 预白化后，与点到面残差一起参与同一次迭代。

### 4. 噪声单位
- 配置里的噪声按连续谱给出；进入 predict 时一律按 Q_ikfom = Q_c / dt 离散化；
- Q_Θ,ikfom = q_Θ·‖v‖ / dt，静止时为 0；
- 需在报告中写明：这样处理后，C0 的等效噪声如何对应原版。

### 5. 重力观测（Carbon 第 5 条）
- 观测量：在当前帧机体系下，z_k = ΔR_fwdᵀ·g_raw,mid，用匹配核，W = 7（与 VAG-final 一致）；
- 观测模型：h_g = R_kᵀ·(−g_w) + H_ba,k·b_a；
- 噪声：R_g = diag(g²σ²_vsm·W/gate, g²σ²_vsm·W/gate, σ_z²/gate)，其中 σ_vsm 取 VS-M 中 W = 7 的实测值；
- get_f 的 acc_cov 放宽到 σ_a ≥ 0.5 m/s^{3/2}，避免与重力观测双重计数。

### 6. q_Θ
- 按 Carbon 第 2 条取值：巡航段满足 q_Θ·v ≥ 10·(σ²_ng + σ²_bg,0·τ_g)；
- 由 m300 规格算出具体数值写进报告；锁定后不得改动。

### 7. 初始化（Carbon 第 6 条）
- IMU_init 用 −mean_acc 对齐 g_w 来初始化 rot；
- 全状态 init_P 显式按规格设定；
- 动态起步时 acc_scale 固定为 1，不用转向角速度覆盖 bg；
- [1, 5] s 内冻结 b_a 更新，放开 P_Θ,0。

### 8. 地球自转（Carbon 第 7 条）
- 不显式建模；
- m300 场景下，水平 b_gyr_cov 设下限，使 b_g 能在数十秒内跟踪约 15 °/h 的慢变。

### 9. 先验与零偏噪声
- b_a、b_g 的随机游走和初值按 IMU 规格设定（M 场景按 m300，E 场景按注入参数）；
- 不得用 1e-6 硬压。

## 配置
- **C0**：原版；
- **VF**：VAG-final；
- **IE**：完整重设计；
- **IE_noTheta**：Θ 固定为 0，其余同 IE；
- **IE_level**：IE + 按 Δs/L0（L0 = 50 m）逐步把 Θ̂ 转入入图位姿，只报告。

IMU 场景沿用 PRELOCK_TR：M 为 m300 原始数据；E 为车规注入，种子 11、22、33、44、55，注入脚本复用 `scripts/tr/inject_imu.py`。

## 矩阵（ws_ie 单一构建，SLOT_MAX = 4，1.5x，同批交错）
| 配置 | Beltway1 | PG1 |
| --- | --- | --- |
| C0 | 3 次（M）+ 5 次（E） | 3 次（M） |
| VF | 3 次（M）+ 5 次（E） | 3 次（M） |
| IE | 3 次（M）+ 5 次（E） | 3 次（M） |
| IE_noTheta | 3 次（M）+ 5 次（E） | — |
| IE_level | 1 次（M） | — |

## 判定（基线一律取本批同构建结果；任一不过即"不通过"）
- **P0 等价**：ie/enable 关闭时，与 main 构建同配置相比，Z 和 XY 差都 ≤ 3%；离线单测通过。
- **G1，Beltway1-M（3 次均值）**：
  - IE 的 Z ≤ 1.30 m；
  - tilt_drift_max ≤ 1.0°；
  - RPE ≤ 1.05 × C0；
  - XY ≤ 1.10 × C0；
  - 倾角归一化 NEES 的中位数在 [0.5, 2.0]。口径同 PRELOCK_TR：计入 R_eval 地板，剔除 t = 43.9 s 前后 ±1 s，只统计 t ≥ 30 s 的运动段。
- **G2，Beltway1-E（5 个种子）**：
  - 运动段倾角误差 P90 的均值 ≤ 0.6°；
  - Z 均值 ≤ 1.5 m；
  - NEES 中位数在 [0.5, 2.0]。
- **G3，相对 VF 与消融**：
  - 只报告、不作为门：IE 在 M 和 E 两个场景下的 Z、倾角，分别与 VF 和 IE_noTheta 对比。
  - 结论按下列规则取：
    - IE 在 E 场景下的倾角与 Z 都优于 VF，且优于 IE_noTheta → "IE 值得作为 T-RO 主体"；
    - 不优于 IE_noTheta → "Θ 无净收益"；
    - G1 或 G2 不过 → "IE 原型不成立"。
- **G4，PG1-M**：
  - 不失控：t ≥ 10 s 内 max‖Δrot‖ ≤ 1.0°；
  - Z ≤ 1.05 × C0_PG；
  - RPE ≤ 1.15 × C0_PG。
