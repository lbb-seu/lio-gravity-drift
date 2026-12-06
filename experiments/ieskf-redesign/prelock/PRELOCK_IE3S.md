# PRELOCK_IE3S：IE 第 3 轮简化版（删除起步特例，用相关初始先验替代；只修 B2）

状态：锁定后只可追加（v2 版已吸收 Carbon 审阅 `CARBON_REVIEW_IE3S.md` 第 1–4 条）。本文取代 `PRELOCK_IE3.md`；后者在实现完成前作废，未产生任何运行结果。
- 起点：IE-2 源码，即 `wt_ie3s`（分支 ie3-simple），由 9149a5e + `outputs/ie3/ie2_src.diff` + IE-2 头文件构成。
- 除本文改动外，一律沿用 IE-2 的设定，包括噪声、q_Θ、W = 7、σ_vsm、R_grav、acc_cov，以及 predict_ie 中 `1/2` 改为 0.5 的修复。

## 动机
IE-1 至 IE-3 草案在起步阶段陆续加入了这些机制：b_a 冻结、Θ 冻结、5 s 重调平、两套静止判定、秩-2 注入。
- 诊断出的 B1、B3、B4，以及 IE-2 的静止路径 bug，都由这些机制本身引起。
- 原理上，起步时地图就是首帧点云，所以初始姿态的水平倾角误差与 Θ 是同一个量。用一个相关的初始协方差表达这一点，就能让重力观测自然地同时纠正二者，无需任何特例。

## 删除（代码净减少）
- `b_a` 冻结窗口（`ba_freeze_T` 及相关的 `P` 改写；`ie_diag.csv` 表头保留 `ba_frozen` 列恒写 `0` 以兼容评测脚本）；
- 重力起步时间门控（`grav_start_T`，`ready_` 仅由窗口满 `W` 帧有效速度与 `gate > 1e-4` 决定）；
- `Θ` 冻结（`theta_frozen`）、`init_relevel`、秩-2 注入、`init_meas_sum`；
- 两套静止/动态判定，即 `ie_imu_processing.hpp` 中首 0.1 s 的判定与 `laserMapping` / `ie_gravity_obs.hpp` 中 1 s 的判定。

节点启动时（`ie/enable = true`）若 `nh.hasParam` 检测到以下任一已删参数则 `ROS_FATAL` 并以非零码退出：`ie/grav_start_T`、`ie/ba_freeze_T`、`ie/init_relevel`、`ie/init_relevel_T`、`ie/init_static_disp_m`、`ie/init_static_vel_mps`、`ie/init_static_gyr_deg_s`、`ie/init_sigma_theta_deg`、`ie/init_sigma_bg_static_dph`、`ie/init_sigma_bg_dynamic_dph`；新增/保留初始先验参数为 `ie/init_sigma_common_deg`（`3.0`）、`ie/init_sigma_rot_xy_deg`（`0.1`）、`ie/init_sigma_bg_dph`（`300.0`）、`ie/init_sigma_ba_mg`。

## 初始化（t = 0，第一批 IMU 之后，唯一的一条起步规则）
- **状态**：
  - rot：由首批 IMU 的 −mean_acc 调平，与 IE-1 相同；
  - Θ = 0，vel = 0，b_g = 0，b_a = 0；
  - pos = 0。
- **协方差**：`P0 = P_indep + B·(σ_c²·I₂)·Bᵀ`。
  - 共模方向 `B` 在 `Θ = 0`、`v = 0` 下取：`B_rot = R0ᵀ·E_xy`，`no_theta = false` 时 `B_Θ = I₂`、`no_theta = true` 时 `B_Θ = 0`（并保留 `no_theta` 对 `Θ ≡ 0` 的雅可比与后验锁定），其余块为 `0`。`no_theta = false` 时地图点 `p_m = t_M + R(Θ)ᵀR·p` 对 `B` 一阶不变，即 `h_x,lidar·B = 0`。
  - `σ_c = 3°`：由动态起步时运动加速度上限 `0.5 m/s²` 除以 `g` 得到（约 `2.9°`，取整为 `3°`，事先固定）。
  - `P_indep` 中：
    - `rot` 块取 `R0ᵀ·diag(σ_xy², σ_xy², 1e-4)·R0`，其中水平分量 `σ_xy = 0.1°`（静止调平噪声底），偏航方差 `1e-4 rad²` 沿用 IE-1；
    - `Θ` 独立对角块取方差 `1e-10 rad²`（即 `σ = 1e-5 rad`），因首帧地图与首帧姿态严格同源；
    - b_g：σ = 300 °/h，无论静止还是动态；
    - b_a：每轴 σ 不改，沿用 IE-2 已预锁的场景值：M 场景 0.51 mg，E 场景 5.196 mg（ie/init_sigma_ba_mg）。现在直接写入 P_indep，不再经过冻结后重置。本轮不改任何先验数值（依据 Carbon 审阅第 2 条：原草稿中的 3.5 mg 计算有误，且跨场景套用）。
    - 其余与 IE-1 相同。
- **之后**：
  - 从第一帧起，Q_Θ、Q_ba、Q_bg 全部正常；
  - 重力观测在匹配核窗口满 W 帧后正常启用，没有其他门控；
  - 门控权重仍用 IE-1 的连续门。

## 修复 B2（重力观测模型本身的错误，与起步无关）
- **中点姿态**：`pushPosterior` 用 `R_mid = R_prev·Exp(½·log(R_prevᵀR_end))` 计算 `v_b = R_midᵀ·(Δt_M/dt)`。
- **帧区间精确对齐与陀螺前传**：`prepareScan` 缓存上一帧末条 IMU 与帧末时刻 `t_prev_end`（`reset()` 时清空；首帧无 `t_prev_end` 时取 `t_beg`），在精确帧区间 `[t_start, t_end]`（`t_start = t_prev_end`）上做时间加权积分计算 `f_b`、`omega_b` 与 `dR_gyro`（首段由 `last_imu_` 插值从 `t_start` 积至 `imus.front()`，末段由 `imus.back()` 延拓至 `t_end`，消除每帧约 4 ms 缺口且不跨帧重算），并在中点 `t_mid = ½(t_start + t_end)` 处线性插值切分保存前半帧 `dR_head_half` 与后半帧 `dR_tail_half`。匹配核内相对旋转改用中点步进 `dR_step[k] = buf_[win_beg+k−1].dR_tail_half · buf_[win_beg+k].dR_head_half` 构造 `dR_mid[j]`；中心帧前传改为左乘：`dR_fwd = buf_[mid].dR_tail_half · buf_[mid+1].dR_gyro · … · pending_.dR_gyro`。

## 不做
不加输出平滑；输出律仍是 IE-1 的 p_W,k = p_W,k−1 + R(Θ_k)·Δt_M,k。

## 单测
- ie/enable = false 时与 main 逐位一致；
- 原有雅可比单测全部重跑；
- `P0` 对称、正定（条件数 `< 1e11`），且 `no_theta = false` 时在 `Θ = 0` 处任意非退化点面雅可比满足 `‖h_x,lidar·B‖∞ < 1e-9`；
- B2：(1) 在固定世界系 `6%` 倾斜坡面 `R(t) = R_x(arctan 0.06)·R_z(ωt)`（`ω = 25°/s`、匀速 `5 m/s`）的解析圆周轨迹上，`a_dyn` 纵向偏差及 `z_k − R_endᵀ(−g_w)` 各轴偏差均 `< 0.1 mg`；(2) 在非共轴三维旋转 `R(t) = R_z(25°/s·t)·R_x(15°/s·t)`（`p(t) ≡ 0`，含非零 `b_a`）上，`z_k − (R_endᵀ(−g_w) + H_ba,k·b_a)` 各轴偏差 `< 0.1 mg`；
- 静态起步的合成序列上（解析数据，仅作实现单测）：b_g 在 5 s 内收敛到真值的 ±20 °/h 以内，滤波数值稳定。

## 判据：与 IE-2 完全相同，单一判定，使用 `trajectory.tum`
- P0：单测；同批 C0_ie 与 C0_main，Z ≤ 3%，XY ≤ 8%。
- G1、G2、G4 的门限与口径同 IE-2，G4 仍取 t ≥ 5 s 切片。
- 另报，不作为判定：
  - 与 IE-2 的差；
  - PG1 以纯 RLG 姿态为参考的 NEES 与 RPE；
  - 收敛诊断：PG1 动态起步后，t = 1、2、5、10 s 时倾角误差与 Θ，并与 IE-2 的重调平对比（读取 `outputs/ie2/IE2_PG`）。

## 矩阵：与 IE-2 相同，共 87 次，同批交错，SLOT_MAX = 4，1.5x
- IE3S 与 IE3S_noTheta 使用新二进制（ws_ie3s）。
- C0_main、C0_ie（ws_ie3s，ie/enable = false）、VF 同批重跑。
- E 场景使用相同的 15 个种子。

## 停止规则（用户 2026-12-07 批准；锁定后不可更改）
判定出来后，按以下规则决定下一步，不再依据开发集上的失败追加新机制。

1. **全部通过**：冻结 IE3S，按另行预锁的测试规则，在测试集与 Boreas-RT 上做一次性测试。
2. **唯一未通过项是 G4_RPE_t5**（PG1 在 t ≥ 5 s 的 100 m RPE）：同样冻结 IE3S，进入测试集一次性测试，不再为这一项迭代。
   - 论文中如实写为局限：螺旋坡道上局部 RPE 略差。同时报告 Z、XY，以及以 RLG 为参考的结果。
3. **其他任一判据未通过，或 PG1 动态起步收敛明显差于 IE-2**：只做只读诊断。
   - "收敛明显差"的定义：t = 10 s 时倾角误差（相对 GT）的 3 次均值 > 2 × IE-2 的 0.404°。
   - 诊断若证实是实现 bug（代码与锁定规格不符），允许修复到与规格一致后重跑一次；
   - 若是原理问题，向用户汇报，不做事后修补。
4. 任何情况下，都不放宽门限，也不调整已锁定的参数。

---
## 追加（2026-12-07，矩阵开始前，未见任何 IE3S 运行结果）：运行方式改为离线直读
用户要求加快实验。矩阵的运行方式由"实时回放 1.5x"改为离线直读 bag，采用闭环流控：
- 不改任何 LIO 二进制，包括冻结的 ws_final；
- 由外部泵按时间顺序发布 IMU 与点云；FAST-LIO 输出上一帧位姿后，才发布下一帧点云；
- 使用 /clock 仿真时间。

其余规格不变。

**等价性门**：由 C0_main 在 ws_final 二进制上验证，事先锁定，判定前必须通过。
- 离线 × 3 与回放 × 3，在 Beltway1、PG1 上分别比较：
  - Z 均值差 ≤ 3%，XY 均值差 ≤ 8%（与 P0 同口径）；
  - 轨迹帧数 ≥ 回放帧数，即不丢帧。
- 若不通过，则改回回放方式运行矩阵，并在报告中写明。
- 并发路数取用户批准的值，默认仍为 SLOT_MAX = 4。
