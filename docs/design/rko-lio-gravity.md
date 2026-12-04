# RKO-LIO 重力与姿态约束机理拆解

本文基于本仓库检入的 RKO-LIO `v0.4.3` 源码（`algorithms/rko-lio/`，上游 `PRBonn/rko_lio` commit `78d1fbb4107954a1ba0c9a386cb5dba7e4750a0f`）与论文 Section III-D（Malladi et al., IEEE RA-L 2026, arXiv:2509.06593），梳理其加速度计姿态正则化项、自适应权重、运动加速度补偿与零偏估计的实现细节及后续消融开关。

## 1. 核心公式与代码对应

论文 Section III-D 定义的姿态正则化代价与总代价为：

$$
\chi_{\text{ori}}(\mathbf{T}) = \left\|\mathbf{R}(\bar{\mathbf{z}}_a - \mathbf{a}_b) + \mathbf{g}^{\mathcal{O}}\right\|_2^2, \qquad
\chi(\mathbf{T}) = \chi_{\text{icp}}(\mathbf{T}) + \frac{1}{\beta}\chi_{\text{ori}}(\mathbf{T})
$$

在源码中的具体实现位置如下：

| 环节 | 文件与行号（相对 `algorithms/rko-lio/`） | 实现内容 |
| --- | --- | --- |
| 世界重力常量 | `rko_lio/core/util.hpp:57-58` | 硬编码 `GRAVITY_MAG = 9.8107`，`gravity() = [0, 0, -9.8107]^T`（世界系 `+Z` 向上）。 |
| 区间 IMU 统计量 | `rko_lio/core/util.hpp:104-154` | `IntervalStats::update()` 累加两帧 LiDAR 间去零偏加速度之和 `imu_acceleration_sum`、体加速度之和 `body_acceleration_sum`、角速度之和，并用 Welford 算法计算原始加速度模长方差所需累加量 `welford_sum_of_squares`。 |
| 运动加速度 KF 补偿 | `rko_lio/core/lio.cpp:79-114`、`450-454` | `step_body_accel_filter()` 在每帧 ICP 前用 3D 各向同性卡尔曼滤波估计体加速度 `mean_body_acceleration`（$\hat{\mathbf{a}}_b$），并输出 `local_gravity_estimate = avg_imu_accel - new_mean`。 |
| 姿态残差与雅可比 | `rko_lio/core/lio.cpp:180-191` | `build_orientation_linear_system()` 在机体系构造 `predicted_gravity = R^T (-g)`（向上），残差 `r = predicted_gravity - local_gravity_estimate`（与论文残差二范数等价），旋转右扰动雅可比 `J_ori[:, 3:6] = hat(predicted_gravity)`。 |
| 自适应权重 $\beta$ 与联合求解 | `rko_lio/core/lio.cpp:193-235` | `icp()` 计算 `beta = min_beta * (1 + accel_mag_variance)`，并将 `H_ori / beta`、`b_ori / beta` 叠加到已按对应点数归一化的 `H_icp`、`b_icp`（`lio.cpp:177, 215`）。 |
| 静态初始化与零偏估计 | `rko_lio/core/lio.cpp:260-313`、`361-362` | `LIO::initialize()` 在 `initialization_phase == true` 时仅执行一次，计算初始倾角与 `imu_bias`。 |

## 2. 关键机理问题逐项回答

### 2.1 自适应权重 $\beta$ 如何计算？

1. **加速度模长方差 $\sigma_a^2$**：在相邻两帧 LiDAR 之间的 IMU 区间内，`IntervalStats::update()`（`util.hpp:136-140`）对每条去零偏加速度样本的模长 $\|\mathbf{a}_i - \mathbf{b}_a\|$ 运行 Welford 在线方差递推，在 `step_body_accel_filter()`（`lio.cpp:93`）中得到样本方差：
   $$\sigma_a^2 = \frac{\text{welford\_sum\_of\_squares}}{N_{\text{imu}} - 1}$$
   若区间内 IMU 样本数 $\le 1$，则跳过该帧姿态约束（`lio.cpp:84-90`）。
2. **权重公式**：在 `icp()`（`lio.cpp:199-201`）中：
   $$\beta = \begin{cases} \text{min\_beta} \cdot (1 + \sigma_a^2), & \text{min\_beta} > 0 \text{ 且有有效 IMU 统计量} \\ -1 \text{（禁用）}, & \text{否则} \end{cases}$$
3. **相对 ICP 的缩放关系**：`build_icp_linear_system()` 已将 ICP 正规方程除以有效对应点数 $N_{\text{corr}}$（`lio.cpp:177`），因此总正规方程为：
   $$\mathbf{H} = \frac{1}{N_{\text{corr}}}\mathbf{H}_{\text{icp}} + \frac{1}{\beta}\mathbf{H}_{\text{ori}}, \qquad \mathbf{b} = \frac{1}{N_{\text{corr}}}\mathbf{b}_{\text{icp}} + \frac{1}{\beta}\mathbf{b}_{\text{ori}}$$
   注意 **$\beta$ 在分母上**：`min_beta` 越大，姿态约束越弱；振动或加减速导致 $\sigma_a^2$ 增大时，$\beta$ 增大，姿态约束自动变弱。收敛判定仅监测 `chi_icp`，不计入 `chi_ori`（`lio.cpp:213-215`）。

### 2.2 零偏是否只在启动时估计？

是的，而且**默认完全关闭**：

- `LIO::Config::initialization_phase` 默认值为 `false`（`lio.hpp:71`、`config.py:138`）。默认配置下 `LIO::initialize()` 从不被调用，`imu_bias.accelerometer` 与 `imu_bias.gyroscope` 全程保持为零，且第 0 帧位姿为单位阵 $\mathbf{I}$（未做重力调平，但算法内部 `gravity()` 仍假定世界系 `+Z` 竖直向上）。
- 当显式启用 `initialization_phase = true` 时，仅在第 0 帧与第 1 帧 LiDAR 之间调用一次 `initialize()`（`lio.cpp:309-313`），假设该单帧间隔（约 0.1 s）内载体静止：
  - `initial_rotation = FromTwoVectors(avg_accel, [0, 0, 1])`（`lio.cpp:237-242, 272`）；
  - `imu_bias.accelerometer = avg_accel + initial_rotation^T * gravity()`（`lio.cpp:283-284`，因旋转已将 `avg_accel` 对齐到 `+Z`，该零偏仅沿 `avg_accel` 方向吸收模长差 $\|\bar{\mathbf{a}}\| - 9.8107$，横向零偏被吸收进初始倾角）；
  - `imu_bias.gyroscope = avg_gyro`（`lio.cpp:285`）。
- 初始化完成后置位 `initialized_ = true`，**整个运行期间不再更新 `imu_bias`**（除 `restart()` 重置清零 `lio.cpp:526` 外无任何写入点）。

### 2.3 是否对运动加速度做补偿？

**有，但采用的是依赖当前估计姿态的闭环体加速度卡尔曼滤波**（`step_body_accel_filter()`，`lio.cpp:79-114`）：

1. 观测输入：`body_accel_measurement = avg_imu_accel + initial_guess.so3().inverse() * gravity()`（`lio.cpp:94, 451`），即用当前外推姿态扣除重力。
2. 状态递推：状态为机体系平均体加速度 $\hat{\mathbf{a}}_b$（初值 `0`，初协方差 $\mathbf{I}_3$，`lio.hpp:99-102`），常加速度预测，过程噪声 $Q = \frac{(j \Delta t)^2}{3}\mathbf{I}_3$（$j = \text{max\_expected\_jerk}$，默认 `3.0 m/s^3`），观测噪声 $R_{\text{meas}} = \frac{\sigma_a^2}{3}\mathbf{I}_3$。
3. 补偿方式：`local_gravity_estimate = avg_imu_accel - new_mean`（`lio.cpp:109`）。

> **机理观察（对长距离漂移的贡献待实验验证）**：由于 KF 的观测量 `body_accel_measurement` 依赖系统自身已估计的姿态 `initial_guess.so3()`，当里程计出现缓慢累积的倾角误差时，`body_accel_measurement` 会出现与倾角误差对应的低频分量；在低 jerk 稳态下，KF 状态 `new_mean` 会跟踪该分量，使 `local_gravity_estimate = avg_imu_accel - new_mean` 逐渐逼近 `-R_est^T g = predicted_gravity`，从而削弱甚至抵消姿态残差。换言之，体加速度 KF 在低频段可能类似 FAST-LIO2 的在线 `b_a`，吸收缓慢倾角漂移（该假设将在 Step 2 消融中通过日志与替换补偿项直接验证）。

## 3. 重力 / 姿态约束相关参数全表

| 参数名 | 默认值 | 代码位置 | 作用与消融用途 |
| --- | --- | --- | --- |
| `min_beta` | `200.0` | `lio.hpp:80`, `lio.cpp:199-201, 215`, `config.py:141` | 姿态正则化权重下界 $\beta_0$（约束权重为 $1/\beta$）。设 `<= 0`（如 `-1`）完全关闭姿态约束；减小（如 `50 / 20 / 5`）可放大约束，增大则减弱约束。 |
| `max_expected_jerk` | `3.0` (`m/s^3`) | `lio.hpp:74`, `lio.cpp:96-99, 452`, `config.py:139` | 体加速度 KF 过程噪声参数 $j$（$Q = (j\Delta t)^2/3 \cdot \mathbf{I}_3$）。调小使体加速度估计更慢/更保守，调大则更快跟踪 `body_accel_measurement`。 |
| `initialization_phase` | `false` | `lio.hpp:71`, `lio.cpp:260-313`, `config.py:138` | 是否在第 0–1 帧间执行一次静态重力对齐与 IMU 零偏估计。开启要求起步静止。 |
| `GRAVITY_MAG` / `gravity()` | `9.8107` (`[0,0,-9.8107]`) | `util.hpp:57-58`, `lio.cpp:94, 184, 283, 364` | 编译期常量，非运行时参数。定义了世界系固定重力向量。 |
| `body_acceleration_covariance` 初值 | `I_3` | `lio.hpp:102`, `lio.cpp:528` | 编译期初值，控制体加速度 KF 初始收敛速率。 |

## 4. 供 Step 2 机理拆解使用的消融开关清单

1. **免重编译（直接通过 `scripts/rko/odyssey_rko.py` CLI 参数控制）**：
   - 关闭姿态约束：`--min-beta -1`
   - 放大姿态约束：`--min-beta 50` / `--min-beta 20` / `--min-beta 5`
   - 减弱姿态约束：`--min-beta 1000`
   - 抑制体加速度 KF 跟踪速度：`--max-expected-jerk 0.1`（或 `0.01`）
   - 开启首帧重力对齐与静态零偏估计：`--initialization-phase`
2. **需修改 C++ 并重新编译（后续定位 KF 吸收机理时使用）**：
   - 冻结 `new_mean = 0`（取消体加速度 KF，直接以原始 `avg_imu_accel` 约束姿态）；
   - 将 `step_body_accel_filter()` 中依赖 `rotation_estimate` 的观测量替换为基于 LiDAR 速度差分的体加速度，检验是否存在低频倾角吸收。
