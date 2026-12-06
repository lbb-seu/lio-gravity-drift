# VAG-final 冻结与测试集一次性评测预注册（HT2 + Boreas tunnel）

## 冻结
- **代码**：main 9149a5e（`vag_gravity_anchor.hpp`、`laserMapping.cpp` 与 VS-4 所用 ws_vs2 的源码逐字一致）。
- **配置 VAG-final**：`configs/vs4/V7_rep1.yaml` 去掉 `diag_log_file` 后，另存为 `configs/final/vag_final.yaml`。
  - Boreas 版本 `configs/final/vag_final_boreas.yaml`：只把 extrinsic_T 改为 [0, 0, 0.28]，与 `experiments/boreas-adapter` 一致。
- **基线 C0**：`configs/vs4/C0_rep1.yaml` 同样去掉诊断项，另存为 `configs/final/c0.yaml`；Boreas 版同上处理。
- **二进制**：在新建的 ws_final（FAST_LIO 指向 main 工作树）用 Release 构建一次，记录 sha256。C0 与 VAG-final 用同一个二进制。
- 冻结后不得修改代码、配置或评测脚本。若评测脚本有 bug，只能修 bug，并在报告中写明，不得改动指标定义。

## 序列与次数
- **Odyssey HighwayTunnel2**：19.46 km，真值采用 paper-odyssey 的 gt_reconstructed 重建版。
- **Boreas-RT tunnel**（boreas-2024-12-04-14-28）：约 2.0 km。
- C0 与 VAG-final 各跑 3 次，回放 1.5x，经 slot.sh（SLOT_MAX = 4），同批交错提交。运行资格门同 VS 系列：eff_rate ≥ 1.45x，coverage ≥ 99.5%。

## 评测口径
- **Odyssey**：使用冻结评测外参（`experiments/eval-calibration/README.md` final 算子）。HT2 的逐序列 ΔR_eval 按该 README 规定的零里程计流程标定一次并记录；标定只用真值与 IMU，不使用任何 LIO 输出。
- **Boreas**：沿用 `experiments/boreas-adapter` 的评测器（gravity_up.txt）。0.28 m 杆臂未修正，在报告中注明。
- 报告全部指标，不论好坏：
  - 4-DoF Z RMSE / 终点；
  - 4-DoF XY；
  - SE(3) ATE；
  - 首帧对齐 APE；
  - 100 m RPE（official_metrics_ref.py）；
  - tilt_drift_max / RMS / 终点；
  - tilt_abs RMS；
  - 俯仰、横滚 1.5–3.0 Hz 占比。

## 预注册判断（一次性，结果直接写进论文，不据此修改方法）
1. **失控**：任一次运行 tilt_drift_max > 5° 记为失控。之前在 HT2 上原 VAG 失控到 18°，Boreas tunnel 上 tilt RMS 为 1.75°。
2. **主要判断**：每条序列上，VAG-final 的 4-DoF Z RMSE 均值 < C0 均值。
3. **次要判断**，只报告：
   - XY 与 100 m RPE 是否 ≤ 1.10 × C0；
   - 与旧 VAG（L050）的已有记录对比，即 `experiments/highway-blind`、`experiments/boreas-adapter`。注明旧记录口径不同（外参、回放速率）。
4. 结论按实际写，三选一：
   - "稳定且有效"：两条都不失控，且主要判断成立；
   - "有效但不稳定"：主要判断成立，但有失控；
   - "无效"。
