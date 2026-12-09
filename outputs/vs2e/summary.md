# VS-2E：同一二进制（ws_vs2）C0 基线报告（只陈述数字，不改判定）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **二进制**: `/project/ws_vs2/devel/lib/fast_lio/fastlio_mapping` (`sha256: 58a7a14cd240a4e735d84eb9a1c85af808d3d86c59a42f8e48b1e0bd4d8944fa`)
- **外参口径**: `--gt-cal odyssey`（与 VS-2 一致）
- **批次健康**: 6/6 healthy，wall=356.5 s，load1_peak=5.04，post_leftover=0（来源：`outputs/vs2e/_batch_logs/vs2d_batch_health_20261206T103212Z.json`）

## 1. 两套二进制（ws_e1 vs ws_vs2）实际生效参数对比

| 类别 | 参数 | ws_e1 生效值 | ws_vs2 生效值 | 运行时是否不同 | 来源 |
| --- | --- | --- | --- | --- | --- |
| preprocess | `preprocess/max_range` | 无上限过滤 (not implemented in preprocess.cpp) | 150.0 m (code default; drops range > 150 m in oust64_handler) | **是** | `git diff 9ab073a..HEAD -- algorithms/vag-fast-lio2/FAST_LIO/src/preprocess.cpp; outputs/vs2e/C0/rep1/fastlio2.log` |
| preprocess | `preprocess/blind` | 2.0 m (from YAML) | 2.0 m (from YAML) | 否 | `configs/vs1/C0_rep1.yaml; outputs/vs2e/C0/rep1/fastlio2.log` |
| preprocess | `preprocess/cone_delta_deg` | 不存在 (0.0 deg) | 0.0 deg (no-op default) | 否 | `git diff 9ab073a..HEAD -- algorithms/vag-fast-lio2/FAST_LIO/src/preprocess.cpp` |
| launch_order | `<rosparam load> vs <param> order in fastlio2_odyssey.launch` | 9ab073a 中 rosparam 在 param 之前（launch 覆盖 YAML）；当前统一使用 HEAD 的 fastlio2_odyssey.launch | ecdab64 将 rosparam 移到 param 之后（YAML 可覆盖 launch 默认值） | 否 | `git diff 9ab073a..HEAD -- configs/odyssey/fastlio2_odyssey.launch` |
| voxel_and_map | `filter_size_surf / filter_size_map / cube_side_length` | 0.5 / 0.5 / 1000.0 (from fastlio2_odyssey.launch; C0/V05/OFF/V2 YAML 未设) | 0.5 / 0.5 / 1000.0 (from fastlio2_odyssey.launch; C0/V05/OFF/V2 YAML 未设) | 否 | `configs/odyssey/fastlio2_odyssey.launch; outputs/vs2e/C0/rep1/fastlio2.log` |
| mapping_and_preprocess | `point_filter_num / max_iteration / feature_extract_enable / mapping/det_range` | 4 / 3 / 0 / 150.0 | 4 / 3 / 0 / 150.0 | 否 | `configs/odyssey/fastlio2_odyssey.launch; configs/vs1/C0_rep1.yaml` |
| mapping_misc | `mapping/grav_proc_noise / mapping/map_stats_file` | 不存在 (0.0 / off) | 0.0 / <off> (no-op default) | 否 | `outputs/vs2e/C0/rep1/fastlio2.log` |

**结论**：两套二进制在体素参数（`filter_size_surf=0.5`, `filter_size_map=0.5`, `cube_side_length=1000`）与 launch 默认值上**实际生效值完全一致**；唯一运行时生效差异是 `ws_vs2` 携带 `ecdab64` 引入的 `preprocess/max_range`（默认 **150.0 m**，在 `Preprocess::oust64_handler` 中丢弃 `range > 150 m` 的点），而 `ws_e1` 无此上限过滤。

## 2. ws_vs2 上 C0 逐次结果与均值

| 组别 | 序列 | rep | 4-DoF XY (m) | 4-DoF Z (m) | 100 m RPE (m) | tilt_drift_max (°) | yaw_drift_end (°) | 来源 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C0_vs2 | Beltway1 | rep1 | 0.640 | 7.435 | 0.3754 | 2.737 | 0.573 | `outputs/vs2e/C0/rep1/eval.json`, `outputs/vs2e/C0/rep1/official_metrics.json` |
| C0_vs2 | Beltway1 | rep2 | 0.699 | 7.400 | 0.3760 | 2.714 | 0.645 | `outputs/vs2e/C0/rep2/eval.json`, `outputs/vs2e/C0/rep2/official_metrics.json` |
| C0_vs2 | Beltway1 | rep3 | 0.699 | 7.400 | 0.3759 | 2.712 | 0.649 | `outputs/vs2e/C0/rep3/eval.json`, `outputs/vs2e/C0/rep3/official_metrics.json` |
| **C0_vs2 均值** | Beltway1 | n=3 | **0.6793** | **7.4117** | **0.3758** | **2.721** | **0.622** | `outputs/vs2e/summary.json` |
| C0_PG_vs2 | ParkingGarage1 | rep1 | 0.205 | 0.454 | 0.3071 | 1.175 | 0.028 | `outputs/vs2e/C0_PG/rep1/eval.json`, `outputs/vs2e/C0_PG/rep1/official_metrics.json` |
| C0_PG_vs2 | ParkingGarage1 | rep2 | 0.205 | 0.453 | 0.3076 | 1.174 | 0.029 | `outputs/vs2e/C0_PG/rep2/eval.json`, `outputs/vs2e/C0_PG/rep2/official_metrics.json` |
| C0_PG_vs2 | ParkingGarage1 | rep3 | 0.205 | 0.453 | 0.3076 | 1.172 | 0.027 | `outputs/vs2e/C0_PG/rep3/eval.json`, `outputs/vs2e/C0_PG/rep3/official_metrics.json` |
| **C0_PG_vs2 均值** | ParkingGarage1 | n=3 | **0.2050** | **0.4533** | **0.3074** | **1.174** | **0.028** | `outputs/vs2e/summary.json` |

与旧构建 `ws_e1` 上 C0 对比（Beltway1）：
- VS-1 C0 (`ws_e1`, `outputs/vs2/verdict.json`): XY=**0.583 m**, Z=**7.113 m**, 100 m RPE=**0.3813 m**
- VS-2D C0 (`ws_e1`, `outputs/vs2d/summary.json`): XY=**0.5880 m**, Z=**7.1477 m**, 100 m RPE=**0.3810 m**
- VS-2E C0_vs2 (`ws_vs2`, `outputs/vs2e/summary.json`): XY=**0.6793 m**, Z=**7.4117 m**, 100 m RPE=**0.3758 m**

## 3. 同一构建（ws_vs2）下的比值：V2 / C0_vs2 与 OFF / C0_vs2

| 比值项 | 序列 | 分子来源 | 4-DoF XY 比值 (分子/分母) | 4-DoF Z 比值 (分子/分母) | 100 m RPE 比值 (分子/分母) |
| --- | --- | --- | --- | --- | --- |
| `V2 (VS-2) / C0_vs2` | Beltway1 | `outputs/vs2/verdict.json` | **1.0329** (+3.29%, 0.7017/0.6793) | **0.1192** (-88.08%, 0.8837/7.4117) | **0.9993** (-0.07%, 0.3755/0.3758) |
| `V2 (VS-2D) / C0_vs2` | Beltway1 | `outputs/vs2d/summary.json` | **1.0275** (+2.75%, 0.6980/0.6793) | **0.1189** (-88.11%, 0.8813/7.4117) | **0.9870** (-1.30%, 0.3709/0.3758) |
| `OFF (VS-2, n=1) / C0_vs2` | Beltway1 | `outputs/vs2/verdict.json` | **1.0025** (+0.25%, 0.6810/0.6793) | **0.1320** (-86.80%, 0.9780/7.4117) | **1.0075** (+0.75%, 0.3786/0.3758) |
| `OFF (VS-2D, n=3) / C0_vs2` | Beltway1 | `outputs/vs2d/summary.json` | **1.0025** (+0.25%, 0.6810/0.6793) | **0.1320** (-86.80%, 0.9780/7.4117) | **1.0075** (+0.75%, 0.3786/0.3758) |
| `V2_PG (VS-2) / C0_PG_vs2` | ParkingGarage1 | `outputs/vs2/verdict.json` | **1.0098** (+0.98%, 0.2070/0.2050) | **0.9971** (-0.29%, 0.4520/0.4533) | **0.9696** (-3.04%, 0.2981/0.3074) |

## 4. 按同一构建 C0_vs2 作基线的 P1 XY 门数值核对（不改锁定判定）

- 同一构建 `C0_vs2` Beltway1 4-DoF XY 均值 = **0.6793 m**，对应 1.10× 阈值 = **0.7473 m**（来源：`outputs/vs2e/summary.json`）。
- VS-2 `V2` 4-DoF XY 均值 = **0.7017 m**（来源：`outputs/vs2/verdict.json`），比值 `V2 / C0_vs2` = **1.0329**（+3.29%），数值上**满足** `<= 1.10`。
- VS-2D `V2` 4-DoF XY 均值 = **0.6980 m**（来源：`outputs/vs2d/summary.json`），比值 `V2 / C0_vs2` = **1.0275**（+2.75%），数值上**满足** `<= 1.10`。
- 注：以上仅为同一构建基线的数值对照，不修改 `outputs/vs2/verdict.json` 已锁定的总判定（`FAIL`）。
