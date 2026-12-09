# 盲测草图说明与数据来源（blind_figs）

- **主机与仓库**：`9950x`（容器 `lio-lab`，`/project`）
- **生成脚本**：`scripts/paper/blind_figs.py`
- **矩阵与标定配置**：`configs/blind/matrix.yaml`、`outputs/blind/judge/calib/`
- **坐标系与口径说明**：
  - ① 俯视轨迹：复用 `scripts/blind/judge_blind.py`（`extract_grav_traj` + `align_vec_to_z` 调平 + `align_yaw_xyz` 4 自由度对齐）将估计轨迹对齐到 GT 重力调平系 `p_lvl`，叠加 GT 俯视轨迹。
  - ② 高程误差：4 自由度对齐后的高程残差 `Δz = z_est_aligned - z_gt_lvl`（m），横轴为 GT 累计行驶距离（km）。
  - ③ 倾角误差：按 `outputs/blind/diag2.py` 的 `t0` 对齐口径（`R_al = (R_g[0] @ R_e_lvl[0].T) @ R_e_lvl`，计算与 GT 重力上轴夹角，单位 °），横轴为相对 `gt['t0']` 的时间（s）。
  - 总览柱状图：读取 `outputs/paper/blind_tables/metrics.json` 中的口径 A（`n=3` 均值比 C0 均值），纵轴取对数，红色虚线标出 `1.0` 基准线。

## 1. 逐序列 3 联图（均取 `rep1`）

| 序列 | 输出文件 | 里程 (km) | 对比配置（均取 `rep1`） | 数据来源目录 | 备注 |
| --- | --- | ---: | --- | --- | --- |
| Boreas_freeway | `fig_Boreas_freeway.png`, `fig_Boreas_freeway.pdf` | 56.15 | C0, IEV2, IEV2_noTheta | `outputs/blind/Boreas_freeway/{C0,IEV2,IEV2_noTheta}/rep1/` | — |
| Boreas_skyway | `fig_Boreas_skyway.png`, `fig_Boreas_skyway.pdf` | 11.09 | C0, IEV2, IEV2_noTheta | `outputs/blind/Boreas_skyway/{C0,IEV2,IEV2_noTheta}/rep1/` | — |
| CountryRoad1 | `fig_CountryRoad1.png`, `fig_CountryRoad1.pdf` | 8.77 | C0, IEV2, IEV2_noTheta | `outputs/blind/CountryRoad1/{C0,IEV2,IEV2_noTheta}/rep1/` | — |
| ForestRoad1 | `fig_ForestRoad1.png`, `fig_ForestRoad1.pdf` | 1.62 | C0, IEV2, IEV2_noTheta | `outputs/blind/ForestRoad1/{C0,IEV2,IEV2_noTheta}/rep1/` | 外参未通过质检（`fallback: none`），倾角图含未标定残余 |
| Highway1 | `fig_Highway1.png`, `fig_Highway1.pdf` | 12.05 | C0, IEV2, IEV2_noTheta | `outputs/blind/Highway1/{C0,IEV2,IEV2_noTheta}/rep1/` | — |
| InnerCity1 | `fig_InnerCity1.png`, `fig_InnerCity1.pdf` | 1.26 | C0, IEV2, IEV2_noTheta | `outputs/blind/InnerCity1/{C0,IEV2,IEV2_noTheta}/rep1/` | 动态起步，`t0` 对齐倾角含初始 ~2.0° 常值偏移（t=5s 已收敛至 <0.15°） |
| Suburb1 | `fig_Suburb1.png`, `fig_Suburb1.pdf` | 4.52 | C0, IEV2_cold | `outputs/blind/Suburb1/{C0,IEV2_cold}/rep1/` | 冷启动序列，无 `IEV2`/`IEV2_noTheta`，对比 `C0` 与 `IEV2_cold` |

## 2. 总览柱状图

- **输出文件**：`fig_overview_ratios.png`、`fig_overview_ratios.pdf`
- **数据来源**：`outputs/paper/blind_tables/metrics.json`（由 `scripts/paper/blind_tables.py` 汇总全部 3 次重复实验生成）
- **口径说明**：
  - 纵轴为对数坐标的比值 `mean(IEV2) / mean(C0)`（`Suburb1` 取 `mean(IEV2_cold) / mean(C0)`），越低越好；虚线为 `1.0`。
  - A/D 组序列取全程 4-DoF 指标；B 组序列（`Highway1`、`InnerCity1`）按判定同口径取 `t >= 5 s` 切片 4-DoF 指标。

| 序列 | 选用配置 | Z 比 C0 | XY 比 C0 | 100 m RPE 比 C0 |
| --- | --- | ---: | ---: | ---: |
| Boreas_freeway | IEV2 | 0.0075× | 0.3500× | 0.5568× |
| Boreas_skyway | IEV2 | 0.2007× | 0.9382× | 0.5384× |
| CountryRoad1 | IEV2 | 0.0180× | 1.2566× | 0.7306× |
| ForestRoad1 | IEV2 | 0.2181× | 0.2875× | 1.1438× |
| Highway1 | IEV2 | 0.0066× | 0.9961× | 0.9227× |
| InnerCity1 | IEV2 | 0.1620× | 0.8430× | 1.3457× |
| Suburb1 | IEV2_cold | 0.0132× | 0.4689× | 0.6786× |
