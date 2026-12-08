# IE-v3：盲测失败诊断与地图管理重设计（2026-12-07 至 2026-12-08）

- **状态**：诊断已完成；修法 D3/D4 与 ATMM 原型均未通过；地图管理方向**待用户裁决**。
- **代码**：分支 `ie-v3`（worktree `wt_iev3`，构建只在 `ws_iev3`）。所有修法都挂在运行时开关 `ie/v3_variant` 下，默认值 `none` 与 IE-v2 逐位一致：Beltway1 前 300 帧，`trajectory.tum` 297/297 行、`ie_diag.csv` 298/298 行一致。
- **数据**：盲测已用过的序列现为开发数据，留出数据见 [ADR-0004](../../docs/decisions/0004-post-blind-data-split.md)。
- **原始产物**：`outputs/ie_v3/`，该目录被 git 忽略。本目录保存关键报告的副本。

## 1. 盲测失败的根因（`DIAG_REPORT.md`、`D2_REPORT.md`）

IE-v2 盲测只有 1/6 条序列通过，见 `experiments/blind/REPORT.md`。暴露出的问题：
- InnerCity1 停车时共模倾角漂移 1.7°；
- `b_gz` 被冻结，导致航向漂移；
- Boreas 静止判定失败；
- 起步首次 B2 跳变；
- B2 粗差。

**InnerCity1 停车漂移由两个环叠加而成**，逐项账本的闭合误差为 0.0009%：
- **环 1（协方差杠杆）**：停车时 `Q_Θ = 0`，`C_φω` 注入使杠杆 `reg = P_BD P_DD⁻¹` 从 −0.96 涨到 +24。LiDAR 项 `S_BD H_Dᵀ R⁻¹ r` 贡献了 101%。
- **环 2（写入系与匹配系不一致）**：`map_incremental` 按 `R_W` 写入，`h_share_model_ie` 按 `R(Θ)ᵀR_W` 匹配。停车时同一场景被反复写入，余弦 +0.989，形成正反馈。

## 2. 被排除的修法（`D3_DESIGN_COMPARE.md`、`D4_F4_DESIGN.md`）

| 开关 | 做法 | 结果 |
|---|---|---|
| `C2` | LiDAR 不更新世界倾角（`Π_0`，W = 0） | 停车干净；Highway1 的 100 m RPE 两次都超标 |
| `F1` | 按地图系写入 | 棘轮回归：Θ 涨到 18°，Highway1 Z 389 m |
| `F2` | B 零空间约束更新 `K = Π_B⊥ K_uncon` | 差模被强制 50/50 分配；Highway1 发散（倾角 14.5°，XY 87 m） |
| `F1F2` | F1 + F2 | 同上，不可用 |
| `F4a` | 写入混合转移 `Θ⁺ = (1−α)Θ`，保留 `Q_Θ` | 环 2 消除；环 1 残留 0.03–0.16°，`reg` 仍到 +24.9 |
| `F4b` | F4a 再删除 `Q_Θ` | 行驶中 W > 1，棘轮回归（Highway1 Z 207–211 m）。说明 `Q_Θ` 建模的是配准偏差 β，不能删 |

另有子图倾角克隆草案（`V4_SUBMAP_CLONE_DESIGN.md`）。Carbon 红队审核（`V4_CLONE_CARBON_REVIEW.md`）指出 4 处结构错误：
- 多锚点在子图边界处形成"百叶窗"台阶；
- `c(e)` 漏计零偏积分；
- 独立 `Q_s` 使等效噪声趋于 0；
- 边缘化不是真正的高斯边缘化。

该草案已搁置。"体素只在首次观测时写入"的方案被用户否决。

## 3. 框架对照：因子图同样漂移（`experiments/baselines-liosam/`）

6 轴开环 LIO-SAM（关闭回环，不使用设备姿态）的结果：

| 序列 | Z RMSE | 最大倾角漂移 |
|---|---|---|
| Highway1 | 93.4 m | 7.1° |
| Beltway1 | 6.6 m | 2.3° |
| InnerCity1 | 8.9 m | 3.2° |

与 FAST-LIO2 同一量级（Highway1 上 Z 393 m、倾角 17.5°）。结论：只换估计框架不能消除倾角漂移，根子在地图和配准。

## 4. 地图管理方向（提议，待用户裁决）

用户判断：问题出在**地图管理框架**，不在滤波框架。需要一种显式考虑地图倾角的地图管理方法。需求清单与两版背对背设计见 [地图规范漂移设计 §7](../../docs/design/map-gauge-drift.md)。

- **Claude 版：倾角链地图**（`V4_CLAUDE_TILTCHAIN_DESIGN.md`），未实现。
  - 每个关键帧带一个 2 维倾角状态；
  - 沿链的随机游走 `q_Θ Δs` 建模配准偏差 β；
  - 重力观测 B2 作为绝对锚，做 RTS 平滑；
  - 前端删减到接近原版 FAST-LIO2。
- **Carbon 版：ATMM**（`V4C_ATMM_MAP_DESIGN.md`，开关 `ATMM`）。
  - **设计**：
    - 点级记录写入帧来源；
    - 在 IESKF 之外用一个**不含 LiDAR** 的 7 维陀螺+重力平滑器拉平历史地图；
    - 锚点从当前位置反向串成链；
    - 前端加 5 维速率条件先验。
  - **结果**：
    - InnerCity1 的 5 个停车段漂移降到 0.009–0.025°（IE-v2 为 0.07–1.72°）；
    - Highway1 的 100 m RPE 为 2.25 m（IE-v2 为 0.31–0.40 m）；
    - CountryRoad1 的 Z 为 5.0 m（IE-v2 为 1.2 m）；
    - Boreas skyway 的 Z 为 93 m、倾角 3.4°（IE-v2 为 14.5 m、1.4°）。
  - **结论**：**负结果**。该原型是在开发集上连续 4 次改结构得到的，不作为无偏证据。文档中"剔除 t≈200 s 后 RPE 为 0.26 m"的口径不予采纳。
- **Claude 的评审结论**：凡是把 LiDAR 排除在倾角估计之外的方案（C2、ATMM），都在 Highway1、Boreas 这类重力观测弱或被大量剔除的序列上失败。下一步建议先离线检验倾角链（不写 C++），再决定是否实现。ATMM 中的点级来源编码、匹配时的实时变形、反向锚点链属于基础设施，可以复用。

## 文件
- **IE-v3 诊断**：`DIAG_REPORT.md`、`IE_V3_DESIGN.md`
- **修法 D2–D4**：`D2_REPORT.md`、`D3_DESIGN_COMPARE.md`、`D4_F4_DESIGN.md`
- **子图克隆草案及其审核**：`V4_SUBMAP_CLONE_DESIGN.md`、`V4_CLONE_CARBON_REVIEW.md`
- **文献调研**：`V4_CLAUDE_SURVEY.md`、`V4_CARBON_SURVEY.md`
- **两版地图管理设计**：`V4_CLAUDE_TILTCHAIN_DESIGN.md`、`V4C_ATMM_MAP_DESIGN.md`
