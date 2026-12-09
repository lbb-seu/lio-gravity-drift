# IE-v2 核心思路概念图（concept_fig）

- **主机与路径**：`9950x`（容器 `lio-lab`，`/project`）
- **生成脚本**：`scripts/paper/concept_fig.py`
- **字体来源**：容器内置无 CJK 字体，已从 `9950x` 宿主机 `/usr/share/fonts/opentype/noto/` 复制 `NotoSansCJK-Regular.ttc` 与 `NotoSansCJK-Bold.ttc` 至 `outputs/paper/concept_fig/fonts/`，配合 `fonts.conf` 与 matplotlib `cairo` 后端渲染 300 dpi PNG、PDF 与 SVG。
- **数据来源**：`outputs/blind/Highway1/{C0,IEV2_noTheta,IEV2}/rep1/trajectory.tum`（按 `outputs/blind/zplot.py` 同口径做 4 自由度对齐）、`outputs/paper/blind_tables/tables.md`。

---

## 1. 分栏讲解词（可直接照着念）

### (a) 问题：地图规范棘轮怎么形成
> 传统 LIO 把“地图系”和“世界重力系”当成同一个系，但 LiDAR 只看得见车相对地图的姿态，看不出地图相对重力歪了多少。只要地图被小误差带歪一点，LiDAR 就会把车姿往歪地图上拉，滤波器的重力方向随之被拖偏，接着新建的地图又继承这个偏差——误差只进不退，像棘轮一样越滚越大。在 12 km 的 Highway1 上，原版 FAST-LIO2 倾角一路漂到 17.5°，高程误差最大接近 585 米。

### (b) 方法：两个系 + Θ 分工
> 我们的核心思路是把“地图倾角”单独拎出来，用 2 自由度的 **Θ** 桥接地图系 M 和重力定义的世界系 W：LiDAR 只负责车相对地图的姿态，车相对重力的姿态 **R_W** 则由 IMU 和重力观测（比力减去 LIO 运动加速度）守住，由 Θ 吸收地图倾斜、切断棘轮。同时加两道保护：把陀螺零偏和地球自转状态锁起来不让 LiDAR 改，并在 LiDAR 更新时做子空间解耦，不让倾角和航向、位置互相串扰。使用时只需显式输入纬度建模地球自转，并让系统起步静止几秒或给出预标定零偏。

### (c) 效果：真实数据验证止漂
> 看右下角 Highway1 12 km 的真实高程曲线：原版（红线）RMSE 高达 395 米，而我们的方法（蓝线）只有 2.5 米，几乎贴着黑虚线真值走；一旦去掉 Θ（橙色虚线 noTheta），误差立刻退回 306 米，直接证明 Θ 是止漂的关键。在 Odyssey 和 Boreas 共 7 条盲测序列上，高程误差降到了原版的 0.007 到 0.22 倍，倾角漂移大幅降低 70%–98%。

---

## 2. 30 秒电梯陈述（Elevator Pitch）

> 传统激光惯导（如 FAST-LIO2）跑长距离高程会越漂越歪，根本原因是“地图规范棘轮”：LiDAR 只能把车配准到地图上，地图一歪就拉偏重力，重力一偏又建出更歪的地图，12 公里公路高程能漂将近 400 米。我们不再强迫地图和重力共用一个坐标系，而是显式引入一个 2 自由度的“地图倾角”状态 Θ——让 LiDAR 只管车相对地图，让 IMU 和重力观测守住车相对重力的姿态 R_W，再把陀螺零偏与地球自转保护起来不被 LiDAR 篡改。这样棘轮被彻底切断，7 条盲测序列上高程误差降到原版的 0.007 到 0.22 倍，代表公路从 395 米降到了 2.5 米。

---

## 3. 输出文件清单

| 文件名 | 用途 | 格式 |
| --- | --- | --- |
| `concept_overview_zh.*` / `concept_overview_en.*` | 16:9 横向三栏总图（适合放入 PPT 总览页） | PNG (300 dpi), PDF, SVG |
| `panel_a_problem_zh.*` / `panel_a_problem_en.*` | 分栏 (a) 单独大图：棘轮形成机制 | PNG (300 dpi), PDF, SVG |
| `panel_b_method_zh.*` / `panel_b_method_en.*` | 分栏 (b) 单独大图：双系分工 + Θ + 保护机制 | PNG (300 dpi), PDF, SVG |
| `panel_c_results_zh.*` / `panel_c_results_en.*` | 分栏 (c) 单独大图：Highway1 真实高程曲线与 7 序列汇总 | PNG (300 dpi), PDF, SVG |

---

## 4. 与材料核对的细节说明

1. **数据集数量口径**：`configs/blind/matrix.yaml` 中配置了 3 个数据集条目（`odyssey`、`boreas`、`newer_college`），但 `outputs/paper/blind_tables/tables.md` 汇总的 7 条已评测盲测序列全部来自 **Odyssey（5 条）** 和 **Boreas（2 条）**，因此图中标注为 `7 条盲测序列（Odyssey & Boreas）`。留出序列 `HighwayTunnel2` 与 `boreas-2024-12-04-14-28` 未触碰。
2. **Highway1 代表值口径**：图 (c) 曲线按 `outputs/blind/zplot.py` 口径取 `rep1` 全程 4-DoF 对齐（`C0` Z-RMSE `395.2 m`，`max |Δz| = 585.3 m`；`IEV2_noTheta` `305.8 m`；`IEV2` `2.54 m`）。`tables.md` 中 3 次重复 `t >= 5 s` 均值为 `C0` `394.8 m`、`IEV2_noTheta` `304.5 m`、`IEV2` `2.60 m`。
3. **倾角漂移降幅口径**：`tables.md` 中 6 条具备合格外参的序列里，5 条静态/温启动序列的最大倾角漂移降低了 `71.7%–97.8%`（`0.022×`–`0.283× C0`）；动态起步的 `InnerCity1` 因 `t0` 对齐含约 `2.0°` 初始偏移，`t0` 全程口径降幅为 `56.6%`（`0.434× C0`），但 `t = 5 s` 时倾角已收敛至 `< 0.15°`。
4. **零偏保护与子空间解耦实现细节**：按 `PRELOCK_IEV2.md`（FINAL3.1 §2.1 与追加 B/C），点面更新的 $\Pi_0$ 保护块包含全部 3 维陀螺零偏 $b_g$ 与 2 维世界水平地球自转 $w_{E,xy}$（其中水平零偏与 $w_{E,xy}$ 直接耦合入倾角通道），且倾角/航向子空间投影在当前 $\hat\Theta$ 处线性化，帧内迭代通过规范平移保持 $H_j T_j B(\hat\Theta^-) = 0$。概念图中为保持直觉清晰仅保留 $\Theta$ 与 $R_W$ 两个符号。

---

## 5. 复现命令

```bash
docker exec -i lio-lab bash -lc 'cd /project && python3 scripts/paper/concept_fig.py'
```
