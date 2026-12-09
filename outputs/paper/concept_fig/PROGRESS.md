# H-CONCEPT 进度记录

- **主机与路径**：`9950x`（容器 `lio-lab`，`/project`）
- **任务目标**：绘制讲清楚 IE-v2 核心思路的 16:9 横向三栏概念图及各栏单独大图（中英文各一套，PNG 300 dpi / PDF / SVG），并撰写讲解词与 30 秒电梯陈述。

## 完成记录
- [x] 阅读 `PRELOCK_IEV2.md`（改动 1–4、追加 A/B/C）、`IE_V2_DESIGN_FINAL31_carbon.md`、`outputs/paper/blind_tables/tables.md`、`outputs/paper/blind_figs/README.md` 与 `outputs/blind/zplot.py`，核对技术细节与实测数据。
- [x] 确认容器内无 CJK 字体，从 `9950x` 宿主机复制 `NotoSansCJK-{Regular,Bold}.ttc` 至 `outputs/paper/concept_fig/fonts/`，配合 `fonts.conf` 与 matplotlib `cairo` 后端完成 300 dpi PNG / PDF / SVG 渲染验证。
- [x] 编写生成脚本 `scripts/paper/concept_fig.py`：
  - (a) 地图规范棘轮形成示意图 + 4 步因果环 + Highway1 误差随距离增长趋势小图；
  - (b) 双系分工（车–地图 vs 车–重力 $R_W$）+ $\Theta$ 桥梁 + 子空间解耦 + 零偏/地球自转加锁阻断 LiDAR 流程图；
  - (c) 按 `outputs/blind/zplot.py` 同口径对齐并绘制 `Highway1` `rep1` 真实高程曲线（GT、C0、noTheta、IE-v2），附 7 条盲测序列高程比值与倾角降幅汇总。
- [x] 导出中英文 16:9 总图与三栏独立大图共 8 组 × 3 格式（24 个图文件），逐张检查 PNG 排版并修正了 (b) 栏箭头穿框与 (c) 栏底部汇总文字溢出问题，再次目检确认无重叠、无出框。
- [x] 编写 `outputs/paper/concept_fig/README.md`（含逐栏照念讲解词、30 秒电梯陈述及与原始材料的口径核对说明）。
