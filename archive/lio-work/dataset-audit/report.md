# 24 篇论文的实验数据集交集核对

核对日期：2026-11-07。目的：为统一容器中的算法复现选择可复用的公共数据。

## 统计口径

只统计论文实验中实际评测的数据集；不统计相关工作、参考文献及代码加载器支持列表。下表按数据集名称统计论文篇数，每篇计一次。Newer College 合并原版与扩展版，Hilti 同时给出系列数和分年份数，合并数不能解释为使用相同序列。统计基于本次取得的 arXiv 全文版本，不自动代表最初会议版本。原始提取文本保存在本目录，保留完整上下文以便复核。

第 15 篇本次取得的 arXiv v1 中未找到实验章节或数据集结果表，不能据其引用文献推定实验数据；标为待确认，不纳入可覆盖论文数。其他行仅列本次确认的主要数据集，不保证穷尽所有补充实验。

## 重复出现的数据集

| 数据集 | 篇数 | 论文编号 |
| --- | ---: | --- |
| Newer College（合并版本） | 10 | 01 BIEVR-LIO、02 COIN-LIO、03 DLIO、10 LODESTAR、11 Vibration-aware LIO、12 CURL-SLAM、19 PIN-SLAM、20 SLICT、23 LIO-MARS、24 Hi-LOAM |
| Hilti（合并年份） | 7 | 04 GenZ-LIO、05 AdaLIO、10 LODESTAR、13 Voxel-SLAM、14 BALM2、19 PIN-SLAM、24 Hi-LOAM |
| Hilti 2021 | 5 | 04 GenZ-LIO、10 LODESTAR、14 BALM2、19 PIN-SLAM、24 Hi-LOAM |
| Hilti 2022 / Hilti-Oxford | 4 | 04 GenZ-LIO、05 AdaLIO、10 LODESTAR、13 Voxel-SLAM |
| Hilti 2023 | 2 | 13 Voxel-SLAM、24 Hi-LOAM |
| KITTI Odometry | 6 | 06 AKF-LIO、07 VoxelMap、19 PIN-SLAM、21 R-VoxelMap、22 C³P-VoxelMap、24 Hi-LOAM |
| NTU VIRAL | 5 | 04 GenZ-LIO、10 LODESTAR、14 BALM2、20 SLICT、21 R-VoxelMap |
| M2DGR | 4 | 08 LOG-LIO2、11 Vibration-aware LIO、18 Online Gravity Estimation、21 R-VoxelMap |
| MARS-LVIG | 3 | 01 BIEVR-LIO、06 AKF-LIO、13 Voxel-SLAM |
| ENWIDE | 3 | 01 BIEVR-LIO、02 COIN-LIO、04 GenZ-LIO |
| MulRan | 3 | 17 Wildcat、19 PIN-SLAM、24 Hi-LOAM |
| R3LIVE | 2 | 06 AKF-LIO、09 Eq-LIO |
| UTBM | 2 | 16 LMBAO、22 C³P-VoxelMap |
| UrbanLoco（含香港子集） | 2 | 14 BALM2、16 LMBAO |
| GEODE | 2 | 01 BIEVR-LIO、04 GenZ-LIO |
| M3DGR | 2 | 04 GenZ-LIO、21 R-VoxelMap |
| MCD | 2 | 18 Online Gravity Estimation、23 LIO-MARS |
| SubT-MRS | 2 | 04 GenZ-LIO、10 LODESTAR |

## 逐篇核对与来源

| 编号 | 论文及原文 | 实验数据集 | 核对位置 / 限制 |
| --- | --- | --- | --- |
| 01 | [BIEVR-LIO](https://arxiv.org/html/2604.14421) · [本地全文](01_2604.14421.txt) | Newer College（OS0-128 扩展版）；ENWIDE；GEODE；MARS-LVIG；GrandTour | IV-A，Tables II–VI |
| 02 | [COIN-LIO](https://arxiv.org/html/2310.01235) · [本地全文](02_2310.01235.txt) | Newer College（OS0-128 扩展版）；ENWIDE | IV-A–C，Tables I–II |
| 03 | [DLIO](https://arxiv.org/html/2203.03749) · [本地全文](03_2203.03749.txt) | Newer College；另有 UCLA 自采数据 | V，Table I：Short、Long、Quad、Dynamic、Park |
| 04 | [GenZ-LIO](https://arxiv.org/html/2603.16273) · [本地全文](04_2603.16273.txt) | SubT-MRS；SuperLoc；Hilti 2021；Hilti 2022；GEODE；M3DGR；NTU VIRAL；ENWIDE；Oxford Spires；另有 NarrowWide | 6-A-1 / 6-A-2；Newer College 仅用于解释 GT 生成方式，不计入评测 |
| 05 | [AdaLIO](https://arxiv.org/html/2304.12577) · [本地全文](05_2304.12577.txt) | Hilti-Oxford / Hilti 2022 | 4.1；Exp01–06 定量、Exp11 定性 |
| 06 | [AKF-LIO](https://arxiv.org/html/2503.06891) · [本地全文](06_2503.06891.txt) | MARS-LVIG；KITTI Odometry；R3LIVE | VI-A–C |
| 07 | [VoxelMap](https://arxiv.org/html/2109.07082) · [本地全文](07_2109.07082.txt) | KITTI；另有室内及室外自采数据 | IV，城市 KITTI、RealSense L515 室内、Livox Avia 室外 |
| 08 | [LOG-LIO2](https://arxiv.org/html/2405.01316) · [本地全文](08_2405.01316.txt) | M2DGR | VII-C，Table I |
| 09 | [Eq-LIO](https://arxiv.org/html/2409.06948) · [本地全文](09_2409.06948.txt) | LiLi-OM；R3LIVE；另有自采数据 | VI-A-1 / VI-A-2 |
| 10 | [LODESTAR](https://arxiv.org/html/2511.09142) · [本地全文](10_2511.09142.txt) | Hilti 2021；Hilti 2022；NTU VIRAL；Newer College；SubT-MRS | IV-A；NTU VIRAL 仅水平 OS1-16，Hilti 2021 用 Mid-70 |
| 11 | [Vibration-aware LIO](https://arxiv.org/html/2507.04311) · [本地全文](11_2507.04311.txt) | Newer College；M2DGR；Botanic Garden；另有自采振动数据 | IV-B：NCD 05/06，M2DGR street_03/08，Botanic Garden 1008-00/13 |
| 12 | [CURL-SLAM](https://arxiv.org/html/2506.21077) · [本地全文](12_2506.21077.txt) | Newer College（multi-cam / OS0-128）；FusionPortable | VI-A-1，Tables I–II |
| 13 | [Voxel-SLAM](https://arxiv.org/html/2410.08935) · [本地全文](13_2410.08935.txt) | Hilti 2022 / 2023；MARS-LVIG；UrbanNav；另有自采数据 | 实验设置、Table II / Appendix Table VIII；Hilti 引用 [49] Hilti-Oxford 与 [50] Hilti 2023 |
| 14 | [BALM2](https://arxiv.org/html/2209.08854) · [本地全文](14_2209.08854.txt) | Hilti 2021；NTU VIRAL；UrbanLoco | VI-B，Tables II–IV；含合成实验，BA 评测不能直接等同端到端 LIO |
| 15 | [Consistency-Improved LiDAR-Inertial BA](https://arxiv.org/html/2602.06380) · [本地全文](15_2602.06380.txt) | 待确认：本次取得的 v1 HTML 及 6 页 PDF 未找到实验章节或数据集结果表 | 不把参考文献里的 EU Long-term / UTBM 当作实验；15_pdf.txt 可复核 |
| 16 | [LMBAO](https://arxiv.org/html/2209.08810) · [本地全文](16_2209.08810.txt) | UTBM；UrbanLoco 香港子集（文中记为 ULHK）；另有自采校园数据 | VI-A，Table I；原文部分表头 Uluk / Ulhk 命名不一致 |
| 17 | [Wildcat](https://arxiv.org/html/2205.12595) · [本地全文](17_2205.12595.txt) | MulRan（DCC03）；另有 CSIRO DARPA SubT 与 QCAT 数据 | VI-A–D；CSIRO SubT 不与其他论文的 SubT-MRS 合并 |
| 18 | [Online Gravity Estimation](https://arxiv.org/html/2609.13675) · [本地全文](18_2609.13675.txt) | MCD；TIERS；M2DGR；另有 TUHH 手持测试 | III-B；FAST-LIO2 名义实验 12 条序列，LIO-SAM 为另一个 4 序列补充实验 |
| 19 | [PIN-SLAM](https://arxiv.org/html/2401.09101) · [本地全文](19_2401.09101.txt) | KITTI；MulRan；Newer College（原版与扩展版）；Hilti 2021；Replica；另有 IPB-car | IV-A-1，Table I；Replica 为 RGB-D，不纳入 LIO 下载优先级 |
| 20 | [SLICT](https://arxiv.org/html/2211.03900) · [本地全文](20_2211.03900.txt) | NTU VIRAL；Newer College；另有自采数据 | IV-A–B；NTU VIRAL 合并水平与垂直两台雷达 |
| 21 | [R-VoxelMap](https://arxiv.org/html/2601.12377) · [本地全文](21_2601.12377.txt) | KITTI；M2DGR；M3DGR；NTU VIRAL；另有自采 AVIA | IV，Tables I–IV；M2DGR 与 M3DGR 是不同数据集 |
| 22 | [C³P-VoxelMap](https://arxiv.org/html/2406.01195) · [本地全文](22_2406.01195.txt) | KITTI；UTBM | VI-A，Tables II–III；KITTI 使用恒速先验，不是原始 IMU 融合实验 |
| 23 | [LIO-MARS](https://arxiv.org/html/2511.13985) · [本地全文](23_2511.13985.txt) | Newer College（原版与扩展版）；DRZ Living Lab；MCD | IV，Tables I–II，IV-A；区分内置 IMU 与外部 Alphasense IMU |
| 24 | [Hi-LOAM](https://arxiv.org/html/2604.01720) · [本地全文](24_2604.01720.txt) | KITTI；SemanticPOSS；Newer College；Hilti 2021；Hilti 2023；MulRan；Mai City | IV-A–C；Mai City 为合成数据 |

## 下载与比较建议

1. 主线优先 Newer College 的 OS0-128 扩展版、Hilti 2022 / Hilti-Oxford、NTU VIRAL。三者分别提供多篇论文重合的手持、建筑退化及飞行平台实验。覆盖篇数按数据集系列统计，不代表下载某三个序列就能复现所有表格。
2. 针对最初优先的 01 BIEVR-LIO、02 COIN-LIO、06 AKF-LIO、09 Eq-LIO、13 Voxel-SLAM，可用四类数据覆盖其各自已有论文证据：Newer College 扩展版（01/02）、MARS-LVIG（01/06/13）、R3LIVE（06/09）、Hilti 2022（13）。若只要求每篇至少一个数据集，前三类已经覆盖这五篇；Hilti 用于补足建筑场景。
3. 若需要让除待确认 15 外的每篇论文至少有一类“原文确实评测过”的公共数据，可考虑七类组合：Newer College、Hilti 2022、KITTI Odometry、M2DGR、R3LIVE、MulRan、UrbanLoco。这里 Newer College 还需同时选原版及扩展版序列；并不承诺所有算法都适配这七类，或覆盖每篇全部实验。UrbanLoco 用于 14/16，MulRan 用于 17，M2DGR 用于 08/18，R3LIVE 用于 09。这是基于本次映射的一个覆盖组合，不声称全局最小下载量。
4. KITTI Odometry 在六篇出现，但 21 / 22 明确说明该输入无 IMU，采用恒速运动先验。因此它适合补充纯 LiDAR / 地图算法比较，不能直接替代原始同步 IMU 的 LIO 基准。
5. 统一实验需冻结：数据发布版本、序列、雷达及 IMU topic、外参、逐点时间、是否去畸变、是否启用回环、轨迹坐标系、GT 参考点、对齐方式与 ATE/RPE 指标。SLICT 合并 NTU VIRAL 双雷达，LODESTAR 单雷达，原文数字不能直接视为同输入结果。
6. GT 要按数据集协议处理。AdaLIO 特别说明 Hilti-Oxford 提供的是高精度 marker 采样姿态，不是完整连续轨迹；不要假设每帧都有 GT。Eq-LIO 对 LiLi-OM / R3LIVE 使用首尾距离误差，不等价于有完整 GT 的 ATE。

## 当前范围

此次只做资料核对，没有下载数据集，没有修改容器、算法配置或统一启动入口。提取全文用于定位实验，不代表已验证下载链接、文件大小、传感器驱动适配或复现精度。
