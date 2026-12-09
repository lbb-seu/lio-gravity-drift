from pathlib import Path
ids='2604.14421 2310.01235 2203.03749 2603.16273 2304.12577 2503.06891 2109.07082 2405.01316 2409.06948 2511.09142 2507.04311 2506.21077 2410.08935 2209.08854 2602.06380 2209.08810 2205.12595 2609.13675 2401.09101 2211.03900 2601.12377 2406.01195 2511.13985 2604.01720'.split()
names=['BIEVR-LIO','COIN-LIO','DLIO','GenZ-LIO','AdaLIO','AKF-LIO','VoxelMap','LOG-LIO2','Eq-LIO','LODESTAR','Vibration-aware LIO','CURL-SLAM','Voxel-SLAM','BALM2','Consistency-Improved LiDAR-Inertial BA','LMBAO','Wildcat','Online Gravity Estimation','PIN-SLAM','SLICT','R-VoxelMap','C³P-VoxelMap','LIO-MARS','Hi-LOAM']
rows=[
('Newer College（OS0-128 扩展版）；ENWIDE；GEODE；MARS-LVIG；GrandTour','IV-A，Tables II–VI'),
('Newer College（OS0-128 扩展版）；ENWIDE','IV-A–C，Tables I–II'),
('Newer College；另有 UCLA 自采数据','V，Table I：Short、Long、Quad、Dynamic、Park'),
('SubT-MRS；SuperLoc；Hilti 2021；Hilti 2022；GEODE；M3DGR；NTU VIRAL；ENWIDE；Oxford Spires；另有 NarrowWide','6-A-1 / 6-A-2；Newer College 仅用于解释 GT 生成方式，不计入评测'),
('Hilti-Oxford / Hilti 2022','4.1；Exp01–06 定量、Exp11 定性'),
('MARS-LVIG；KITTI Odometry；R3LIVE','VI-A–C'),
('KITTI；另有室内及室外自采数据','IV，城市 KITTI、RealSense L515 室内、Livox Avia 室外'),
('M2DGR','VII-C，Table I'),
('LiLi-OM；R3LIVE；另有自采数据','VI-A-1 / VI-A-2'),
('Hilti 2021；Hilti 2022；NTU VIRAL；Newer College；SubT-MRS','IV-A；NTU VIRAL 仅水平 OS1-16，Hilti 2021 用 Mid-70'),
('Newer College；M2DGR；Botanic Garden；另有自采振动数据','IV-B：NCD 05/06，M2DGR street_03/08，Botanic Garden 1008-00/13'),
('Newer College（multi-cam / OS0-128）；FusionPortable','VI-A-1，Tables I–II'),
('Hilti 2022 / 2023；MARS-LVIG；UrbanNav；另有自采数据','实验设置、Table II / Appendix Table VIII；Hilti 引用 [49] Hilti-Oxford 与 [50] Hilti 2023'),
('Hilti 2021；NTU VIRAL；UrbanLoco','VI-B，Tables II–IV；含合成实验，BA 评测不能直接等同端到端 LIO'),
('待确认：本次取得的 v1 HTML 及 6 页 PDF 未找到实验章节或数据集结果表','不把参考文献里的 EU Long-term / UTBM 当作实验；15_pdf.txt 可复核'),
('UTBM；UrbanLoco 香港子集（文中记为 ULHK）；另有自采校园数据','VI-A，Table I；原文部分表头 Uluk / Ulhk 命名不一致'),
('MulRan（DCC03）；另有 CSIRO DARPA SubT 与 QCAT 数据','VI-A–D；CSIRO SubT 不与其他论文的 SubT-MRS 合并'),
('MCD；TIERS；M2DGR；另有 TUHH 手持测试','III-B；FAST-LIO2 名义实验 12 条序列，LIO-SAM 为另一个 4 序列补充实验'),
('KITTI；MulRan；Newer College（原版与扩展版）；Hilti 2021；Replica；另有 IPB-car','IV-A-1，Table I；Replica 为 RGB-D，不纳入 LIO 下载优先级'),
('NTU VIRAL；Newer College；另有自采数据','IV-A–B；NTU VIRAL 合并水平与垂直两台雷达'),
('KITTI；M2DGR；M3DGR；NTU VIRAL；另有自采 AVIA','IV，Tables I–IV；M2DGR 与 M3DGR 是不同数据集'),
('KITTI；UTBM','VI-A，Tables II–III；KITTI 使用恒速先验，不是原始 IMU 融合实验'),
('Newer College（原版与扩展版）；DRZ Living Lab；MCD','IV，Tables I–II，IV-A；区分内置 IMU 与外部 Alphasense IMU'),
('KITTI；SemanticPOSS；Newer College；Hilti 2021；Hilti 2023；MulRan；Mai City','IV-A–C；Mai City 为合成数据')]
groups={
'Newer College（合并版本）':[1,2,3,10,11,12,19,20,23,24],
'Hilti（合并年份）':[4,5,10,13,14,19,24],
'Hilti 2021':[4,10,14,19,24],
'Hilti 2022 / Hilti-Oxford':[4,5,10,13],
'Hilti 2023':[13,24],
'KITTI Odometry':[6,7,19,21,22,24],
'NTU VIRAL':[4,10,14,20,21],
'M2DGR':[8,11,18,21],
'MARS-LVIG':[1,6,13],
'ENWIDE':[1,2,4],
'MulRan':[17,19,24],
'R3LIVE':[6,9],
'UTBM':[16,22],
'UrbanLoco（含香港子集）':[14,16],
'GEODE':[1,4],
'M3DGR':[4,21],
'MCD':[18,23],
'SubT-MRS':[4,10]}
out=['# 24 篇论文的实验数据集交集核对','', '核对日期：2026-11-07。目的：为统一容器中的算法复现选择可复用的公共数据。','',
'## 统计口径','',
'只统计论文实验中实际评测的数据集；不统计相关工作、参考文献及代码加载器支持列表。下表按数据集名称统计论文篇数，每篇计一次。Newer College 合并原版与扩展版，Hilti 同时给出系列数和分年份数，合并数不能解释为使用相同序列。统计基于本次取得的 arXiv 全文版本，不自动代表最初会议版本。原始提取文本保存在本目录，保留完整上下文以便复核。','',
'第 15 篇本次取得的 arXiv v1 中未找到实验章节或数据集结果表，不能据其引用文献推定实验数据；标为待确认，不纳入可覆盖论文数。其他行仅列本次确认的主要数据集，不保证穷尽所有补充实验。','',
'## 重复出现的数据集','', '| 数据集 | 篇数 | 论文编号 |','| --- | ---: | --- |']
for d,ns in groups.items():out.append(f'| {d} | {len(ns)} | '+ '、'.join(f'{n:02d} {names[n-1]}' for n in ns)+' |')
out+=['','## 逐篇核对与来源','', '| 编号 | 论文及原文 | 实验数据集 | 核对位置 / 限制 |','| --- | --- | --- | --- |']
for i,(id,name,(ds,evidence)) in enumerate(zip(ids,names,rows),1):out.append(f'| {i:02d} | [{name}](https://arxiv.org/html/{id}) · [本地全文]({i:02d}_{id}.txt) | {ds} | {evidence} |')
out+=['','## 下载与比较建议','',
'1. 主线优先 Newer College 的 OS0-128 扩展版、Hilti 2022 / Hilti-Oxford、NTU VIRAL。三者分别提供多篇论文重合的手持、建筑退化及飞行平台实验。覆盖篇数按数据集系列统计，不代表下载某三个序列就能复现所有表格。',
'2. 针对最初优先的 01 BIEVR-LIO、02 COIN-LIO、06 AKF-LIO、09 Eq-LIO、13 Voxel-SLAM，可用四类数据覆盖其各自已有论文证据：Newer College 扩展版（01/02）、MARS-LVIG（01/06/13）、R3LIVE（06/09）、Hilti 2022（13）。若只要求每篇至少一个数据集，前三类已经覆盖这五篇；Hilti 用于补足建筑场景。',
'3. 若需要让除待确认 15 外的每篇论文至少有一类“原文确实评测过”的公共数据，可考虑七类组合：Newer College、Hilti 2022、KITTI Odometry、M2DGR、R3LIVE、MulRan、UrbanLoco。这里 Newer College 还需同时选原版及扩展版序列；并不承诺所有算法都适配这七类，或覆盖每篇全部实验。UrbanLoco 用于 14/16，MulRan 用于 17，M2DGR 用于 08/18，R3LIVE 用于 09。这是基于本次映射的一个覆盖组合，不声称全局最小下载量。',
'4. KITTI Odometry 在六篇出现，但 21 / 22 明确说明该输入无 IMU，采用恒速运动先验。因此它适合补充纯 LiDAR / 地图算法比较，不能直接替代原始同步 IMU 的 LIO 基准。',
'5. 统一实验需冻结：数据发布版本、序列、雷达及 IMU topic、外参、逐点时间、是否去畸变、是否启用回环、轨迹坐标系、GT 参考点、对齐方式与 ATE/RPE 指标。SLICT 合并 NTU VIRAL 双雷达，LODESTAR 单雷达，原文数字不能直接视为同输入结果。',
'6. GT 要按数据集协议处理。AdaLIO 特别说明 Hilti-Oxford 提供的是高精度 marker 采样姿态，不是完整连续轨迹；不要假设每帧都有 GT。Eq-LIO 对 LiLi-OM / R3LIVE 使用首尾距离误差，不等价于有完整 GT 的 ATE。','',
'## 当前范围','',
'此次只做资料核对，没有下载数据集，没有修改容器、算法配置或统一启动入口。提取全文用于定位实验，不代表已验证下载链接、文件大小、传感器驱动适配或复现精度。']
Path('work/dataset-audit/report.md').write_text('\n'.join(out)+'\n')
# Check the stated seven-family coverage.
chosen=['Newer College（合并版本）','Hilti 2022 / Hilti-Oxford','KITTI Odometry','M2DGR','R3LIVE','MulRan','UrbanLoco（含香港子集）']
covered=set().union(*(groups[x] for x in chosen))
print('Seven-family coverage:',len(covered),'papers; missing:',sorted(set(range(1,25))-covered))
print('Report written: work/dataset-audit/report.md')
