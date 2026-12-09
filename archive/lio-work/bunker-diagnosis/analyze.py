"""Read-only diagnosis of existing long-run artifacts; writes only beside this script."""
import json, math, pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[2]; OUT=pathlib.Path(__file__).resolve().parent
GT=np.loadtxt(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt')
assert GT.shape[1]==4 and np.isfinite(GT).all()
def length(p): return float(np.linalg.norm(np.diff(p,axis=0),axis=1).sum())
def fit(x,y):
    slope,intercept=np.polyfit(x,y,1); pred=slope*x+intercept
    return dict(slope_m_per_km=float(slope*1000),intercept_m=float(intercept),r2=float(1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2)))
summaries=[('bunker',json.loads((ROOT/'results/bunker/RTK-SUMMARY.json').read_text())),('kiss-icp',json.loads((ROOT/'results/kiss-icp/RTK-SUMMARY.json').read_text()))]
rows=[]; curves=[]
for family,summary in summaries:
 for run in summary['runs']:
    if '20260720_151037' not in run['bag']: continue
    folder=ROOT/'results'/family/run['run_id']; t=np.loadtxt(folder/'trajectory.tum')
    assert t.shape[1]==8 and np.isfinite(t).all()
    a=np.loadtxt(folder/('rtk-aligned-positions.txt' if family=='bunker' else 'aligned-positions.txt'))
    if family=='bunker': gt=a[:,2:5]; se3=a[:,5:8]; yaw=a[:,8:11]; stamps=a[:,1]; R=np.array(run['se3_rigid_position_alignment']['rotation']); expected=run['se3_rigid_position_alignment']['ate_rmse_m']
    else: gt=a[:,1:4]; se3=a[:,4:7]; yaw=a[:,7:10]; stamps=a[:,0]; R=np.array(run['se3_rotation']); expected=run['ate_rmse_m']
    assert gt.shape==se3.shape==yaw.shape and np.isfinite(a).all()
    # Use full cached RTK polyline within matched endpoints, rather than chords across missing associations.
    idx=np.abs(GT[:,0,None]-stamps[None,:]).argmin(axis=0)
    assert np.max(np.abs(GT[idx,0]-stamps))<.051 and np.all(np.diff(idx)>0)
    cumulative=np.r_[0,np.cumsum(np.linalg.norm(np.diff(GT[:,1:4],axis=0),axis=1))]
    s=cumulative[idx]-cumulative[idx[0]]; z=yaw[:,2]-gt[:,2]; zs=se3[:,2]-gt[:,2]
    f=fit(s,z); segments=[]
    for k in range(4):
      mask=(s>=k*s[-1]/4)&(s<=(k+1)*s[-1]/4) if k==3 else (s>=k*s[-1]/4)&(s<(k+1)*s[-1]/4)
      segments.append(fit(s[mask],z[mask])['slope_m_per_km'])
    rmse=np.sqrt(np.mean((se3-gt)**2,axis=0)); assert np.isclose(np.linalg.norm(rmse),expected,atol=1e-6)
    dz=float(t[-1,3]-t[0,3]); plen=length(t[:,1:4]); gdz=float(gt[-1,2]-gt[0,2])
    r=dict(algorithm=run['algorithm'],run_id=run['run_id'],raw_path_m=plen,raw_z_start_m=float(t[0,3]),raw_z_end_m=float(t[-1,3]),raw_dz_m=dz,matched_rtk_path_m=float(s[-1]),matched_rtk_dz_m=gdz,equivalent_asin_raw_dz_over_raw_path_deg=math.degrees(math.asin(dz/plen)),equivalent_asin_excess_dz_over_rtk_path_deg=math.degrees(math.asin((dz-gdz)/s[-1])),yaw_z_fit=f,quarter_slopes_m_per_km=segments,yaw_z_rmse_m=float(np.sqrt(np.mean(z*z))),se3_xyz_rmse_m=rmse.tolist(),se3_ate_rmse_m=expected,alignment_zyx_roll_deg=math.degrees(math.atan2(R[2,1],R[2,2])),alignment_zyx_pitch_deg=math.degrees(math.asin(-R[2,0])),alignment_z_axis_tilt_deg=math.degrees(math.acos(R[2,2])),matched_count=len(a))
    rows.append(r); curves.append((run['algorithm'],s/1000,z,zs,f))
jsondata=dict(gt_full_path_m=length(GT[:,1:4]),gt_full_dz_m=float(GT[-1,3]-GT[0,3]),runs=rows)
(OUT/'diagnosis.json').write_text(json.dumps(jsondata,ensure_ascii=False,indent=2)+'\n')
# Standalone SVG: four rows, yaw+translation and full SE3 side by side, same vertical range per row.
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="1260" viewBox="0 0 1280 1260"><rect width="1280" height="1260" fill="white"/><g font-family="sans-serif" fill="#222"><text x="35" y="30" font-size="22">Bunker long run: signed Z residual versus RTK distance</text><text x="35" y="55" font-size="14">Diagnostic only: KISS starts in LiDAR frame; LIO initialization frames differ. No algorithm ranking.</text>']
colors=['#1565c0','#d04b24','#6a469a','#24834d']
for j,(name,x,z,zs,f) in enumerate(curves):
 y0=100+j*275; fitends=f['intercept_m']+f['slope_m_per_km']*np.array([x[0],x[-1]]); low=min(z.min(),zs.min(),fitends.min()); high=max(z.max(),zs.max(),fitends.max()); pad=(high-low)*.06; low-=pad; high+=pad
 for col,(yy,title) in enumerate([(z,'Yaw + XYZ translation'),(zs,'Full SE3')]):
    left=85+col*625; top=y0+30; w=520; h=180
    def xp(v): return left+v/8.1*w
    def yp(v): return top+h-(v-low)/(high-low)*h
    svg.append(f'<text x="{left}" y="{y0}" font-size="17">{name} | {title}</text>')
    for val in np.linspace(low,high,5): svg.append(f'<path d="M {left} {yp(val):.2f} h {w}" stroke="#ddd"/><text x="{left-8}" y="{yp(val)+4:.2f}" text-anchor="end" font-size="11">{val:.0f}</text>')
    for val in range(9): svg.append(f'<text x="{xp(val):.2f}" y="{top+h+18}" text-anchor="middle" font-size="11">{val}</text>')
    indices=np.unique(np.r_[np.arange(0,len(x),max(1,len(x)//2200)),len(x)-1]).astype(int)
    points=' '.join(f'{xp(x[i]):.2f},{yp(yy[i]):.2f}' for i in indices)
    svg.append(f'<polyline points="{points}" fill="none" stroke="{colors[j]}" stroke-width="1.7"/>')
    if col==0:
      vals=f['intercept_m']+f['slope_m_per_km']*np.array([x[0],x[-1]])
      svg.append(f'<path d="M {xp(x[0]):.2f} {yp(vals[0]):.2f} L {xp(x[-1]):.2f} {yp(vals[1]):.2f}" stroke="#333" stroke-dasharray="6 4"/>')
      label=f"slope {f['slope_m_per_km']:.1f} m/km; R² {f['r2']:.3f}"
    else: label=f"Z RMSE {rows[j]['se3_xyz_rmse_m'][2]:.1f} m; 3D RMSE {rows[j]['se3_ate_rmse_m']:.1f} m"
    svg.append(f'<text x="{left}" y="{top+h+40}" font-size="13">{label}; distance (km), residual (m)</text>')
svg.append('</g></svg>'); (OUT/'z-residual-distance.svg').write_text('\n'.join(svg))
lines=['# Bunker 长包 Z 偏差只读诊断','', '输入：既有 RTK-SUMMARY、原 trajectory.tum 与 aligned-positions；无算法重跑、配置修改或外参扰动。长包为 20260720_151037。', '',f"完整 RTK 折线路程 {jsondata['gt_full_path_m']:.2f} m，首尾高度变化 {jsondata['gt_full_dz_m']:.2f} m；不是几十公里。RTK里程含原始位置抖动，本次未平滑。匹配区间里程以完整RTK折线累积、在匹配时刻采样，避免漏匹配造成捷径。",'', '|算法|原轨迹长 m|原 ΔZ m|匹配RTK长 m / ΔZ m|asin(原ΔZ/原长) °|asin((原ΔZ−GTΔZ)/GT长) °|','|---|---:|---:|---:|---:|---:|']
for r in rows: lines.append(f"|{r['algorithm']}|{r['raw_path_m']:.1f}|{r['raw_dz_m']:.1f}|{r['matched_rtk_path_m']:.1f} / {r['matched_rtk_dz_m']:.1f}|{r['equivalent_asin_raw_dz_over_raw_path_deg']:.2f}|{r['equivalent_asin_excess_dz_over_rtk_path_deg']:.2f}|")
lines+=['','两种 asin 均仅为等效累计倾斜指标，不是识别出的 pitch 或传感器外参。后者混用了整条估计 ΔZ 与匹配区间GT，首尾启动时间差很小但仍需保留这一限制。','', '|算法|yaw Z RMSE m|线性斜率 m/km|R²|四等里程段斜率 m/km|SE3 X/Y/Z RMSE m|SE3 3D RMSE m|对齐roll/pitch/轴倾斜 °|','|---|---:|---:|---:|---|---|---:|---|']
for r in rows:
 f=r['yaw_z_fit']; lines.append(f"|{r['algorithm']}|{r['yaw_z_rmse_m']:.1f}|{f['slope_m_per_km']:.1f}|{f['r2']:.3f}|"+', '.join(f'{v:.1f}' for v in r['quarter_slopes_m_per_km'])+'|'+'/'.join(f'{v:.1f}' for v in r['se3_xyz_rmse_m'])+f"|{r['se3_ate_rmse_m']:.1f}|{r['alignment_zyx_roll_deg']:.1f}/{r['alignment_zyx_pitch_deg']:.1f}/{r['alignment_z_axis_tilt_deg']:.1f}|")
lines+=['','结论：三LIO的Z误差对里程总体高度线性相关，但四段斜率不恒定，不能仅凭高R²认定单一固定倾斜，更不能认定外参。纯固定全局坐标旋转应可由SE3吸收；现有最优SE3后仍有数百/上百米残差，否定“只需一个固定刚体旋转即可解释全部误差”。错误传感器外参可能通过估计过程造成轨迹形变，并不等价于全局旋转，因此此结果也不能排除外参错误。','', '对齐旋转为全轨迹位置最小二乘拟合，表中roll/pitch用ZYX欧拉分解，轴倾斜为 acos(Rzz)；它们反映拟合所需旋转，不是传感器外参，也没有姿态GT支持。拟合和评测用了同一批点，不是留出验证。','', 'KISS未经重力对齐，以初始LiDAR坐标为起点；其yaw-only Z与LIO重力初始化坐标并非严格同口径。图仅用于诊断，不作排名。各算法匹配子集与初始化时间略不同。未知RTK杆臂、时间偏移、标定均未补偿。RTK坡度不是body pitch，本次不从位置差分构造姿态真值。','', '图：`z-residual-distance.svg`，左列同yaw+XYZ平移口径，右列既有SE3口径；每行左右共用纵轴范围。虚线为对全部匹配点的普通最小二乘直线，分段边界为该算法匹配RTK里程四等分。','', '复核：检查所有数值有限、数组维度、匹配时间容差及顺序；由SE3分轴RMSE合成的3D RMSE与既有SUMMARY一致（绝对误差<1e-6 m）。未读取bag或重跑估计。']
(OUT/'REPORT.md').write_text('\n'.join(lines)+'\n'); print('\n'.join(lines))
