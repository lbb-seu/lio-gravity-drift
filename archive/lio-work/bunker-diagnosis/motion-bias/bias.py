exec((__import__('pathlib').Path(__file__).parent/'analyze.py').read_text().split('gt=read')[0])
res={};fig,axs=plt.subplots(3,2,figsize=(13,11))
for row,alg in enumerate(['dlio','bievr-lio','fastlio2']):
 run=list(ROOT.glob('results/bunker/*-'+alg+'-20260720_151037'))[0]
 if alg!='fastlio2':
  p=run/(alg+'.log'); txt=p.read_text(); sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();t=[];aa=[];bb=[]
  for block in txt.split('\x1b[2J'):
   pat=r'Elapsed Time: ([\d.]+)' if alg=='dlio' else r'Elapsed: ([\d.]+)'
   time=re.search(pat,block)
   ap=r'Accel Bias\s+\[xyz\] :: ([^|\n]+)' if alg=='dlio' else r'Acc\. Bias \(x,y,z\) \[m/s2\]\s*: ([^|\n]+)'
   bp=r'Gyro Bias\s+\[xyz\] :: ([^|\n]+)' if alg=='dlio' else r'Gyro Bias \(x,y,z\) \[rad/s\]\s*: ([^|\n]+)'
   a=re.search(ap,block);b=re.search(bp,block)
   if time and a and b:t.append(float(time[1]));aa.append(list(map(float,a[1].split())));bb.append(list(map(float,b[1].split())))
  t=np.array(t);aa=np.array(aa);bb=np.array(bb)
 else:
  p=ROOT/'algorithms/fastlio2/src/FAST_LIO/Log/mat_pre.txt';a=read(p);assert a.shape[1]==25;t=a[:,0];bb=a[:,16:19];aa=a[:,19:22];g=a[:,22:25]
  traj=read(run/'trajectory.tum');# pre is prediction before scan update, compare to same ordered posterior (one row per scan).
  dp=a[:,4:7]-traj[:,1:4];assert len(a)==len(traj);assert np.percentile(np.linalg.norm(dp,axis=1),95)<.3
  gtilt=np.degrees(np.arctan2(np.linalg.norm(g[:,:2],axis=1),-g[:,2]));res['FAST_log_identity']={'rows':len(a),'elapsed_first_last_s':[float(t[0]),float(t[-1])],'predicted_vs_posterior_position_norm_m':stats(np.linalg.norm(dp,axis=1)),'mtime_ns':p.stat().st_mtime_ns,'interpretation':'source unconditional pre-update state stream, not posterior; exact row count + endpoint/time + close predicted positions establish run correspondence','gravity_xyz_mps2':stats(g),'gravity_down_axis_tilt_deg':stats(gtilt),'gravity_norm_mps2':stats(np.linalg.norm(g,axis=1))}
  ff,ax=plt.subplots();ax.plot(t,gtilt);ax.set(xlabel='elapsed [s]',ylabel='FAST pre-state gravity vs -Z angle [deg]');ax.grid();ff.savefig(OUT/'fast-gravity.png',dpi=140);plt.close(ff)
 res[alg]={'time_first_last_s':[float(t[0]),float(t[-1])],'accelerometer_bias_mps2':stats(aa),'gyro_bias_radps':stats(bb),'accel_norm_mps2':stats(np.linalg.norm(aa,axis=1)),'gyro_norm_radps':stats(np.linalg.norm(bb,axis=1))}
 np.savetxt(OUT/(alg+'-bias.csv'),np.c_[t,aa,bb],delimiter=',',header='elapsed_s,ba_x_mps2,ba_y_mps2,ba_z_mps2,bg_x_radps,bg_y_radps,bg_z_radps')
 for j,ar in enumerate([aa,bb]):
  for k in range(3):axs[row,j].plot(t,ar[:,k],label='xyz'[k])
  axs[row,j].set_title(alg+(' accel bias [m/s²]' if j==0 else ' gyro bias [rad/s]'));axs[row,j].set_xlabel('dashboard / pre-state elapsed [s]');axs[row,j].legend();axs[row,j].grid()
fig.tight_layout();fig.savefig(OUT/'bias.png',dpi=140);plt.close(fig)
(OUT/'bias.json').write_text(json.dumps({'results':res,'sources_sha256':sources},indent=2))
