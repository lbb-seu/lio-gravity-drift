#!/usr/bin/env python3
"""Read-only sampled ground and topic-filtered IMU diagnostics. No cloud output."""
import json, pathlib, hashlib
import numpy as np
import rosbag

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace'); OUT=ROOT/'work/bunker-diagnosis/ground-vibration'
STEMS=['20260719_230230_15','20260720_092125_104','20260720_151037']
def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def plane(p):
    if len(p)<100:return {'usable':False,'n_roi':len(p)}
    rng=np.random.default_rng(20261111); best=np.zeros(len(p),bool)
    # Predeclared gravity-like plane restriction excludes walls; it does not prove ground.
    for k in range(350):
        a,b,c=p[rng.choice(len(p),3,False)]; n=np.cross(b-a,c-a); norm=np.linalg.norm(n)
        if norm<1e-8:continue
        n=n/norm
        if abs(n[2])<.8:continue
        mask=abs((p-a)@n)<.06
        if mask.sum()>best.sum():best=mask
    if best.sum()<100:return {'usable':False,'n_roi':len(p),'support':int(best.sum())}
    for k in range(3):
        ctr=p[best].mean(0); _,_,v=np.linalg.svd(p[best]-ctr,full_matrices=False);n=v[-1];n*=1 if n[2]>0 else -1; d=-ctr@n;best=abs(p@n+d)<.06
    res=p[best]@n+d
    return {'usable':True,'n_roi':len(p),'support':int(best.sum()),'fraction':float(best.mean()),'normal_up':n.tolist(),'d_m':float(d),'origin_distance_m':float(abs(d)),'residual_rms_m':float(np.sqrt(np.mean(res**2))),'support_xyz_min':p[best].min(0).tolist(),'support_xyz_max':p[best].max(0).tolist()}
def xyz(m):
    fs={f.name:f.offset for f in m.fields};dt=np.dtype({'names':['x','y','z'],'formats':['<f4']*3,'offsets':[fs[k] for k in ['x','y','z']],'itemsize':m.point_step})
    a=np.ndarray((m.height,m.width),dtype=dt,buffer=m.data,strides=(m.row_step,m.point_step)).reshape(-1)
    p=np.column_stack([a[k] for k in ['x','y','z']]);return p[np.isfinite(p).all(1)]
def welch(x,fs,nperseg,axis=0):
    n=nperseg; win=np.hanning(n); specs=[]
    for start in range(0,len(x)-n+1,n//2):
        q=x[start:start+n];q=q-q.mean(0);sp=abs(np.fft.rfft(q*win[:,None],axis=0))**2/(fs*np.sum(win**2));sp[1:-1]*=2;specs.append(sp)
    return np.fft.rfftfreq(n,1/fs),np.mean(specs,axis=0)
def metrics(t,a,w):
    dt=np.diff(t); fs=1/np.median(dt); grid=np.arange(t[0],t[-1],1/fs)
    aa=np.array([np.interp(grid,t,a[:,j]) for j in range(3)]).T;ww=np.array([np.interp(grid,t,w[:,j]) for j in range(3)]).T
    freq=np.fft.rfftfreq(len(grid),1/fs); ha=np.fft.irfft(np.fft.rfft(aa,axis=0)*(freq>=10)[:,None],n=len(grid),axis=0); hw=np.fft.irfft(np.fft.rfft(ww,axis=0)*(freq>=10)[:,None],n=len(grid),axis=0)
    f,ps=welch(aa,fs=fs,nperseg=min(256,len(aa)),axis=0)
    _,pw=welch(ww,fs=fs,nperseg=min(256,len(ww)),axis=0)
    band=(f>=10)&(f<=fs/2)
    return {'n':len(t),'fs_hz':float(fs),'acc_mean':a.mean(0).tolist(),'gyro_mean':w.mean(0).tolist(),'acc_rms_raw':np.sqrt(np.mean(a*a,axis=0)).tolist(),'gyro_rms_raw':np.sqrt(np.mean(w*w,axis=0)).tolist(),'acc_std_raw':a.std(0).tolist(),'gyro_std_raw':w.std(0).tolist(),'acc_norm_std':float(np.linalg.norm(a,axis=1).std()),'gyro_norm_rms':float(np.sqrt(np.mean(np.sum(w*w,axis=1)))),'acc_highpass_10hz_std':ha.std(0).tolist(),'gyro_highpass_10hz_std':hw.std(0).tolist(),'acc_highpass_vector_rms':float(np.sqrt(np.mean(np.sum(ha*ha,axis=1)))),'gyro_highpass_vector_rms':float(np.sqrt(np.mean(np.sum(hw*hw,axis=1)))),'psd_frequency_hz':f.tolist(),'acc_psd':ps.tolist(),'gyro_psd':pw.tolist(),'acc_psd_10_nyquist_integral':np.trapz(ps[band],f[band],axis=0).tolist()}
result={'protocol':{'ground_frames_seconds_from_first_cloud':[0,1.4,2.8],'ground_roi':'finite xyz, horizontal radius 3..12 m, z -4..-0.7 m; all/front x>3/rear x<-3/left y>3/right y<-3. Uniform deterministic subsample max 6000 per ROI; 350 RANSAC, |nz|>.8, residual<.06m; SVD refine 3 times. No IMU normal used for fitting.','imu_window':'first IMU header <= t < first+3; long bag all IMU, fixed nonoverlap 10 s full windows','speed':'RTK adjacent position distance/dt, midpoint interpolated onto IMU; low speed <=0.5m/s, moving >=2m/s, others intermediate; labels via window median','filter':'resample within each window at median header dt; ideal FFT high-pass >=10Hz; PSD Welch symmetric Hann max256 samples, 50% overlap, constant detrend; interpret only <= Nyquist. Window periodic boundary leakage remains, particularly short windows.','units':'standard sensor_msgs/Imu contract m/s^2 and rad/s used, not independently metadata verified'},'bags':[]}
for bi,stem in enumerate(STEMS):
    path=pathlib.Path('/mnt/nvme/Bunker')/(stem+'.bag');st=path.stat();print('reading '+stem,flush=True)
    times=[];acc=[];gyro=[]; hashes=hashlib.sha256();clouds=[]
    with rosbag.Bag(str(path)) as bag:
        for _,m,r in bag.read_messages(topics=['/os_cloud_node/imu']):
            t=m.header.stamp.to_sec()
            if times and bi<2 and t>=times[0]+3:break
            times.append(t);acc.append([m.linear_acceleration.x,m.linear_acceleration.y,m.linear_acceleration.z]);gyro.append([m.angular_velocity.x,m.angular_velocity.y,m.angular_velocity.z])
        first=None;target=0
        for _,m,r in bag.read_messages(topics=['/os_cloud_node/points']):
            if first is None:first=m.header.stamp.to_sec()
            t=m.header.stamp.to_sec()-first
            if target>=3:break
            if t+1e-5<[0,1.4,2.8][target]:continue
            hashes.update(m.data);clouds.append((t,xyz(m)));target+=1
    t=np.array(times);a=np.array(acc);w=np.array(gyro);dt=np.diff(t);assert np.all(dt>0)
    initial=t<t[0]+3; init=metrics(t[initial],a[initial],w[initial]);up=a[initial].mean(0);up/=np.linalg.norm(up)
    entry={'bag':stem,'identity':{'bytes':st.st_size,'mtime_ns':st.st_mtime_ns,'sampled_cloud_data_sha256':hashes.hexdigest()},'imu_header_start':float(t[0]),'imu_header_end':float(t[-1]),'imu_count':len(t),'timing':{'dt_min_median_max_s':[float(dt.min()),float(np.median(dt)),float(dt.max())],'dt_std_s':float(dt.std()),'intervals_gt_15ms':int((dt>.015).sum()),'intervals_gt_20ms':int((dt>.020).sum())},'initial_3s':init,'acc_min':a.min(0).tolist(),'acc_max':a.max(0).tolist(),'gyro_min':w.min(0).tolist(),'gyro_max':w.max(0).tolist(),'extrema_counts_acc':[[int((a[:,j]==a[:,j].min()).sum()),int((a[:,j]==a[:,j].max()).sum())]for j in range(3)],'extrema_counts_gyro':[[int((w[:,j]==w[:,j].min()).sum()),int((w[:,j]==w[:,j].max()).sum())]for j in range(3)],'cloud_frames':[],'windows':[]}
    fig,axs=plt.subplots(3,3,figsize=(13,11))
    for fi,(off,p) in enumerate(clouds):
        rr=np.linalg.norm(p[:,:2],axis=1);base=(rr>=3)&(rr<=12)&(p[:,2]>=-4)&(p[:,2]<=-.7);rows={}
        for name,extra in [('all',np.ones(len(p),bool)),('front',p[:,0]>3),('rear',p[:,0]<-3),('left',p[:,1]>3),('right',p[:,1]<-3)]:
            q=p[base&extra];q=q[::max(1,int(np.ceil(len(q)/6000)))]; fit=plane(q)
            if fit['usable']:
                n=np.array(fit['normal_up']); fit['imu_up_angle_deg']=float(np.degrees(np.arccos(np.clip(n@up,-1,1))));fit['direction_difference_xz_yz_deg']=(np.degrees(np.arctan2(n[:2],n[2]))-np.degrees(np.arctan2(up[:2],up[2]))).tolist()
            rows[name]=fit
        entry['cloud_frames'].append({'offset_from_first_cloud_s':off,'fits':rows})
        q=p[base][::max(1,int(base.sum()/7000))];f=rows['all']
        for ax,(u,v) in zip(axs[fi],[(0,1),(0,2),(1,2)]):
            ax.scatter(q[:,u],q[:,v],s=.3,c=q[:,2],cmap='viridis',vmin=-3,vmax=-1);ax.set(xlabel='xyz'[u]+' m',ylabel='xyz'[v]+' m',title=stem+' +%.2fs'%off);ax.grid();ax.set_aspect('equal',adjustable='datalim')
            if f['usable'] and v==2:
                n=np.array(f['normal_up']);xx=np.array([-12,12]);ax.plot(xx,(-f['d_m']-n[u]*xx)/n[2],color='red',lw=1)
    fig.tight_layout();fig.savefig(str(OUT/(stem+'-ground.png')),dpi=120);plt.close(fig)
    if bi==2:
        gt=np.loadtxt(ROOT/'results/bunker/ground_truth'/(stem+'-enu-positions.txt'));speed=np.linalg.norm(np.diff(gt[:,1:4],axis=0),axis=1)/np.diff(gt[:,0]);mid=(gt[1:,0]+gt[:-1,0])/2
        for off in range(0,int(t[-1]-t[0])-9,10):
            mask=(t>=t[0]+off)&(t<t[0]+off+10)
            if mask.sum()<100:continue
            met=metrics(t[mask],a[mask],w[mask]);v=float(np.median(np.interp(t[mask],mid,speed)));met.update(offset_s=off,median_rtk_speed_mps=v,motion_label='low' if v<=.5 else ('moving' if v>=2 else 'intermediate'))
            # Retain compact PSD only for initial/representative windows; scalars all windows.
            for k in ['psd_frequency_hz','acc_psd','gyro_psd']:met.pop(k)
            entry['windows'].append(met)
        vs=np.array([x['median_rtk_speed_mps']for x in entry['windows']]);amps=np.array([x['acc_highpass_vector_rms']for x in entry['windows']]);entry['speed_acc_hf_pearson']=float(np.corrcoef(vs,amps)[0,1]);entry['whole_imu_sample_hash']=hashlib.sha256(np.column_stack([t,a,w]).tobytes()).hexdigest()
        fig,axs=plt.subplots(2,1,figsize=(11,6));offs=[x['offset_s']for x in entry['windows']];axs[0].plot(offs,vs);axs[0].set_ylabel('RTK median speed m/s');axs[1].plot(offs,amps);axs[1].set_ylabel('acc >10Hz vector RMS m/s²');axs[1].set_xlabel('seconds since first IMU');fig.tight_layout();fig.savefig(str(OUT/'long-vibration.png'),dpi=130);plt.close(fig)
    result['bags'].append(entry);dump(OUT/'diagnostics.json',result)
    print(stem+' done',flush=True)
