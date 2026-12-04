# Rebuild refsys/lidar_poses_ref.txt via odyssey-devkit logic (interpolate navsatfix + slerp refsys orientation, normalized to first pose).
import numpy as np, os, sys, pathlib
D=pathlib.Path('/mnt/sata/datasets/odyssey')
def q2R(q):
    x,y,z,w=(q/np.linalg.norm(q,axis=-1,keepdims=True)).T
    return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],-1),np.stack([2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],-1),np.stack([2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],-1)],-2)
def slerp(t0,q,t):
    i=np.clip(np.searchsorted(t0,t)-1,0,len(t0)-2); a=((t-t0[i])/(t0[i+1]-t0[i]))[:,None]; a=np.clip(a,0,1)
    q0=q[i].copy(); q1=q[i+1].copy(); d=(q0*q1).sum(1); q1[d<0]*=-1; d=np.abs(d)[:,None]
    th=np.arccos(np.clip(d,-1,1)); s=np.sin(th); small=s[:,0]<1e-8
    w0=np.where(small[:,None],1-a,np.sin((1-a)*th)/np.where(s==0,1,s)); w1=np.where(small[:,None],a,np.sin(a*th)/np.where(s==0,1,s))
    r=w0*q0+w1*q1; return r/np.linalg.norm(r,axis=1,keepdims=True)
def build(seq):
    S=D/seq; lt=np.loadtxt(S/'metadata/lidar_timestamps.txt',dtype=np.int64).astype(np.float64)
    nav=np.loadtxt(S/'refsys/navsatfix.txt'); imu=np.loadtxt(S/'refsys/imu.txt')
    with open(S/'refsys/navsatfix.txt') as f: nt=np.array([int(l.split()[0]) for l in f if l.strip()],dtype=np.float64)
    with open(S/'refsys/imu.txt') as f: it=np.array([int(l.split()[0]) for l in f if l.strip()],dtype=np.float64)
    lla=np.stack([np.interp(lt,nt,nav[:,k]) for k in (1,2,3)],1)
    er=6378137.0; sc=np.cos(lla[0,0]*np.pi/180)
    P=np.stack([sc*lla[:,1]*np.pi*er/180, sc*er*np.log(np.tan((90+lla[:,0])*np.pi/360)), lla[:,2]],1); P-=P[0]
    R=q2R(slerp(it,imu[:,1:5],np.clip(lt,it.min(),it.max())))
    R0=R[0]; P=(R0.T@P.T).T; R=np.einsum('ij,njk->nik',R0.T,R)
    return np.concatenate([R,P[:,:,None]],2)
seq=sys.argv[1]; T=build(seq)
if len(sys.argv)>2 and sys.argv[2]=='write':
    out_dir=pathlib.Path(sys.argv[3] if len(sys.argv)>3 else os.environ.get("ODYSSEY_GT_FALLBACK_DIR", "/workspace/work/paper-odyssey/gt_reconstructed"))
    out=out_dir/f"{seq}_lidar_poses_ref.txt"; assert not out.exists(); np.savetxt(out,T.reshape(len(T),12),fmt='%.18e'); print('wrote',out,len(T))
else:
    ref=np.loadtxt(D/seq/'refsys/lidar_poses_ref.txt').reshape(-1,3,4)
    dp=np.linalg.norm(T[:,:,3]-ref[:,:,3],axis=1)
    dR=np.degrees(np.arccos(np.clip((np.einsum('nij,nij->n',T[:,:,:3],ref[:,:,:3])-1)/2,-1,1)))
    print(seq,'n',len(T),len(ref),'pos diff max/mean m',dp.max().round(4),dp.mean().round(4),'rot diff max deg',dR.max().round(5))
