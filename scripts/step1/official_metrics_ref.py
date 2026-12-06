# Official-style metrics (Odyssey Table 3): APE (no alignment, both start at identity, translation RMSE),
# RPE over 100 m (consecutive segments, translation RMSE), KITTI avg translational error % over 100..800 m.
import argparse, hashlib, json, pathlib
from typing import Optional, Tuple
import numpy as np

D=pathlib.Path('/mnt/sata/datasets/odyssey'); WK=pathlib.Path('/workspace/work')
DEFAULT_GT_CAL_PATH=pathlib.Path(__file__).resolve().parents[2]/'configs/eval/odyssey_gt_cal.json'

def load_gt_cal(gt_cal: str='odyssey', cal_path: Optional[pathlib.Path]=None, seq: Optional[str]=None) -> Tuple[Optional[np.ndarray], Optional[str]]:
    if gt_cal=='none':
        return None, None
    if gt_cal!='odyssey':
        raise ValueError(f"Unsupported gt_cal mode: {gt_cal!r}")
    if not seq:
        raise ValueError("gt_cal='odyssey' requires seq to be specified (no fallback)")
    path=DEFAULT_GT_CAL_PATH if cal_path is None else pathlib.Path(cal_path)
    raw=path.read_bytes()
    sha256=hashlib.sha256(raw).hexdigest()
    cfg=json.loads(raw.decode('utf-8'))
    per_seq=cfg.get('per_seq')
    if not isinstance(per_seq, dict) or seq not in per_seq:
        raise KeyError(f"Sequence {seq!r} not found in per_seq of {path} (no fallback)")
    entry=per_seq[seq]
    if entry.get('qualified') is not True:
        raise ValueError(f"Sequence {seq!r} is not qualified in {path}")
    dR=np.array(entry['dR_cal'],dtype=np.float64)
    if dR.shape!=(3,3):
        raise ValueError(f"Invalid dR_cal shape {dR.shape} for seq {seq!r} in {path}")
    return dR, sha256

def q2R(q):
    x,y,z,w=q/np.linalg.norm(q)
    return np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]])

def load(seq,f,gt_cal='odyssey'):
    lt=np.loadtxt(D/seq/'metadata/lidar_timestamps.txt',dtype=np.int64)*1e-9
    gf=D/seq/'refsys/lidar_poses_ref.txt'
    if not gf.exists(): gf=WK/'paper-odyssey/gt_reconstructed'/f'{seq}_lidar_poses_ref.txt'
    P=np.loadtxt(gf).reshape(-1,3,4); n=min(len(lt),len(P)); lt=lt[:n]; P=P[:n]
    T=np.loadtxt(f)
    if T.ndim==1: T=T[None,:]
    idx=np.clip(np.searchsorted(lt,T[:,0]),1,n-1); idx=np.where(np.abs(lt[idx-1]-T[:,0])<np.abs(lt[idx]-T[:,0]),idx-1,idx)
    ok=np.abs(lt[idx]-T[:,0])<0.02; T=T[ok]; idx=idx[ok]
    def H(R,p): M=np.eye(4); M[:3,:3]=R; M[:3,3]=p; return M
    dR_cal,_=load_gt_cal(gt_cal, seq=seq)
    if dR_cal is not None:
        E=np.array([H(q2R(t[4:8])@dR_cal,t[1:4]) for t in T])
    else:
        E=np.array([H(q2R(t[4:8]),t[1:4]) for t in T])
    G=np.array([H(P[i,:,:3],P[i,:,3]) for i in idx])
    E=np.linalg.inv(E[0])@E; G=np.linalg.inv(G[0])@G   # both start at identity
    return E,G

def ape(E,G): return np.sqrt((np.linalg.norm(E[:,:3,3]-G[:,:3,3],axis=1)**2).mean())
def dist(G):
    d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(G[:,:3,3],axis=0),axis=1))]; return d
def rpe(E,G,delta=100.0):
    d=dist(G); i=0; errs=[]
    while True:
        j=np.searchsorted(d,d[i]+delta)
        if j>=len(d): break
        dE=np.linalg.inv(E[i])@E[j]; dG=np.linalg.inv(G[i])@G[j]
        errs.append(np.linalg.norm((np.linalg.inv(dG)@dE)[:3,3])); i=j
    return np.sqrt(np.mean(np.square(errs)))
def kitti(E,G):
    d=dist(G); errs=[]
    for i in range(0,len(d),10):
        for L in range(100,801,100):
            j=np.searchsorted(d,d[i]+L)
            if j>=len(d): continue
            dE=np.linalg.inv(E[i])@E[j]; dG=np.linalg.inv(G[i])@G[j]
            errs.append(np.linalg.norm((np.linalg.inv(dG)@dE)[:3,3])/L*100)
    return np.mean(errs)

runs={
 'kiss (ours)':lambda s: WK/f'paper-odyssey/runs/full_{s}_kissicp' if not s.startswith('Highway') else WK/f'paper-highway/runs/{s}_kissicp',
 'FAST-LIO2':lambda s: WK/f'paper-odyssey/runs/full_{s}_fastlio2_m300' if not s.startswith('Highway') else WK/f'paper-highway/runs/{s}_fastlio2_m300',
 'VAG':lambda s: (WK/f'paper-online/runs/v2_lam050_{s}_m300' if (WK/f'paper-online/runs/v2_lam050_{s}_m300').exists() else WK/f'paper-online/runs/v2_lam050_{s}') if not s.startswith('Highway') else WK/f'paper-highway/runs/{s}_vag_v2_lam050',
 'Auto-VAG':lambda s: WK/f'paper-online/runs/vag_auto_fl2_{s}_m300' if not s.startswith('Highway') else WK/f'paper-highway/runs/{s}_vag_auto',
 'DLIO':lambda s: WK/f'paper-odyssey/runs/full_{s}_dlio_m300',
 'VAG-DLIO':lambda s: WK/f'paper-online/runs/vag_dlio_clean_{s}_m300',
}
seqs=['ParkingGarage1','InnerCity1','ForestRoad1','Beltway1','Suburb1','CountryRoad1','Highway1','HighwayTunnel2']

def main():
    p=argparse.ArgumentParser(description='Odyssey official-style metrics (APE, 100 m RPE, KITTI %).')
    p.add_argument('--gt-cal', choices=['none','odyssey'], default='odyssey')
    p.add_argument('--seq', default=None, help='Optional single sequence name (requires --traj).')
    p.add_argument('--traj', type=pathlib.Path, default=None, help='Optional single trajectory.tum path.')
    p.add_argument('--out-json', type=pathlib.Path, default=None)
    args=p.parse_args()
    if args.seq is not None or args.traj is not None:
        if not (args.seq and args.traj):
            raise SystemExit('--seq and --traj must be provided together')
        _, gt_cal_sha256 = load_gt_cal(args.gt_cal, seq=args.seq)
        E,G=load(args.seq, args.traj, gt_cal=args.gt_cal)
        out={
            'seq': args.seq,
            'traj': str(args.traj),
            'ape_t0_m': round(float(ape(E,G)), 4),
            'rpe_100m_m': round(float(rpe(E,G)), 4),
            'kitti_pct': round(float(kitti(E,G)), 4),
            'dist_km': round(float(dist(G)[-1])/1000.0, 3),
            'gt_cal': args.gt_cal,
            'gt_cal_sha256': gt_cal_sha256,
        }
    else:
        gt_cal_sha256 = hashlib.sha256(DEFAULT_GT_CAL_PATH.read_bytes()).hexdigest() if args.gt_cal == 'odyssey' else None
        out={'gt_cal': args.gt_cal, 'gt_cal_sha256': gt_cal_sha256}
        for s in seqs:
            for name,fn in runs.items():
                f=fn(s)/'trajectory.tum'
                if not f.exists(): continue
                try:
                    E,G=load(s,f,gt_cal=args.gt_cal); out.setdefault(s,{})[name]=[round(ape(E,G),2),round(rpe(E,G),2),round(kitti(E,G),2),round(dist(G)[-1]/1000,2)]
                except Exception as e: out.setdefault(s,{})[name]=str(e)[:80]
    txt=json.dumps(out, indent=2) + '\n' if args.out_json is not None else json.dumps(out)
    if args.out_json is not None:
        args.out_json.write_text(txt)
    print(txt, end='' if txt.endswith('\n') else '\n')

if __name__=='__main__':
    main()
