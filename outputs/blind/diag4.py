import sys, pathlib, numpy as np, yaml
sys.path.insert(0, "scripts/blind")
import judge_blind as J
M = yaml.safe_load(open("configs/blind/matrix.yaml"))
seqs = {s["seq_id"]: s for s in M["sequences"]}
def yaw_of(R): return np.degrees(np.arctan2(R[:, 1, 0], R[:, 0, 0]))
for sid in sys.argv[1:]:
    s = seqs[sid]; ds = M["datasets"][s["dataset"]]
    gt = J.load_gt_cache_generic(s, ds, J.resolve_extrinsic_for_sequence(s, ds, pathlib.Path("outputs/blind/judge/calib")))
    print(f"=== {sid} qualified={gt['qualified']} T={gt['gt_t'][-1]-gt['t0']:.0f}s")
    for mode in ["C0", "IEV2", "IEV2_noTheta", "IEV2_cold"]:
        for rep in [1, 2, 3]:
            rd = pathlib.Path(f"outputs/blind/{sid}/{mode}/rep{rep}")
            if not rd.exists(): continue
            ev, off = J.eval_run_inmem(rd, gt)
            E, G, ta = J.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=gt["dR_cal"])
            v, segs = J.rpe_100m(E, G, delta=100.0)
            # heading drift: relative yaw E vs G
            ye = yaw_of(E[:, :3, :3]); yg = yaw_of(G[:, :3, :3])
            dy = (ye - yg + 180) % 360 - 180
            tt = ta - gt["lidar_t0"]
            pts = [round(float(dy[np.argmin(abs(tt - x))]), 2) for x in np.linspace(0, tt[-1], 8)]
            line = f"{mode:13s} r{rep} XY {ev['yaw4dof_xy_rmse_m']:7.3f} Z {ev['yaw4dof_z_rmse_m']:7.3f} RPE {off['rpe_100m_m']:.3f} | yaw drift @8pts {pts}"
            print(line)
            if rep == 1:
                print("    segRPE", [round(float(x[4]), 2) for x in segs])
