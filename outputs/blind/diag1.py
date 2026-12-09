import sys, json, pathlib, numpy as np, yaml
sys.path.insert(0, "scripts/blind")
import judge_blind as J
M = yaml.safe_load(open("configs/blind/matrix.yaml"))
seqs = {s["seq_id"]: s for s in M["sequences"]}
calib = pathlib.Path("outputs/blind/judge/calib")
for sid in sys.argv[1:]:
    s = seqs[sid]; ds = M["datasets"][s["dataset"]]
    ext = J.resolve_extrinsic_for_sequence(s, ds, calib)
    gt = J.load_gt_cache_generic(s, ds, ext)
    print(f"=== {sid} qualified={gt['qualified']} gt_cal={gt['gt_cal']} T={gt['gt_t'][-1]-gt['t0']:.0f}s")
    for mode in ["C0", "IEV2", "IEV2_noTheta"]:
        for rep in [1, 2, 3]:
            rd = pathlib.Path(f"outputs/blind/{sid}/{mode}/rep{rep}")
            if not rd.exists(): continue
            tum = np.loadtxt(rd / "trajectory.tum")
            R_est = J.quat_xyzw_to_R(tum[:, 4:8])
            ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
            R_e = R_est[ie]; dR = gt["dR_cal"]
            if dR is not None: R_e = np.einsum("nij,jk->nik", R_e, dR)
            t_st, g_st = J.extract_grav_traj(rd)
            g0 = g_st[0]; up = -g0 if g0[2] < 0 else g0
            Rl = J.align_vec_to_z(up / np.linalg.norm(up))
            R_e_lvl = np.einsum("ij,njk->nik", Rl, R_e)
            R_g = gt["R_lvl"][ig]
            R_t0 = R_g[0] @ R_e_lvl[0].T
            R_al = np.einsum("ij,njk->nik", R_t0, R_e_lvl)
            tilt = np.degrees(np.arccos(np.clip(np.sum(R_g[:, 2, :] * R_al[:, 2, :], 1), -1, 1)))
            tr = gt["gt_t"][ig] - gt["t0"]; spd = gt["speed_gt"][ig]
            k = int(np.argmax(tilt))
            frac = np.mean(tilt > 1.0)
            # duration of >1deg episodes
            line = f"{mode:13s} r{rep} max {tilt.max():.2f}@{tr[k]:.0f}s spd {spd[k]:.1f} | P50 {np.percentile(tilt,50):.2f} P90 {np.percentile(tilt,90):.2f} P99 {np.percentile(tilt,99):.2f} | >1deg {100*frac:.2f}%"
            if mode != "C0" and rep == 1:
                # top-5 time windows
                idx = np.argsort(-tilt)[:400]
                ts = np.unique(np.round(tr[idx] / 10) * 10)[:8]
                line += f" | hot t(10s bins): {ts.tolist()}"
            print(line)
            if sid == "InnerCity1" and rep == 1:
                E, G, ta = J.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=dR)
                v, segs = J.rpe_100m(E, G, delta=100.0)
                print("   seg RPE:", [round(float(x[4]), 3) for x in segs][:15], "t of seg starts:", [round(float(ta[int(x[0])] - gt['lidar_t0']),0) for x in segs][:15] if len(segs[0])>0 else "")
                m = tr < 30
                print("   tilt first 30s @2s:", [round(float(tilt[np.argmin(abs(tr - t))]), 2) for t in range(0, 30, 2)])
