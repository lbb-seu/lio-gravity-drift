"""E3+ item K: map-ratchet recursion with IMU restoration term kappa (copied from e3_predict.py, adding --kappa).
Theta_k = (1 - kappa_k) * (sum_a w_k(a) Theta_{k-a} + R_lvl,k beta_k) + kappa_k * Theta_{k-1}
kappa_k = 0.5 * (P_post[roll]/P_pre[roll] + P_post[pitch]/P_pre[pitch]), from states.csv cols 64:66 (P_pre rot) and 87:89 (P_post rot).
Verified in algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp (lines 657-666, 1194-1203) & include/use-ikfom.hpp (lines 12-21).
Usage: e3_predict_v2.py <seq> <e2_registrations.csv> <lio_run_dir> [--demean] [--kappa] [--start 300] [--out json]"""
import sys, json, argparse, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/odyssey"); sys.path.insert(0, "/project/scripts/analysis")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R
import e2_verdict as V

def logR(R):
    c = np.clip((np.trace(R, axis1=-2, axis2=-1) - 1) / 2, -1, 1); th = np.arccos(c)
    v = np.stack([R[..., 2, 1] - R[..., 1, 2], R[..., 0, 2] - R[..., 2, 0], R[..., 1, 0] - R[..., 0, 1]], -1)
    s = np.where(th < 1e-9, 0.5, th / (2 * np.sin(np.maximum(th, 1e-12)))); return v * s[..., None]

def load_states(rd):
    st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False); return st[np.isfinite(st[:, 109])]

def load_ages(rd):
    """returns dict end_time -> (ages array, counts array)"""
    out = {}
    with open(rd / "map_stats.csv") as fh:
        hdr = fh.readline().strip().split(","); ie, ih = hdr.index("lidar_end_time"), hdr.index("age_hist")
        for line in fh:
            p = line.rstrip("\n").split(",")
            if len(p) <= ih: continue
            pairs = [x.split(":") for x in p[ih].split(";") if ":" in x]
            if not pairs: continue
            a = np.array([int(x[0]) for x in pairs]); c = np.array([float(x[1]) for x in pairs]); out[float(p[ie])] = (a, c)
    return out

def hand_eye(R_imu, R_gt):
    j = np.arange(0, len(R_imu) - 10, 2)
    aI = logR(np.einsum("nji,njk->nik", R_imu[j], R_imu[j + 10])); aG = logR(np.einsum("nji,njk->nik", R_gt[j], R_gt[j + 10]))
    m = np.linalg.norm(aG, axis=1) > np.radians(2); U, _, Vt = np.linalg.svd(aI[m].T @ aG[m])
    return U @ np.diag([1, 1, np.linalg.det(U @ Vt)]) @ Vt

def run(seq, e2csv, rd, start=300, demean=False, ages_from=None, use_kappa=False):
    sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    st = load_states(rd); ie, ig = associate(st[:, 1], gt_t, 0.05)
    # FAST-LIO state is at scan END = start of next GT frame; frame index of the scan = ig - 1
    fidx = ig - 1; keep = fidx >= 0; st, fidx, ig = st[ie][keep], fidx[keep], ig[keep]
    R_e = quat_xyzw_to_R(st[:, 38:42]); X = hand_eye(R_e, R_lvl[ig])
    # measured world tilt relative to start frame (leveled world)
    k0 = np.where(fidx >= start)[0][0]
    Rt = np.einsum("ij,kj,lk,nlm,mo->nio", R_lvl[ig[k0]], X, R_e[k0], R_e, X)
    eps = logR(np.einsum("nij,nkj->nik", Rt, R_lvl[ig]))[:, :2]
    meas = {int(f): eps[i] for i, f in enumerate(fidx) if f >= start}
    # kappa_k = 0.5 * (P_post[roll]/P_pre[roll] + P_post[pitch]/P_pre[pitch])
    kap = {}
    if use_kappa:
        for i, f in enumerate(fidx):
            p_pre = st[i, 64:66]; p_post = st[i, 87:89]
            if np.all(np.isfinite(p_pre)) and np.all(np.isfinite(p_post)) and np.all(p_pre > 0):
                kap[int(f)] = float(np.clip(0.5 * np.sum(p_post / p_pre), 0.0, 1.0))
    # beta
    D = V.load(e2csv, "real", keep_low_speed=True); full = D[("FULL", "full")]
    beta = {f: np.array([float(r["e_roll"]), float(r["e_pitch"]), float(r["e_yaw"])]) for f, r in full.items()}
    if demean:
        mu = np.mean(list(beta.values()), 0); beta = {f: b - mu for f, b in beta.items()}
    # ages: map end_time -> frame index of the scan
    A = load_ages(ages_from or rd); e2f = {round(st[i, 1], 4): int(fidx[i]) for i in range(len(st))}
    w = {}
    for t, (a, c) in A.items():
        f = e2f.get(round(t, 4))
        if f is not None and c.sum() > 0: w[f] = (a, c / c.sum())
    lvl = {int(f): R_lvl[ig[i] - 1 if ig[i] > 0 else 0] for i, f in enumerate(fidx)}
    f_end = max(meas); Th = {}; n_missing_beta = n_missing_w = n_missing_kappa = 0
    for f in range(start, f_end + 1):
        if f in w:
            a, c = w[f]; prev = np.array([Th.get(f - ai, np.zeros(2)) if f - ai >= start else np.zeros(2) for ai in a])
            base = (c[:, None] * prev).sum(0)
        else:
            base = Th.get(f - 1, np.zeros(2)); n_missing_w += 1
        b = beta.get(f)
        if b is None:
            n_missing_beta += 1; lidar_est = base
        else:
            Rw = lvl.get(f, R_lvl[min(f, len(R_lvl) - 1)])
            lidar_est = base + (Rw @ b)[:2]
        if use_kappa:
            kf = kap.get(f)
            if kf is None:
                n_missing_kappa += 1; kf = 0.0
            th_prev = Th.get(f - 1, np.zeros(2)) if f - 1 >= start else np.zeros(2)
            Th[f] = (1.0 - kf) * lidar_est + kf * th_prev
        else:
            Th[f] = lidar_est
    fs = np.array(sorted(set(Th) & set(meas))); P = np.array([Th[f] for f in fs]); M = np.array([meas[f] for f in fs])
    sm = lambda x: np.array([np.convolve(x[:, j], np.ones(100) / 100, "valid") for j in range(2)]).T
    Ps, Ms = sm(P), sm(M)
    res = {"frames": [int(fs[0]), int(fs[-1])], "use_kappa": bool(use_kappa), "n_missing_beta": n_missing_beta,
           "n_missing_w": n_missing_w, "X_hand_eye_deg": np.degrees(logR(X[None])[0]).tolist()}
    if use_kappa:
        kv = np.array([kap[f] for f in range(start, f_end + 1) if f in kap], dtype=float)
        res["n_missing_kappa"] = n_missing_kappa
        res["kappa_stats"] = {
            "n": int(len(kv)),
            "min": float(kv.min()) if len(kv) else None,
            "p10": float(np.percentile(kv, 10)) if len(kv) else None,
            "median": float(np.median(kv)) if len(kv) else None,
            "p90": float(np.percentile(kv, 90)) if len(kv) else None,
            "max": float(kv.max()) if len(kv) else None,
            "mean": float(kv.mean()) if len(kv) else None,
        }
    for j, ax in enumerate(("roll", "pitch")):
        res[ax] = dict(pred_end_deg=float(np.degrees(P[-1, j])), meas_end_deg=float(np.degrees(M[-1, j])),
                       ratio=float(P[-1, j] / M[-1, j]) if abs(M[-1, j]) > 0 else None, corr10s=float(np.corrcoef(Ps[:, j], Ms[:, j])[0, 1]))
    res["mean_age_frames"] = float(np.mean([(a * c).sum() for a, c in w.values()])) if w else None
    res["traj"] = {"f": fs[::10].tolist(), "pred": np.degrees(P[::10]).tolist(), "meas": np.degrees(M[::10]).tolist()}
    return res

def verdict_A(r):
    ok = all(r[a]["ratio"] is not None and 1 / 3 <= r[a]["ratio"] <= 3 and r[a]["corr10s"] > 0.5 for a in ("roll", "pitch"))
    bad = any(r[a]["ratio"] is None or not (0.1 <= r[a]["ratio"] <= 10) or r[a]["corr10s"] < 0.2 for a in ("roll", "pitch"))
    return "SUPPORT" if ok else "FALSIFIED" if bad else "PARTIAL"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("seq"); ap.add_argument("e2csv"); ap.add_argument("rundir")
    ap.add_argument("--demean", action="store_true"); ap.add_argument("--kappa", action="store_true")
    ap.add_argument("--start", type=int, default=300); ap.add_argument("--out")
    a = ap.parse_args(); r = run(a.seq, a.e2csv, pathlib.Path(a.rundir), a.start, a.demean, use_kappa=a.kappa); r["verdict_A"] = verdict_A(r)
    print(json.dumps({k: v for k, v in r.items() if k != "traj"}, indent=1))
    if a.out: json.dump(r, open(a.out, "w"), indent=1)
