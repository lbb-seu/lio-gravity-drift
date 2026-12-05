"""E3+ DG(b): parameter-free map-ratchet recursion with optional SO(3) nonlinear composition.
Linear (nonlinear=False): Theta_k = sum_a w_k(a) Theta_{k-a} + (R_lvl,k beta_k)[:2]
Nonlinear (nonlinear=True): R_Theta,k = KarcherMean_{SO(3)}({R_Theta,{k-a}}, w_k(a)) @ Exp(R_lvl,k beta_k),
  with Theta_k = log(R_Theta,k)[:2].
Usage: e3_predict_dg_v2.py <seq> <e2_registrations.csv> <lio_run_dir> [--demean] [--nonlinear] [--start 300] [--out json]"""
import sys, json, argparse, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/odyssey"); sys.path.insert(0, "/project/scripts/analysis")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R
import e2_verdict as V

def logR(R):
    c = np.clip((np.trace(R, axis1=-2, axis2=-1) - 1) / 2, -1, 1); th = np.arccos(c)
    v = np.stack([R[..., 2, 1] - R[..., 1, 2], R[..., 0, 2] - R[..., 2, 0], R[..., 1, 0] - R[..., 0, 1]], -1)
    s = np.where(th < 1e-9, 0.5, th / (2 * np.sin(np.maximum(th, 1e-12)))); return v * s[..., None]

def expm(w):
    th = float(np.linalg.norm(w))
    if th < 1e-12:
        return np.eye(3)
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    return np.eye(3) + (np.sin(th) / th) * K + ((1.0 - np.cos(th)) / (th * th)) * (K @ K)

def so3_mean(Rs, ws, max_iter=15, tol=1e-12):
    R_bar = Rs[int(np.argmax(ws))].copy()
    for _ in range(max_iter):
        rel = np.einsum("ji,njk->nik", R_bar, Rs)
        delta = (ws[:, None] * logR(rel)).sum(axis=0)
        R_bar = R_bar @ expm(delta)
        if np.linalg.norm(delta) < tol:
            break
    return R_bar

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

def run(seq, e2csv, rd, start=300, demean=False, ages_from=None, nonlinear=False):
    sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    st = load_states(rd); ie, ig = associate(st[:, 1], gt_t, 0.05)
    fidx = ig - 1; keep = fidx >= 0; st, fidx, ig = st[ie][keep], fidx[keep], ig[keep]
    R_e = quat_xyzw_to_R(st[:, 38:42]); X = hand_eye(R_e, R_lvl[ig])
    k0 = np.where(fidx >= start)[0][0]
    Rt = np.einsum("ij,kj,lk,nlm,mo->nio", R_lvl[ig[k0]], X, R_e[k0], R_e, X)
    eps = logR(np.einsum("nij,nkj->nik", Rt, R_lvl[ig]))[:, :2]
    meas = {int(f): eps[i] for i, f in enumerate(fidx) if f >= start}
    D = V.load(e2csv, "real", keep_low_speed=True); full = D[("FULL", "full")]
    beta = {f: np.array([float(r["e_roll"]), float(r["e_pitch"]), float(r["e_yaw"])]) for f, r in full.items()}
    if demean:
        mu = np.mean(list(beta.values()), 0); beta = {f: b - mu for f, b in beta.items()}
    A = load_ages(ages_from or rd); e2f = {round(st[i, 1], 4): int(fidx[i]) for i in range(len(st))}
    w = {}
    for t, (a, c) in A.items():
        f = e2f.get(round(t, 4))
        if f is not None and c.sum() > 0: w[f] = (a, c / c.sum())
    lvl = {int(f): R_lvl[ig[i] - 1 if ig[i] > 0 else 0] for i, f in enumerate(fidx)}
    f_end = max(meas); Th = {}; n_missing_beta = n_missing_w = 0
    if not nonlinear:
        for f in range(start, f_end + 1):
            if f in w:
                a, c = w[f]; prev = np.array([Th.get(f - ai, np.zeros(2)) if f - ai >= start else np.zeros(2) for ai in a])
                base = (c[:, None] * prev).sum(0)
            else:
                base = Th.get(f - 1, np.zeros(2)); n_missing_w += 1
            b = beta.get(f)
            if b is None:
                n_missing_beta += 1; Th[f] = base; continue
            Rw = lvl.get(f, R_lvl[min(f, len(R_lvl) - 1)])
            Th[f] = base + (Rw @ b)[:2]
    else:
        ThR = {}
        eye3 = np.eye(3)
        for f in range(start, f_end + 1):
            if f in w:
                a, c = w[f]
                prev_R = np.array([ThR.get(f - ai, eye3) if f - ai >= start else eye3 for ai in a])
                R_base = so3_mean(prev_R, c)
            else:
                R_base = ThR.get(f - 1, eye3); n_missing_w += 1
            b = beta.get(f)
            if b is None:
                n_missing_beta += 1; ThR[f] = R_base
            else:
                Rw = lvl.get(f, R_lvl[min(f, len(R_lvl) - 1)])
                ThR[f] = R_base @ expm(Rw @ b)
            Th[f] = logR(ThR[f])[:2]
    fs = np.array(sorted(set(Th) & set(meas))); P = np.array([Th[f] for f in fs]); M = np.array([meas[f] for f in fs])
    sm = lambda x: np.array([np.convolve(x[:, j], np.ones(100) / 100, "valid") for j in range(2)]).T
    Ps, Ms = sm(P), sm(M)
    res = {"frames": [int(fs[0]), int(fs[-1])], "n_missing_beta": n_missing_beta, "n_missing_w": n_missing_w,
           "nonlinear": bool(nonlinear), "X_hand_eye_deg": np.degrees(logR(X[None])[0]).tolist()}
    for j, ax in enumerate(("roll", "pitch")):
        res[ax] = dict(pred_end_deg=float(np.degrees(P[-1, j])), meas_end_deg=float(np.degrees(M[-1, j])),
                       ratio=float(P[-1, j] / M[-1, j]) if abs(M[-1, j]) > 0 else None, corr10s=float(np.corrcoef(Ps[:, j], Ms[:, j])[0, 1]))
    if nonlinear:
        res["yaw_pred_end_deg"] = float(np.degrees(logR(ThR[int(fs[-1])])[2]))
    res["mean_age_frames"] = float(np.mean([(a * c).sum() for a, c in w.values()])) if w else None
    res["traj"] = {"f": fs[::10].tolist(), "pred": np.degrees(P[::10]).tolist(), "meas": np.degrees(M[::10]).tolist()}
    return res

def verdict_A(r):
    ok = all(r[a]["ratio"] is not None and 1 / 3 <= r[a]["ratio"] <= 3 and r[a]["corr10s"] > 0.5 for a in ("roll", "pitch"))
    bad = any(r[a]["ratio"] is None or not (0.1 <= r[a]["ratio"] <= 10) or r[a]["corr10s"] < 0.2 for a in ("roll", "pitch"))
    return "SUPPORT" if ok else "FALSIFIED" if bad else "PARTIAL"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("seq"); ap.add_argument("e2csv"); ap.add_argument("rundir")
    ap.add_argument("--demean", action="store_true"); ap.add_argument("--nonlinear", action="store_true")
    ap.add_argument("--start", type=int, default=300); ap.add_argument("--out")
    a = ap.parse_args(); r = run(a.seq, a.e2csv, pathlib.Path(a.rundir), a.start, a.demean, nonlinear=a.nonlinear); r["verdict_A"] = verdict_A(r)
    print(json.dumps({k: v for k, v in r.items() if k != "traj"}, indent=1))
    if a.out: json.dump(r, open(a.out, "w"), indent=1)
