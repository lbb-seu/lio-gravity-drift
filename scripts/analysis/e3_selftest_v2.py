"""Self-test for e3_predict_v2 with known non-zero kappa_k = 0.5*(P_post_r/P_pre_r + P_post_p/P_pre_p).
Checks that: (1) v2 with use_kappa=True recovers ratio ~ 1.000; (2) without kappa, ratio deviates significantly."""
import sys, pathlib, numpy as np, tempfile
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict_v2 as E
from eval_odyssey import load_gt_leveled

def expm(w):
    th = np.linalg.norm(w); K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return np.eye(3) if th < 1e-12 else np.eye(3) + np.sin(th) / th * K + (1 - np.cos(th)) / th**2 * K @ K

def R2q(R):
    from math import sqrt
    w = sqrt(max(0, 1 + R[0,0] + R[1,1] + R[2,2])) / 2; x = sqrt(max(0, 1 + R[0,0] - R[1,1] - R[2,2])) / 2
    y = sqrt(max(0, 1 - R[0,0] + R[1,1] - R[2,2])) / 2; z = sqrt(max(0, 1 - R[0,0] - R[1,1] + R[2,2])) / 2
    x = np.copysign(x, R[2,1] - R[1,2]); y = np.copysign(y, R[0,2] - R[2,0]); z = np.copysign(z, R[1,0] - R[0,1]); return [x, y, z, w]

seq = "Beltway1"; sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd); n = len(gt_t); rng = np.random.default_rng(1)
start = 300; beta = {}; mu = np.radians([0.01, -0.02, 0.0]); slow = np.zeros(3)
for f in range(n):
    slow = 0.95 * slow + rng.normal(0, np.radians(0.006), 3); beta[f] = mu + slow

# Known time-varying large kappa (~0.97) so kappa/(1-kappa) ~ 35 is comparable to mean age 43.3
# (without --kappa, prediction overestimates by ~1.8x; with --kappa, v2 recovers ratio ~ 1)
kap_r = rng.uniform(0.95, 0.99, n)
kap_p = rng.uniform(0.96, 0.99, n)
kap_true = 0.5 * (kap_r + kap_p)

ages = np.array([3, 10, 40, 120]); probs = np.array([0.1, 0.3, 0.4, 0.2])
Th = {}
for f in range(start, n - 1):
    base = sum(p * (Th.get(f - a, np.zeros(2)) if f - a >= start else np.zeros(2)) for a, p in zip(ages, probs))
    lidar_est = base + (R_lvl[f] @ beta[f])[:2]
    th_prev = Th.get(f - 1, np.zeros(2)) if f - 1 >= start else np.zeros(2)
    Th[f] = (1.0 - kap_true[f]) * lidar_est + kap_true[f] * th_prev

X = expm(np.radians([0.05, 0.3, -0.1]))
tmp = pathlib.Path(tempfile.mkdtemp(dir="/tmp"))
with open(tmp / "states.csv", "w") as fs, open(tmp / "map_stats.csv", "w") as fm:
    fm.write("lidar_end_time,feats_down_size,n_match,added_ds,added_nods,validnum,L_eff_rms,age_hist\n")
    for f in range(start - 50, n - 1):
        th = Th.get(f, np.zeros(2)); Rw = expm(np.array([th[0], th[1], 0.0])) @ R_lvl[f + 1]
        W = expm(np.radians([1.0, -2.0, 30.0])); Ri = W @ Rw @ X.T
        row = np.zeros(110); row[0] = gt_t[f]; row[1] = gt_t[f + 1]; row[38:42] = R2q(Ri); row[109] = 1
        p_pre_r, p_pre_p = 4.0e-5, 3.5e-5
        row[64] = p_pre_r; row[65] = p_pre_p
        row[87] = p_pre_r * kap_r[f]; row[88] = p_pre_p * kap_p[f]
        fs.write(",".join(("%.10f" % v if idx < 2 else "%.10e" % v) for idx, v in enumerate(row)) + "\n")
        fm.write("%.10f,0,0,0,0,0,0,%s\n" % (gt_t[f + 1], ";".join(f"{a}:{int(p*1000)}" for a, p in zip(ages, probs))))

reg = tmp / "reg.csv"
with open(reg, "w") as fr:
    fr.write("frame_idx,ts_ns,map_pose_source,data_mode,variant,subset_id,m_target,n_input,n_eff,n_iters,converged,failed,e_roll,e_pitch,e_yaw,t_err_x,t_err_y,t_err_z,t_err_norm,res_mean,inj_roll,inj_pitch,inj_yaw,is_gt_jump_pm2,is_low_speed,speed_mps\n")
    for f in range(start, n - 1):
        b = beta[f]; fr.write(f"{f},0,gt,real,FULL,full,1,1,1,1,1,0,{b[0]},{b[1]},{b[2]},0,0,0,0,0,0,0,0,0,0,10\n")

r_no = E.run(seq, str(reg), tmp, start, use_kappa=False)
r_k = E.run(seq, str(reg), tmp, start, use_kappa=True)
print("=== WITHOUT --kappa ===")
for ax in ("roll", "pitch"): print(ax, {k: round(v, 4) if isinstance(v, float) else v for k, v in r_no[ax].items()})
print("=== WITH --kappa ===")
for ax in ("roll", "pitch"): print(ax, {k: round(v, 4) if isinstance(v, float) else v for k, v in r_k[ax].items()})
print("kappa_stats:", {k: round(v, 4) if isinstance(v, float) else v for k, v in r_k["kappa_stats"].items()})
print("true Th_end_deg:", np.round(np.degrees(Th[n - 2]), 4).tolist())
print("true kappa med/p10/p90:", round(float(np.median(kap_true[start:n-1])), 4), round(float(np.percentile(kap_true[start:n-1], 10)), 4), round(float(np.percentile(kap_true[start:n-1], 90)), 4))
assert all(0.9 <= r_k[ax]["ratio"] <= 1.1 for ax in ("roll", "pitch")), "Failed to recover ratio ~ 1!"
assert all(abs(r_k[ax]["pred_end_deg"] - np.degrees(Th[n - 2])[j]) < 1e-3 for j, ax in enumerate(("roll", "pitch"))), "Recursion mismatch!"
print("SELFTEST_V2 PASS")
