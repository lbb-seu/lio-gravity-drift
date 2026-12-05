"""Self-test for e3_predict: synthetic LIO run obeying the recursion exactly (real Beltway1 GT poses, synthetic beta & ages)."""
import sys, pathlib, numpy as np, csv, tempfile
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict as E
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
ages = np.array([3, 10, 40, 120]); probs = np.array([0.1, 0.3, 0.4, 0.2])
Th = {}
for f in range(start, n - 1):
    base = sum(p * (Th.get(f - a, np.zeros(2)) if f - a >= start else np.zeros(2)) for a, p in zip(ages, probs))
    Th[f] = base + (R_lvl[f] @ beta[f])[:2]
X = expm(np.radians([0.05, 0.3, -0.1]))   # IMU <- GT-lidar (unknown to script, recovered by hand-eye)
tmp = pathlib.Path(tempfile.mkdtemp(dir="/tmp")); 
with open(tmp / "states.csv", "w") as fs, open(tmp / "map_stats.csv", "w") as fm:
    fm.write("lidar_end_time,feats_down_size,n_match,added_ds,added_nods,validnum,L_eff_rms,age_hist\n")
    for f in range(start - 50, n - 1):
        th = Th.get(f, np.zeros(2)); Rw = expm(np.array([th[0], th[1], 0.0])) @ R_lvl[f + 1]   # state at scan END = GT pose f+1
        # LIO world = leveled world rotated by arbitrary W; IMU orientation = W Rw X^T
        W = expm(np.radians([1.0, -2.0, 30.0])); Ri = W @ Rw @ X.T
        row = np.zeros(110); row[0] = gt_t[f]; row[1] = gt_t[f + 1]; row[38:42] = R2q(Ri); row[109] = 1
        fs.write(",".join("%.10f" % v for v in row) + "\n")
        fm.write("%.10f,0,0,0,0,0,0,%s\n" % (gt_t[f + 1], ";".join(f"{a}:{int(p*1000)}" for a, p in zip(ages, probs))))
reg = tmp / "reg.csv"
with open(reg, "w") as fr:
    fr.write("frame_idx,ts_ns,map_pose_source,data_mode,variant,subset_id,m_target,n_input,n_eff,n_iters,converged,failed,e_roll,e_pitch,e_yaw,t_err_x,t_err_y,t_err_z,t_err_norm,res_mean,inj_roll,inj_pitch,inj_yaw,is_gt_jump_pm2,is_low_speed,speed_mps\n")
    for f in range(start, n - 1):
        b = beta[f]; fr.write(f"{f},0,gt,real,FULL,full,1,1,1,1,1,0,{b[0]},{b[1]},{b[2]},0,0,0,0,0,0,0,0,0,0,10\n")
r = E.run(seq, str(reg), tmp, start)
for ax in ("roll", "pitch"): print(ax, {k: round(v, 4) if isinstance(v, float) else v for k, v in r[ax].items()})
print("X recovered (deg):", np.round(r["X_hand_eye_deg"], 3), "true [0.05,0.3,-0.1]; mean age", r["mean_age_frames"], "missing", r["n_missing_beta"], r["n_missing_w"])
