"""Self-test for e3_predict_dg_v2:
1. Synthetic LIO run obeying the SO(3) nonlinear recursion exactly (with large tilt & yaw drift).
2. Regression check: nonlinear=False matches original e3_predict.py on real Beltway1/C0."""
import sys, pathlib, numpy as np, tempfile
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict as E_orig
import e3_predict_dg_v2 as E
from eval_odyssey import load_gt_leveled

def R2q(R):
    from math import sqrt
    w = sqrt(max(0, 1 + R[0,0] + R[1,1] + R[2,2])) / 2; x = sqrt(max(0, 1 + R[0,0] - R[1,1] - R[2,2])) / 2
    y = sqrt(max(0, 1 - R[0,0] + R[1,1] - R[2,2])) / 2; z = sqrt(max(0, 1 - R[0,0] - R[1,1] + R[2,2])) / 2
    x = np.copysign(x, R[2,1] - R[1,2]); y = np.copysign(y, R[0,2] - R[2,0]); z = np.copysign(z, R[1,0] - R[0,1]); return [x, y, z, w]

seq = "Beltway1"; sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd); n = len(gt_t); rng = np.random.default_rng(1)
start = 300; beta = {}; mu = np.radians([0.05, -0.08, 0.20]); slow = np.zeros(3)
for f in range(n):
    slow = 0.95 * slow + rng.normal(0, np.radians(0.01), 3); beta[f] = mu + slow
ages = np.array([3, 10, 40, 120]); probs = np.array([0.1, 0.3, 0.4, 0.2])
ThR = {}; eye3 = np.eye(3)
for f in range(start, n - 1):
    prev_R = np.array([ThR.get(f - a, eye3) if f - a >= start else eye3 for a in ages])
    R_base = E.so3_mean(prev_R, probs)
    ThR[f] = R_base @ E.expm(R_lvl[f] @ beta[f])

X = E.expm(np.radians([0.05, 0.3, -0.1]))
tmp = pathlib.Path(tempfile.mkdtemp(dir="/tmp"))
with open(tmp / "states.csv", "w") as fs, open(tmp / "map_stats.csv", "w") as fm:
    fm.write("lidar_end_time,feats_down_size,n_match,added_ds,added_nods,validnum,L_eff_rms,age_hist\n")
    W = E.expm(np.radians([1.0, -2.0, 30.0]))
    for f in range(start - 50, n - 1):
        R_err = ThR.get(f, eye3)
        Rw = R_err @ R_lvl[f + 1]
        Ri = W @ Rw @ X.T
        row = np.zeros(110); row[0] = gt_t[f]; row[1] = gt_t[f + 1]; row[38:42] = R2q(Ri); row[109] = 1
        fs.write(",".join("%.10f" % v for v in row) + "\n")
        fm.write("%.10f,0,0,0,0,0,0,%s\n" % (gt_t[f + 1], ";".join(f"{a}:{int(p*1000)}" for a, p in zip(ages, probs))))
reg = tmp / "reg.csv"
with open(reg, "w") as fr:
    fr.write("frame_idx,ts_ns,map_pose_source,data_mode,variant,subset_id,m_target,n_input,n_eff,n_iters,converged,failed,e_roll,e_pitch,e_yaw,t_err_x,t_err_y,t_err_z,t_err_norm,res_mean,inj_roll,inj_pitch,inj_yaw,is_gt_jump_pm2,is_low_speed,speed_mps\n")
    for f in range(start, n - 1):
        b = beta[f]; fr.write(f"{f},0,gt,real,FULL,full,1,1,1,1,1,0,{b[0]},{b[1]},{b[2]},0,0,0,0,0,0,0,0,0,0,10\n")

r_nl = E.run(seq, str(reg), tmp, start, nonlinear=True)
r_lin = E.run(seq, str(reg), tmp, start, nonlinear=False)
print("=== Synthetic SO(3) test ===")
for tag, r in (("nonlinear=True", r_nl), ("nonlinear=False", r_lin)):
    print(tag, {ax: {k: round(v, 5) if isinstance(v, float) else v for k, v in r[ax].items()} for ax in ("roll", "pitch")})
print("yaw_pred_end_deg:", round(r_nl["yaw_pred_end_deg"], 3))
f_last = r_nl["frames"][1]
true_end = np.degrees(E.logR(ThR[f_last])[:2])
pred_end = np.array([r_nl["roll"]["pred_end_deg"], r_nl["pitch"]["pred_end_deg"]])
print("Exact SO(3) pred vs true (deg):", np.round(pred_end, 6), "vs", np.round(true_end, 6), "diff:", np.max(np.abs(pred_end - true_end)))
assert np.max(np.abs(pred_end - true_end)) < 5e-3, "Exact SO(3) prediction mismatch!"
assert 0.9 <= r_nl["roll"]["ratio"] <= 1.1 and 0.9 <= r_nl["pitch"]["ratio"] <= 1.1, "SO(3) ratio out of tolerance!"
assert r_nl["roll"]["corr10s"] > 0.99 and r_nl["pitch"]["corr10s"] > 0.99, "SO(3) corr out of tolerance!"

print("=== Regression test on real Beltway1/C0 ===")
ro = E_orig.run("Beltway1", "/project/outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv", pathlib.Path("/project/outputs/e3/C0/Beltway1/rep1"))
rv = E.run("Beltway1", "/project/outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv", pathlib.Path("/project/outputs/e3/C0/Beltway1/rep1"), nonlinear=False)
for ax in ("roll", "pitch"):
    assert ro[ax] == rv[ax], f"Mismatch on {ax}: {ro[ax]} vs {rv[ax]}"
print("REGRESSION_OK: nonlinear=False identical to e3_predict.py")
