import sys, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import roll_mode_check as R
bw = pathlib.Path("/mnt/sata/datasets/odyssey/Beltway1")
m300 = R.load_imu_txt(bw/"m300/imu.txt"); ref = R.load_imu_txt(bw/"refsys/imu.txt"); gt = R.load_gt_leveled(bw, ref)
st = R.load_states_clean(pathlib.Path("/project/outputs/e1-v2/W5_reg"))
cl = R.replay_vag_exact(st, m300, gt, 5, "v_post"); op = R.replay_vag_exact(st, m300, gt, 5, "v_gt")
dr = np.degrees(st[:, 107:109]); ok = cl["ready"].astype(bool) & op["ready"].astype(bool)
for ax, key, j in (("roll", "u_roll_deg", 0), ("pitch", "u_pitch_deg", 1)):
    dy = cl[key] - op[key]                # tilt-measurement change caused by the posterior (closed-loop) velocity
    x = np.r_[0, np.diff(dy)]; y = dr[:, j]; m = ok & np.r_[False, ok[:-1]]
    k = np.polyfit(x[m], y[m], 1)[0]; r = np.corrcoef(x[m], y[m])[0, 1]
    k0 = np.polyfit(dy[m], y[m], 1)[0]; r0 = np.corrcoef(dy[m], y[m])[0, 1]
    # gain of drot vs total measured-tilt innovation also
    print(f"{ax}: drot vs diff(dy): K={k:.3f} r={r:.3f} | drot vs dy: K={k0:.3f} r={r0:.3f} | std dy {dy[m].std():.3f} deg  std drot {y[m].std():.3f}")
print("gate mean closed", cl["gate_mean"], "open", op["gate_mean"])
# Direct check of the VAG-side chain C(z): dy_pred = LPF * (s*kappa)/(g*T) * SLOPE * drot
def filt_slope(x, W=5, d=0, T=0.1):
    lags = np.arange(1 + d, W + d + 1); tau = -(lags - lags.mean()) * T; c = tau / np.sum(tau**2)
    y = np.zeros_like(x)
    for l, ci in zip(lags, c): y[l:] += ci * x[:-l]
    return y
def lpf(x, a=0.15):
    y = np.zeros_like(x)
    for k in range(1, len(x)): y[k] = (1 - a) * y[k-1] + a * x[k]
    return y
for ax, key, j, sk in (("roll", "u_roll_deg", 0, -3.50), ("pitch", "u_pitch_deg", 1, -4.05)):
    dy = cl[key] - op[key]; drr = st[:, 107 + j]
    pred = np.degrees(lpf(sk / 9.81 / 0.1 * filt_slope(drr)))
    m = ok.copy(); m[:20] = False
    k = np.polyfit(pred[m], dy[m], 1)[0]; r = np.corrcoef(pred[m], dy[m])[0, 1]
    # also with one extra scan lag
    pred1 = np.r_[0, pred[:-1]]; r1 = np.corrcoef(pred1[m], dy[m])[0, 1]; k1 = np.polyfit(pred1[m], dy[m], 1)[0]
    predm = np.r_[pred[1:], 0]; rm = np.corrcoef(predm[m], dy[m])[0, 1]
    print(f"{ax}: dy vs C*drot gain {k:.3f} r {r:.3f} | lag+1 gain {k1:.3f} r {r1:.3f} | lag-1 r {rm:.3f}")
