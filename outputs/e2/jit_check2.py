import csv, numpy as np
s = "Beltway1"
N = {int(r["frame_idx"]): r for r in csv.DictReader(open("/project/outputs/e2/%s/gt_jitter/gt_jitter.csv" % s))}
H = {int(r["frame_idx"]): r for r in csv.DictReader(open("/project/outputs/e2/%s/gt_jitter_hydrogen.csv" % s))}
f = sorted(k for k in set(N) & set(H) if not 436 <= k <= 442)
nx = np.array([float(N[k]["diff_roll_rad"]) for k in f]); hx = np.array([float(H[k]["r_x"]) for k in f])
w = np.array([float(H[k]["omega_norm"]) for k in f]); dt = np.array([float(N[k]["dt_s"]) for k in f])
print("Neon roll: mean %.2e std %.2e | Hydrogen mean %.2e std %.2e | corr %.3f" % (nx.mean(), nx.std(), hx.mean(), hx.std(), np.corrcoef(nx, hx)[0, 1]))
print("Neon |diff| vs |omega| corr %.3f ; dt_s range %.4f-%.4f" % (np.corrcoef(np.abs(nx), w)[0, 1], dt.min(), dt.max()))
lo = w < np.median(w); print("Neon std at low |w| %.2e high |w| %.2e" % (nx[lo].std(), nx[~lo].std()))
ac = lambda x: np.corrcoef(x[:-1], x[1:])[0, 1]; print("lag-1 autocorr Neon %.2f Hydrogen %.2f" % (ac(nx), ac(hx)))
