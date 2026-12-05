import sys, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict as E; from eval_odyssey import quat_xyzw_to_R
import pathlib
st = E.load_states(pathlib.Path("/project/outputs/step1/C0_base/Beltway1/rep1")); R = quat_xyzw_to_R(st[:, 38:42])
psi = np.unwrap(np.arctan2(R[:, 1, 0], R[:, 0, 0])); Pg = st[:, 84 + 21:84 + 23].mean(1); I = 1 / Pg - 1 / Pg[0]; k = np.arange(len(st)) + 1
z = np.exp(1j * psi); X = k * (1 - np.abs(np.cumsum(z) / k) ** 2)
m = (k >= 100) & (k <= 2000) & (I > 0) & (X > 0)
print("slope log I vs log k: %.2f | vs log X: %.2f" % (np.polyfit(np.log(k[m]), np.log(I[m]), 1)[0], np.polyfit(np.log(X[m]), np.log(I[m]), 1)[0]))
# straight vs turning: info increment per frame vs |dpsi|
dI = np.diff(I); dpsi = np.abs(np.diff(psi)); w = slice(100, 2000)
q = np.quantile(dpsi[w], [0.5, 0.9])
print("median dI/frame: straight(|dpsi|<p50) %.3g | turning(|dpsi|>p90) %.3g" % (np.median(dI[w][dpsi[w] < q[0]]), np.median(dI[w][dpsi[w] > q[1]])))
print("heading change total %.0f deg" % np.degrees(psi[-1] - psi[0]))
for a, b in [(100, 500), (500, 1000), (1000, 1500), (1500, 2000)]:
    print(f"  k {a}-{b}: dpsi {np.degrees(psi[b]-psi[a]):6.1f} deg, sigma_g {np.degrees(np.sqrt(Pg[a])):.4f} -> {np.degrees(np.sqrt(Pg[b])):.4f}")
