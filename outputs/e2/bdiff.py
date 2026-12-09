import sys, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
for s in ("Beltway1", "ParkingGarage1"):
    D = V.load("/project/outputs/e2/%s/M_GT_v4/registrations.csv" % s, "real")
    for k, c in V.AX.items():
        P = V.partition_b(D, c)["COMB"]; f, E = V.matrix(D, "COMB", ["A", "B"], c); m = E.mean(1)
        ac = np.corrcoef(m[:-1], m[1:])[0, 1]
        print(f"{s:15s} {k:5s} b {P['b']:.2e}  b_diff(5-scan) {P['b_diff']:.2e}  b_robust {P['b_robust']:.2e}  | lag-1 autocorr of common part {ac:.2f} | sd common {np.degrees(np.sqrt(max(P['b'],0))):.4f} deg")
