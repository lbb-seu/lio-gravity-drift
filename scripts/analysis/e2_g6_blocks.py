"""G6 (v6 locked): block-length sensitivity of v5 primary gamma2000 CI."""
import sys, json, csv, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
V.NB = 2000; out = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    D = V.load(b + "M_GT_v4/registrations.csv", "real"); S = V.load(b + "CTRL_SYN_v4/registrations.csv", "ctrl_syn")
    J = list(csv.DictReader(open(b + "gt_jitter_hydrogen.csv")))
    for k, c in V.AX.items():
        x = np.array([float(r["r_x" if k == "roll" else "r_y"]) for r in J if not int(r["near_jump"])]); sig2 = float(np.var(x[np.isfinite(x)]) / 2)
        for blk_scans in (50, 150, 300, 600):
            V.BLOCK = blk_scans // 5; V.rng = np.random.default_rng(20261205)
            r = V.gamma_v5(D, S, c, sig2, "COMB", subtract_syn=False)
            nb = int(np.ceil(len(V.matrix(D, "COMB", ["A", "B"], c)[0]) / V.BLOCK))
            out[f"{s}/{k}/{blk_scans}"] = dict(gamma=r["gamma2000"], ci=r["ci"], n_blocks=nb)
            print(f"{s:15s} {k:5s} block {blk_scans:4d} scans ({nb:3d} blocks): gamma {r['gamma2000']:.2f} CI [{r['ci'][0]:.2f}, {r['ci'][1]:.2f}]")
json.dump(out, open("/project/experiments/e2-common-mode/g6_blocks.json", "w"), indent=1)
