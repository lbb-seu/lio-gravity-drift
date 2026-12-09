"""Diagnose CTRL_SYN roll common-mode on Beltway1 (synthetic only)."""
import sys, json, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
for s in ("Beltway1", "ParkingGarage1"):
    S = V.load("/project/outputs/e2/%s/CTRL_SYN_v3/registrations.csv" % s, "ctrl_syn")
    print("=====", s, "SYN")
    for k, c in V.AX.items():
        P = V.partition_b(S, c)
        print(" ", k, {v: ("%.1e" % d["b"], "rob %.1e" % d.get("b_robust", float("nan"))) for v, d in P.items()})
        f, E = V.matrix(S, "COMB_OE", ["A", "B"], c); x, y = E[:, 0] - E[:, 0].mean(), E[:, 1] - E[:, 1].mean()
        prod = x * y; o = np.argsort(-np.abs(prod))[:10]
        kurt = lambda z: np.mean(z**4) / np.mean(z**2)**2
        print("    COMB_OE n %d kurtosis A %.1f B %.1f | top-10 |xy| share of sum(xy): %.2f | top frames %s" % (len(f), kurt(x), kurt(y), prod[o].sum() / prod.sum(), f[o][:6].tolist()))
        print("    top-frame errors (deg) A/B:", [(round(np.degrees(E[i, 0]), 3), round(np.degrees(E[i, 1]), 3)) for i in o[:5]])
