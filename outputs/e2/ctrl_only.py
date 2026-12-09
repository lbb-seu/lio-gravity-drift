"""Controls-only summary (synthetic data only; no real-frame statistics)."""
import sys, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
for s in ("Beltway1", "ParkingGarage1"):
    base = "/project/outputs/e2/%s/" % s
    S = V.load(base + "CTRL_SYN_v4/registrations.csv", "ctrl_syn")
    print("=====", s)
    for k, c in V.AX.items():
        g = V.gamma_stats(S, c); P = V.partition_b(S, c)
        print(f" SYN {k}: gamma2000(COMB_OE) {g['gamma2000']:.2f} [{g['ci'][0]:.2f},{g['ci'][1]:.2f}] a {g['a']:.2e} n {g['n_frames']}")
        print("   b ladder:", {v: "%.1e/rob %.1e" % (d["b"], d.get("b_robust", np.nan)) for v, d in P.items() if v in ("RAND_half", "COMB", "COMB_OE", "COMB2", "COMB2_OE", "SPLIT_LR", "SPLIT_NF")})
        for v in ("COMB", "COMB2"):
            gv = V.gamma_stats(S, c, variant=v); print(f"   gamma2000({v}) {gv['gamma2000']:.2f} [{gv['ci'][0]:.2f},{gv['ci'][1]:.2f}]")
    for lvl in ("002", "005"):
        Pp = V.load(base + "CTRL_POS_%s_v4/registrations.csv" % lvl, None); out = []
        for k, c in V.AX.items():
            inj = np.array([float(r["inj_" + k]) for r in Pp[("COMB_OE", "A")].values()]); iv = np.var(inj)
            for v in ("COMB_OE", "COMB"):
                rec = V.partition_b(Pp, c)[v]["b"] - V.partition_b(S, c)[v]["b"]; out.append(f"{k}/{v} rel_err {abs(rec/iv-1):.3f}")
        print(" POS", lvl, "; ".join(out))
