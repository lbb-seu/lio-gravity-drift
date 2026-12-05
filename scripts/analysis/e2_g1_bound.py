"""G1 (v6 locked): upper bound on GT slow attitude error contribution vs b_hat (v5 COMB).
e_k contains eps_GT(map frames) - eps_GT(k); Var <= max_{tau<=300} Var(eps(k)-eps(k-tau)) <= max_tau Var(r_tau)
(r_tau = gyro-vs-GT residual; gyro error, incl. earth rate projection, only inflates it -> conservative)."""
import sys, json, csv, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
out = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    D = V.load(b + "M_GT_v4/registrations.csv", "real"); P = {k: V.partition_b(D, c)["COMB"]["b"] for k, c in V.AX.items()}
    R = list(csv.DictReader(open(b + "gt_slow_bound_h.csv")))
    St = list(csv.DictReader(open(b + "gt_static_level_h.csv")))
    o = {"b_hat": P, "var_r": {}}
    for tau in sorted({int(r["tau_frames"]) for r in R}):
        rr = [r for r in R if int(r["tau_frames"]) == tau and not int(r["crosses_jump"]) and int(r["frame_idx"]) >= 300 - tau]
        x = np.array([[float(r["r_x"]), float(r["r_y"])] for r in rr]); x = x[np.all(np.isfinite(x), 1)]
        o["var_r"][tau] = [float(v) for v in x.var(0)]
    for i, k in enumerate(("roll", "pitch")):
        vmax = max(v[i] for v in o["var_r"].values()); o[k] = dict(B_GT_cons=vmax, ratio=vmax / P[k],
             verdict="excluded" if vmax < 0.25 * P[k] else "GT_artifact" if vmax > 0.5 * P[k] else "partial")
    o["static"] = St
    out[s] = o
    print(s, "| b_hat roll %.2e pitch %.2e" % (P["roll"], P["pitch"]))
    for tau, v in o["var_r"].items(): print("   tau %3d frames: Var r_x %.2e  r_y %.2e  (sd %.4f / %.4f deg)" % (tau, *v, *np.degrees(np.sqrt(v))))
    for k in ("roll", "pitch"): print("   %s: B_GT_cons %.2e = %.3f x b_hat -> %s" % (k, o[k]["B_GT_cons"], o[k]["ratio"], o[k]["verdict"]))
    print("   static segments:", [{kk: r[kk] for kk in r if kk.endswith("deg") or "dur" in kk} for r in St])
json.dump(out, open("/project/experiments/e2-common-mode/g1_gt_slow_bound.json", "w"), indent=1, default=str)
