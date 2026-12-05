"""E2 v5 verdict (Claude). Primary COMB (shared map) b - sig2_GT; sensitivity: minus SYN COMB baseline."""
import sys, json, csv, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
OUT = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    D = V.load(b + "M_GT_v4/registrations.csv", "real"); S = V.load(b + "CTRL_SYN_v4/registrations.csv", "ctrl_syn")
    U = V.load(b + "M_GT_uncorr_v4/registrations.csv", "real"); L = V.load(b + "M_LIO_v4/registrations.csv", "real")
    J = list(csv.DictReader(open(b + "gt_jitter_hydrogen.csv")))
    sig2 = {}
    for k, c in (("roll", "r_x"), ("pitch", "r_y")):
        x = np.array([float(r[c]) for r in J if not int(r["near_jump"])]); sig2[k] = float(np.var(x[np.isfinite(x)]) / 2)
    R = {"sigma2_GT_upper": sig2}
    for k, c in V.AX.items():
        raw = V.gamma_v5(D, S, c, sig2[k], "COMB", subtract_syn=False)
        sub = V.gamma_v5(D, S, c, sig2[k], "COMB", subtract_syn=True)
        c2 = V.gamma_v5(D, S, c, sig2[k], "COMB2", subtract_syn=False)
        full = V.gamma_stats(D, c, sig2[k], variant="COMB")
        P = V.partition_b(D, c); PL = V.partition_b(L, c); PU = V.partition_b(U, c)
        R[k] = dict(primary_raw=raw, sensitivity_syn_sub=sub, COMB2_raw=c2, A2=[full["A2_gammaN_top_minus_bottom"], full["A2_ci"]], median_N=full["median_N"],
                    N_eff=full["a"] / max(raw["b_real"] - sig2[k], 1e-30), ladder={v: P[v]["b"] for v in ("RAND_half", "COMB", "COMB2", "SPLIT_LR", "SPLIT_NF", "SPLIT_TB") if v in P},
                    A4_uncorr_over_corr=PU["COMB"]["b"] / P["COMB"]["b"], M_LIO_b_COMB=PL["COMB"]["b"], M_LIO_b_COMB_diff=PL["COMB"]["b_diff"], split=V.split_stats(D, c))
    OUT[s] = R
json.dump(OUT, open("/project/experiments/e2-common-mode/verdict_v5.json", "w"), indent=1)
lo = lambda s, k, q: OUT[s][k][q]["ci"][0]; hi = lambda s, k, q: OUT[s][k][q]["ci"][1]
cells = [(s, k) for s in OUT for k in ("roll", "pitch")]
sup = all(lo(s, k, q) >= 10 for s, k in cells for q in ("primary_raw", "sensitivity_syn_sub")) and all(OUT[s][k]["A2"][1] and OUT[s][k]["A2"][1][0] > 0 for s, k in cells)
fal = all(hi(s, k, q) < 4 for s, k in cells for q in ("primary_raw", "sensitivity_syn_sub"))
print("VERDICT:", "SUPPORT" if sup else "FALSIFIED" if fal else "PARTIAL")
for s, k in cells:
    r = OUT[s][k]; f = lambda q: "%.2f [%.2f, %.2f]" % (r[q]["gamma2000"], *r[q]["ci"])
    print(f"{s:15s} {k:5s} raw {f('primary_raw')} | syn-sub {f('sensitivity_syn_sub')} | COMB2 {f('COMB2_raw')} | N_eff {r['N_eff']:.0f} medN {r['median_N']:.0f} | A2 {r['A2'][0]:.2f} {np.round(r['A2'][1],2).tolist() if r['A2'][1] else None}")
    print("      ladder b:", {v: "%.1e" % x for v, x in r["ladder"].items()}, "| A4 uncorr/corr %.2f" % r["A4_uncorr_over_corr"], "| M_LIO b %.1e (diff %.1e)" % (r["M_LIO_b_COMB"], r["M_LIO_b_COMB_diff"]), "| sig2GT %.1e" % OUT[s]["sigma2_GT_upper"][k])
    print("      split:", {v: (round(d["gamma_split"], 2), [round(x, 2) for x in d["ci"]]) for v, d in r["split"].items()})
