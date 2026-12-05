"""G4 (v6 locked) + G7 (descriptive): b_hat retention under ablations vs v4 baseline (same frames)."""
import sys, json, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
out = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s; B = V.load(b + "M_GT_v4/registrations.csv", "real")
    for k, var in (("FREEZE", "COMB"), ("CORNER", "COMB"), ("IH", "COMB_IH"), ("V025", "COMB"), ("ST", "COMB_ST"), ("ST", "SPLIT_LR_ST"), ("ST", "SPLIT_NF_ST")):
        X = V.load(b + f"M_GT_{k}_v6/registrations.csv", "real"); base_var = var.replace("_ST", "").replace("_IH", "")
        for ax, c in V.AX.items():
            fx, Ex = V.matrix(X, var, ["A", "B"], c); fb, Eb = V.matrix(B, base_var, ["A", "B"], c)
            common = np.intersect1d(fx, fb); ix = np.isin(fx, common); ib = np.isin(fb, common)
            bx, bb = V.b_hat(Ex[ix]), V.b_hat(Eb[ib]); ret = bx / bb
            # block bootstrap of the ratio (paired, 50-scan blocks)
            n = len(common); bl = [np.arange(i, min(i + 10, n)) for i in range(0, n, 10)]; rng = np.random.default_rng(7); rs = []
            for _ in range(2000):
                idx = np.concatenate([bl[j] for j in rng.integers(0, len(bl), len(bl))]); rs.append(V.b_hat(Ex[ix][idx]) / V.b_hat(Eb[ib][idx]))
            ci = np.percentile(rs, [2.5, 97.5]).tolist()
            verdict = "" if k == "ST" else ("physical_remains" if ret >= 0.5 else "algorithmic" if ret < 0.3 else "mixed")
            out[f"{s}/{k}/{var}/{ax}"] = dict(b_ablate=bx, b_base=bb, retention=ret, ci=ci, n=int(n), verdict=verdict)
            print(f"{s:15s} {k:6s} {var:11s} {ax:5s} b {bx:.2e} / base {bb:.2e} = {ret:5.2f} [{ci[0]:.2f}, {ci[1]:.2f}] n={n} {verdict}")
json.dump(out, open("/project/experiments/e2-common-mode/g4_g7_ablation.json", "w"), indent=1)
