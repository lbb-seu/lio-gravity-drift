"""G5 (v6 locked): b_hat on frames >=700 with calibration from first 20% (frames 300-695) vs full-sequence calibration."""
import sys, csv, json, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
out = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    F = V.load(b + "M_GT_v4/registrations.csv", "real"); F = {k: {f: r for f, r in d.items() if f >= 700} for k, d in F.items()}
    H = V.load(b + "M_GT_holdcal_v6/registrations.csv", "real")
    for ax, c in V.AX.items():
        bf, bh = V.partition_b(F, c)["COMB"]["b"], V.partition_b(H, c)["COMB"]["b"]; dev = bh / bf - 1
        rf = V.gamma_v5(F, F, c, 0.0, "COMB", False); rh = V.gamma_v5(H, H, c, 0.0, "COMB", False)
        v = "no_overfit" if abs(dev) < 0.25 else "overfit" if (bh / bf > 2 or bf / bh > 2) else "inconclusive"
        out[f"{s}/{ax}"] = dict(b_fullcal=bf, b_holdcal=bh, rel_dev=dev, gamma_fullcal=[rf["gamma2000"], rf["ci"]], gamma_holdcal=[rh["gamma2000"], rh["ci"]], verdict=v)
        print(f"{s:15s} {ax:5s} b full-cal {bf:.2e} hold-cal {bh:.2e} (dev {dev:+.0%}) -> {v} | gamma2000 {rf['gamma2000']:.2f} vs {rh['gamma2000']:.2f} [{rh['ci'][0]:.2f},{rh['ci'][1]:.2f}]")
json.dump(out, open("/project/experiments/e2-common-mode/g5_holdout.json", "w"), indent=1)
