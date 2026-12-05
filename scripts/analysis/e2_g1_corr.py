"""G1 direct test (POST-LOCK, diagnostic): does the shared component m_k=(e_A+e_B)/2 (COMB, step-1 M_GT) track the
GT-vs-gyro residual over [k-tau, k]? If GT slow error drives b, |corr| should be high. Also 5-frame differenced."""
import sys, csv, json, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
out = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    D = V.load(b + "M_GT_step1_v6/registrations.csv", "real")
    R = [r for r in csv.DictReader(open(b + "gt_slow_bound_h.csv")) if not int(r["crosses_jump"])]
    for ax, c, rc in (("roll", "e_roll", "r_x"), ("pitch", "e_pitch", "r_y")):
        fr, E = V.matrix(D, "COMB", ["A", "B"], c); m = dict(zip(fr, E.mean(1)))
        for tau in (5, 20, 50, 100, 300):
            rr = {int(r["frame_idx"]) + tau: float(r[rc]) for r in R if int(r["tau_frames"]) == tau}
            f = [x for x in fr if x in rr]; a = np.array([m[x] for x in f]); g = np.array([rr[x] for x in f])
            ok = np.isfinite(g); a, g = a[ok], g[ok]; cc = np.corrcoef(a, g)[0, 1]
            fa = dict(zip(np.array(f)[ok], zip(a, g))); d = [(fa[x][0] - fa[x - 5][0], fa[x][1] - fa[x - 5][1]) for x in np.array(f)[ok] if x - 5 in fa]
            d = np.array(d); cd = np.corrcoef(d[:, 0], d[:, 1])[0, 1]
            slope = np.cov(a, g)[0, 1] / np.var(g); expl = cc ** 2 * np.var(a)
            out[f"{s}/{ax}/{tau}"] = dict(corr=float(cc), corr_diff5=float(cd), slope=float(slope), var_m=float(np.var(a)), var_explained=float(expl), n=int(len(a)))
            print(f"{s:15s} {ax:5s} tau {tau:3d}: corr {cc:+.2f} (diff5 {cd:+.2f}) slope {slope:+.2f} | sd m {np.degrees(np.sqrt(np.var(a))):.4f} sd r {np.degrees(np.std(g)):.4f} deg | R2 {cc**2:.2f} n={len(a)}")
json.dump(out, open("/project/experiments/e2-common-mode/g1_corr.json", "w"), indent=1)
