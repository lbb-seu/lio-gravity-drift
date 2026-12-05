"""G3 (v6 locked 21:30:10): temporal correlation of the shared component from step-1 M_GT runs.
C(m) = sym. cross-lag covariance Cov(e_A[k], e_B[k+m]) -> Cov(beta_k, beta_k+m) (independent parts uncorrelated across A/B).
tau_int(W) = 1 + 2 sum_{m=1}^{W-1} (1-m/W) rho(m); Gamma_locked = gamma_N * tau_int ; Gamma_exact = 1 + (gamma_N - 1) tau_int.
gamma_N uses N = per-frame matched points of FULL (median). Block bootstrap: 300-frame blocks.
Also G6 phase check: v5 primary gamma2000 (raw, COMB) on frames with (f-300) % 5 == p, p = 0..4 (p=0 = v5 phase)."""
import sys, json, csv, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
W = 50; BL = 300; NB = 2000; rng = np.random.default_rng(20261206); out = {}
def stats(fr, A, B, a, N, b0_sig):
    """returns gamma_N, tau_int, Gamma_locked, Gamma_exact from frame-indexed arrays"""
    ia = {f: i for i, f in enumerate(fr)}; A = A - A.mean(); B = B - B.mean(); C = np.zeros(W)
    for m in range(W):
        s, n = 0.0, 0
        for i, f in enumerate(fr):
            j = ia.get(f + m)
            if j is not None: s += A[i] * B[j] + (A[j] * B[i] if m else 0); n += 2 if m else 1
        C[m] = s / max(n, 1)
    b = C[0] - b0_sig; rho = C / C[0]
    tau = 1 + 2 * sum((1 - m / W) * rho[m] for m in range(1, W))
    gN = 1 + N * b / a
    return gN, tau, gN * tau, 1 + (gN - 1) * tau, rho
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    D = V.load(b + "M_GT_step1_v6/registrations.csv", "real")
    J = list(csv.DictReader(open(b + "gt_jitter_hydrogen.csv")))
    for k, c in V.AX.items():
        x = np.array([float(r["r_x" if k == "roll" else "r_y"]) for r in J if not int(r["near_jump"])]); sig2 = float(np.var(x[np.isfinite(x)]) / 2)
        fr, E = V.matrix(D, "COMB", ["A", "B"], c); fa, ak, _ = V.a_hat(D, c); am = dict(zip(fa, ak))
        keep = np.array([f in am for f in fr]); fr, E = fr[keep], E[keep]; ak = np.array([am[f] for f in fr])
        fN, EN = V.matrix(D, "FULL", ["full"], c); N = float(np.median([float(D[("FULL", "full")][f]["n_eff"]) for f in fN]))
        g = stats(fr, E[:, 0], E[:, 1], ak.mean(), N, sig2)
        nblk = int(np.ceil((fr[-1] - fr[0] + 1) / BL)); bid = (fr - fr[0]) // BL; bs = []
        for _ in range(NB):
            pick = rng.integers(0, nblk, nblk); idx, ff = [], []
            for n_, p in enumerate(pick):
                sel = np.where(bid == p)[0]; idx.append(sel); ff.append(fr[sel] - p * BL + n_ * (BL + W))  # keep blocks separated
            idx = np.concatenate(idx); ff = np.concatenate(ff)
            if len(idx) < 50: continue
            bs.append(stats(ff, E[idx, 0], E[idx, 1], ak[idx].mean(), N, sig2)[:4])
        bs = np.array(bs); ci = lambda j: [float(np.percentile(bs[:, j], 2.5)), float(np.percentile(bs[:, j], 97.5))]
        ph = {}
        for p in range(5):
            Dp = {key: {f: r for f, r in d.items() if (f - 300) % 5 == p} for key, d in D.items()}
            r = V.gamma_v5(Dp, Dp, c, sig2, "COMB", subtract_syn=False); ph[p] = [r["gamma2000"], r["ci"]]
        out[f"{s}/{k}"] = dict(n_frames=int(len(fr)), N_match=N, gamma_N=[g[0], ci(0)], tau_int_W50=[g[1], ci(1)],
                               Gamma_locked=[g[2], ci(2)], Gamma_exact=[g[3], ci(3)], rho=[float(v) for v in g[4][[1, 2, 5, 10, 20, 49]]], phase_gamma2000=ph)
        o = out[f"{s}/{k}"]; f = lambda q: "%.2f [%.2f, %.2f]" % (o[q][0], *o[q][1])
        print(f"{s:15s} {k:5s} n={len(fr)} N={N:.0f} | gamma_N {f('gamma_N')} | tau_int {f('tau_int_W50')} | Gamma_locked {f('Gamma_locked')} | Gamma_exact {f('Gamma_exact')}")
        print("      rho(1,2,5,10,20,49):", np.round(o["rho"], 2).tolist(), "| phase gamma2000:", {p: "%.2f [%.2f,%.2f]" % (v[0], *v[1]) for p, v in ph.items()})
json.dump(out, open("/project/experiments/e2-common-mode/g3_temporal.json", "w"), indent=1)
