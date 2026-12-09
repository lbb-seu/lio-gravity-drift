"""E1-v2 pre-locked linear model of the VAG closed loop (author: Claude).

Per-axis small-signal model at scan rate T (10 Hz), derived from the code:
  e_k     : attitude error after the IESKF update (roll or pitch).
  IESKF   : C0 shows P_post/P_pre(rot) ~ 1e-4 -> the LiDAR fully re-determines attitude every scan
            (no memory), and the gravity row pulls it a fraction K_g toward the gravity measurement:
            e_k = K_g * y_k + n_k,  K_g = lam*gate/(1+lam*gate)  (laserMapping.cpp: w^2 = lam*info*gate).
  coupling: forced attitude change -> LiDAR-consistent position shift  p_err = kappa * e  (measured).
  velocity: pushPosterior  v_k = (p_k - p_{k-1})/T            -> kappa*(1-z^-1)/T
  slope   : LS slope over scans [k-W-d .. k-1-d]                -> SLOPE(z; W, d)
  tilt    : roll  phi_m = u_y = (f_y - a_y)/g  -> dphi_m  = -a_err_y/g ;  e_p,y = kappa_r e_phi
            pitch th_m = -u_x = -(f_x - a_x)/g -> dth_m  = +a_err_x/g ;  e_p,x = kappa_p e_th
            => signed gain  s*kappa = -kappa_r (roll), +kappa_p (pitch)
  Step C  : y_k = (1-a) y_{k-1} + a m_k                          -> LPF(z; alpha)
  Step D  : pure rotation, no phase.
  Loop    : L(z) = K_g * (s*kappa)/(g*T) * LPF(z) * SLOPE(z) * (1 - z^-1)
  drot    = (1 - z^-1) e ;  closed/open drot PSD ratio = |S|^2 = 1/|1-L|^2 (same exogenous input).
Calibration (only these, never the new runs): kappa from dp_upd-vs-drot regression on step1 L050 rep1-3
(per sequence, the W=5 operating point); gate mean from e1-v2/W5_reg vag_diag.csv (Beltway1); C0 P ratio.
Everything else is predicted.
"""
import json, sys, pathlib, hashlib
import numpy as np

T, G = 0.1, 9.81
OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("experiments/e1-v2/prelock")

def q2R(q):
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], -1),
                     np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], -1),
                     np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], -1)], 1)

def load(rd):
    st = np.genfromtxt(f"{rd}/states.csv", delimiter=",", invalid_raise=False)
    return st[np.isfinite(st[:, 109])]

def kappa(rd):
    st = load(rd); R = q2R(st[:, 38:42])
    dpb = np.einsum("nji,nj->ni", R, st[:, 35:38] - st[:, 9:12]); dr = st[:, 107:110]
    kr = np.polyfit(dr[:, 0], dpb[:, 1], 1)[0]   # dp_by / drot_x
    kp = np.polyfit(dr[:, 1], dpb[:, 0], 1)[0]   # dp_bx / drot_y
    return kr, kp

def slope_coeffs(W, d):
    # returns dict lag->coef for a_k = sum coef * v_{k-lag}, window scans k-W-d .. k-1-d
    lags = np.arange(1 + d, W + d + 1)          # k-1-d ... k-W-d
    tau = -(lags - lags.mean()) * T              # time relative to window centre (later scans positive)
    return lags, tau / np.sum(tau**2)

def L_of(f, W, d, lam, alpha, sk, gate):
    z = np.exp(1j * 2 * np.pi * f * T)
    Kg = lam * gate / (1 + lam * gate)
    lags, c = slope_coeffs(W, d)
    SL = sum(ci * z**(-int(l)) for l, ci in zip(lags, c))
    LPF = alpha / (1 - (1 - alpha) / z)
    return Kg * sk / (G * T) * LPF * SL * (1 - 1 / z)

def char_roots(W, d, lam, alpha, sk, gate):
    # 1 - L(z) = 0 ; multiply out: L = K * alpha * (1 - z^-1) * sum c z^-l / (1 - (1-a) z^-1)
    Kg = lam * gate / (1 + lam * gate); K = Kg * sk / (G * T)
    lags, c = slope_coeffs(W, d); n = int(lags.max()) + 2
    num = np.zeros(n + 1)                                   # coefficients of z^-i
    for l, ci in zip(lags, c):
        num[l] += K * alpha * ci; num[l + 1] -= K * alpha * ci
    den = np.zeros(n + 1); den[0] = 1; den[1] = -(1 - alpha)
    poly = den - num                                        # in z^-1
    return np.roots(poly[::-1][np.argmax(poly[::-1] != 0):][::-1] if False else poly)  # roots in z

def analyse(W, d, lam, alpha, sk, gate):
    f = np.linspace(0.05, 4.95, 981); Lf = L_of(f, W, d, lam, alpha, sk, gate); S2 = 1 / np.abs(1 - Lf)**2
    # roots of polynomial in w = z^-1 ; z = 1/w ; unstable if |z|>1 <=> |w|<1
    Kg = lam * gate / (1 + lam * gate); K = Kg * sk / (G * T)
    lags, c = slope_coeffs(W, d); n = int(lags.max()) + 1
    poly = np.zeros(n + 1); poly[0] = 1; poly[1] -= (1 - alpha)
    for l, ci in zip(lags, c):
        poly[l] -= K * alpha * ci; poly[l + 1] += K * alpha * ci
    w = np.roots(poly[::-1]); zmax = float(np.max(1 / np.abs(w))) if len(w) else 0.0
    i = int(np.argmax(S2)); m = (f > 0.3)
    # anti-resonance (|S|^2 < 1) bands
    return dict(peak_hz=float(f[i]), peak_S2=float(S2[i]), max_pole_radius=zmax, stable=bool(zmax < 1.0),
                S2_at={str(x): float(1 / abs(1 - L_of(np.array([x]), W, d, lam, alpha, sk, gate)[0])**2) for x in (1.25, 1.6, 2.1, 2.27, 2.9, 3.4)},
                min_S2_0p3_4p9=float(S2[m].min()), f_min_S2=float(f[m][np.argmin(S2[m])]))

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cal = {}
    for seq in ("Beltway1", "ParkingGarage1"):
        ks = np.array([kappa(f"outputs/step1/L050/{seq}/rep{r}") for r in (1, 2, 3)])
        cal[seq] = dict(kappa_roll=ks[:, 0].tolist(), kappa_pitch=ks[:, 1].tolist())
    dg = np.loadtxt("outputs/e1-v2/W5_reg/vag_diag.csv", delimiter=",")
    gate_bw = float(dg[dg[:, 1] == 1, 2].mean())
    cal["gate_mean_Beltway1"] = gate_bw
    cal["gate_ParkingGarage1_assumed"] = [0.90, 1.00]
    rng = np.random.default_rng(42); NMC = 400
    def draws(seq):
        kr = np.array(cal[seq]["kappa_roll"]); kp = np.array(cal[seq]["kappa_pitch"])
        # rep spread + 15 % systematic (single-op-point calibration of a closed-loop regression)
        dr = rng.choice(kr, NMC) * rng.normal(1, 0.15, NMC); dp = rng.choice(kp, NMC) * rng.normal(1, 0.15, NMC)
        gate = rng.normal(gate_bw, 0.03, NMC) if seq == "Beltway1" else rng.uniform(0.90, 1.00, NMC)
        return {"roll": -dr, "pitch": dp}, np.clip(gate, 0.5, 1.0)
    configs = []
    BW = "Beltway1"; PG = "ParkingGarage1"
    for W in (3, 5, 7, 9): configs.append((f"BW_W{W}", BW, W, 0, 0.5, 0.15, "retro" if True else "new"))
    configs += [("BW_W3_L015", BW, 3, 0, 0.15, 0.15, "retro"), ("BW_W9_L015", BW, 9, 0, 0.15, 0.15, "retro")]
    for d in (1, 2, 3): configs.append((f"BW_D{d}", BW, 5, d, 0.5, 0.15, "new"))
    for a in (0.05, 0.35, 1.0): configs.append((f"BW_A{int(a*100):03d}", BW, 5, 0, 0.5, a, "new"))
    for lam in (0.25, 0.35): configs.append((f"BW_W3_L{int(lam*100):03d}", BW, 3, 0, lam, 0.15, "new"))
    for W in (3, 5, 7, 9): configs.append((f"PG_W{W}", PG, W, 0, 0.5, 0.15, "new" if W != 5 else "retro"))
    res = {"calibration": cal, "model": __doc__, "configs": {}}
    for name, seq, W, d, lam, a, kind in configs:
        sk, gate = draws(seq); out = {"seq": seq, "W": W, "d": d, "lambda": lam, "alpha": a, "kind": kind}
        for ax in ("roll", "pitch"):
            rs = [analyse(W, d, lam, a, sk[ax][j], gate[j]) for j in range(NMC)]
            pk = np.array([r["peak_hz"] for r in rs]); h = np.array([r["peak_S2"] for r in rs])
            st = np.array([r["stable"] for r in rs]); zr = np.array([r["max_pole_radius"] for r in rs])
            fmin = np.array([r["f_min_S2"] for r in rs]); smin = np.array([r["min_S2_0p3_4p9"] for r in rs])
            q = lambda x: [float(np.percentile(x, 5)), float(np.median(x)), float(np.percentile(x, 95))]
            out[ax] = dict(peak_hz_p5_med_p95=q(pk), peak_S2_p5_med_p95=q(h), p_stable=float(st.mean()),
                           pole_radius_p5_med_p95=q(zr), antires_hz_p5_med_p95=q(fmin), antires_S2_p5_med_p95=q(smin))
        res["configs"][name] = out
    # lambda_crit for W=3 (median kappa, gate) by bisection on pole radius
    def lcrit(seq, ax, W=3):
        sk, gate = draws(seq); vals = []
        for j in range(0, NMC, 4):
            lo, hi = 0.01, 3.0
            if analyse(W, 0, hi, 0.15, sk[ax][j], gate[j])["stable"]: vals.append(np.inf); continue
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                (lo, hi) = (mid, hi) if analyse(W, 0, mid, 0.15, sk[ax][j], gate[j])["stable"] else (lo, mid)
            vals.append(hi)
        v = np.array(vals); return [float(np.percentile(v, 5)), float(np.median(v)), float(np.percentile(v, 95))]
    res["lambda_crit_W3"] = {ax: lcrit(BW, ax) for ax in ("roll", "pitch")}
    res["lambda_crit_W5"] = {ax: lcrit(BW, ax, 5) for ax in ("roll", "pitch")}
    p = OUT / "predictions.json"; p.write_text(json.dumps(res, indent=1))
    (OUT / "predictions.sha256").write_text(hashlib.sha256(p.read_bytes()).hexdigest() + "  predictions.json\n")
    for k, v in res["configs"].items():
        print(f"{k:12s} {v['kind']:5s} roll pk {v['roll']['peak_hz_p5_med_p95'][1]:.2f} [{v['roll']['peak_hz_p5_med_p95'][0]:.2f},{v['roll']['peak_hz_p5_med_p95'][2]:.2f}] S2 {v['roll']['peak_S2_p5_med_p95'][1]:8.1f} pst {v['roll']['p_stable']:.2f} | pitch pk {v['pitch']['peak_hz_p5_med_p95'][1]:.2f} [{v['pitch']['peak_hz_p5_med_p95'][0]:.2f},{v['pitch']['peak_hz_p5_med_p95'][2]:.2f}] S2 {v['pitch']['peak_S2_p5_med_p95'][1]:8.1f} pst {v['pitch']['p_stable']:.2f}")
    print("lambda_crit W3", res["lambda_crit_W3"], "W5", res["lambda_crit_W5"]); print("cal", {k: v for k, v in cal.items()})

if __name__ == "__main__":
    main()
