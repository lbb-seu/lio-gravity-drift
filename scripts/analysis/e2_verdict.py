"""E2 verdict (author: Claude). Implements experiments/e2-common-mode/prelock/DESIGN.md + ANALYSIS_PLAN.md.
Usage: python3 e2_verdict.py --run <registrations.csv> [--syn <csv>] [--pos <csv>] [--jitter <csv>] [--uncorr <csv>] --tag <name> --out <json>
All statistics are computed on rows with failed==0 and converged==1; frames flagged gt_jump_pm2 are dropped; low-speed frames dropped (reported separately)."""
import argparse, csv, json, numpy as np
AX = {"roll": "e_roll", "pitch": "e_pitch"}
BLOCK = 10; NB = 4000; N0 = 2000.0; rng = np.random.default_rng(20261205)  # BLOCK: 10 sampled frames = 50 scans (DESIGN 50-frame blocks)

def load(path, data_mode=None, keep_low_speed=False):
    rows = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            if data_mode and r["data_mode"] != data_mode: continue
            if int(r["failed"]) or int(r["is_gt_jump_pm2"]): continue  # v3: convergence is diagnostic only
            if int(r["is_low_speed"]) and not keep_low_speed: continue
            rows.setdefault((r["variant"], r["subset_id"]), {})[int(r["frame_idx"])] = r
    return rows

def matrix(rows, variant, ids, col):
    frames = sorted(set.intersection(*[set(rows.get((variant, i), {})) for i in ids])) if ids else []
    E = np.array([[float(rows[(variant, i)][f][col]) for i in ids] for f in frames]) if frames else np.zeros((0, len(ids)))
    return np.array(frames), E

def ids_of(rows, variant, prefix=""):
    return sorted({sid for (v, sid) in rows if v == variant and sid.startswith(prefix)})

def b_hat(E, diff=False):
    """mean over pairs i!=j of cross-frame covariance; diff=True uses lag-1 (sampled) differences, /2."""
    X = np.diff(E, axis=0) if diff else E
    X = X - X.mean(0); n = X.shape[1]; C = X.T @ X / (len(X) - 1)
    off = C[~np.eye(n, dtype=bool)].mean(); return off / 2 if diff else off

def b_robust(E):
    """robust pairwise covariance: (s(x+y)^2 - s(x-y)^2)/4 with MAD scale, averaged over pairs."""
    X = E - np.median(E, 0); n = X.shape[1]; mad = lambda z: (np.median(np.abs(z - np.median(z))) / 0.6745)**2; v = []
    for i in range(n):
        for j in range(i + 1, n): v.append((mad(X[:, i] + X[:, j]) - mad(X[:, i] - X[:, j])) / 4)
    return float(np.mean(v))

def a_hat(rows, col):
    """per-point independent variance from same-frame RAND half subsets: a_k=(m_k/2)(e0-e1)^2 (GT cancels)."""
    f, E = matrix(rows, "RAND", ["mhalf_k0", "mhalf_k1"], col)
    m = np.array([float(rows[("RAND", "mhalf_k0")][x]["n_eff"]) for x in f])
    return f, (m / 2) * (E[:, 0] - E[:, 1])**2, m * 2  # per-frame a_k and N_k(approx)

def blocks(n): return [np.arange(i, min(i + BLOCK, n)) for i in range(0, n, BLOCK)]

def gamma_stats(rows, col, sig2_gt=0.0, variant="COMB_OE"):
    ids = ids_of(rows, variant); fb, E = matrix(rows, variant, ids, col)
    fa, ak, Nk = a_hat(rows, col); amap = dict(zip(fa, ak)); keep = np.array([x in amap for x in fb])
    fb, E = fb[keep], E[keep]; A = np.array([amap[x] for x in fb]); N = np.array([dict(zip(fa, Nk))[x] for x in fb])
    def g(idx):
        b = b_hat(E[idx]) - sig2_gt; a = A[idx].mean(); return 1 + N0 * b / a, b, a
    g0, b0, a0 = g(np.arange(len(fb))); bl = blocks(len(fb)); bs = []
    for _ in range(NB):
        idx = np.concatenate([bl[i] for i in rng.integers(0, len(bl), len(bl))]); bs.append(g(idx)[0])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    # A2: gamma vs N tertiles (top - bottom), block bootstrap
    o = np.argsort(N, kind="stable"); t = len(N) // 3; lowi, topi = np.sort(o[:t]), np.sort(o[-t:])  # rank tertiles (ties safe)
    gN = lambda idx: 1 + N[idx].mean() * (b_hat(E[idx]) - sig2_gt) / A[idx].mean()
    d0 = gN(topi) - gN(lowi); ds = []
    for _ in range(1000):
        idx = np.concatenate([bl[i] for i in rng.integers(0, len(bl), len(bl))]); lo_i = idx[np.isin(idx, lowi)]; tp_i = idx[np.isin(idx, topi)]
        if len(lo_i) > 10 and len(tp_i) > 10: ds.append(gN(tp_i) - gN(lo_i))
    return dict(n_frames=int(len(fb)), b=float(b0), b_diff=float(b_hat(E, True) - sig2_gt), a=float(a0), a_robust=float(np.median(A) / 0.4549),
                gamma2000=float(g0), ci=[float(lo), float(hi)], N_eff=float(a0 / b0) if b0 > 0 else None, median_N=float(np.median(N)),
                A2_gammaN_top_minus_bottom=float(d0), A2_ci=[float(x) for x in np.percentile(ds, [2.5, 97.5])] if ds else None)

def split_stats(rows, col):
    out = {}
    for v in ("SPLIT_LR", "SPLIT_NF", "SPLIT_TB"):
        f, E = matrix(rows, v, ["A", "B", "A1", "A2", "B1", "B2"], col)
        if len(f) < 20: continue
        VA = (E[:, 2] - E[:, 3])**2 / 4; VB = (E[:, 4] - E[:, 5])**2 / 4; D = E[:, 0] - E[:, 1]
        gs = lambda idx: np.var(D[idx], ddof=1) / (VA[idx] + VB[idx]).mean()
        bl = blocks(len(f)); bs = [gs(np.concatenate([bl[i] for i in rng.integers(0, len(bl), len(bl))])) for _ in range(NB)]
        out[v] = dict(gamma_split=float(gs(np.arange(len(f)))), ci=[float(x) for x in np.percentile(bs, [2.5, 97.5])])
    return out

def partition_b(rows, col):
    out = {}
    for v in ("COMB", "COMB_OE", "COMB2", "COMB2_OE", "SECT", "SECT_OE", "FIXASSOC", "SPLIT_LR", "SPLIT_NF", "SPLIT_TB"):
        ids = ["A", "B"] if (v.startswith("COMB") or v.startswith("SPLIT")) else ids_of(rows, v); f, E = matrix(rows, v, ids, col)
        if len(f) > 20: out[v] = dict(b=float(b_hat(E)), b_diff=float(b_hat(E, True)), b_robust=float(b_robust(E)), n=int(len(f)))
    ids = ids_of(rows, "RAND", "mhalf"); f, E = matrix(rows, "RAND", ids, col)
    if len(f) > 20: out["RAND_half"] = dict(b=float(b_hat(E)), n=int(len(f)))
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--run"); ap.add_argument("--syn"); ap.add_argument("--pos", nargs="*", default=[])
    ap.add_argument("--jitter"); ap.add_argument("--uncorr"); ap.add_argument("--tag", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--real-mode", default="real"); ap.add_argument("--syn-mode", default="syn"); ap.add_argument("--pos-mode", default="pos")
    a = ap.parse_args(); R = {"tag": a.tag}
    sig2 = {k: 0.0 for k in AX}
    if a.jitter:  # upper bound of white GT attitude error variance: Var(r)/2 (gyro noise makes it an upper bound)
        with open(a.jitter) as fh: J = list(csv.DictReader(fh))
        for k, c in (("roll", "r_x"), ("pitch", "r_y")):
            cc = c if c in J[0] else {"r_x": "diff_roll_rad", "r_y": "diff_pitch_rad"}[c]  # Hydrogen / Neon column names
            x = np.array([float(r[cc]) for r in J if not int(r.get("is_gt_jump_pm2", r.get("near_jump", 0)) or 0) and not (436 <= int(r["frame_idx"]) <= 442 or 483 <= int(r["frame_idx"]) <= 489)]); x = x[np.isfinite(x)]
            sig2[k] = float(np.var(x) / 2)
        R["sigma2_GT_upper"] = sig2
    if a.syn:
        S = load(a.syn, a.syn_mode); R["CTRL_SYN"] = {k: gamma_stats(S, c) for k, c in AX.items()}; R["CTRL_SYN_partitions"] = {k: partition_b(S, c) for k, c in AX.items()}
        R["CTRL_SYN_pass"] = all(R["CTRL_SYN"][k]["ci"][1] < 1.3 for k in AX)
    if a.pos:
        bsyn = {k: partition_b(load(a.syn, a.syn_mode), c)["COMB_OE"]["b"] for k, c in AX.items()} if a.syn else {k: 0 for k in AX}
        R["CTRL_POS"] = []
        for p in a.pos:
            P = load(p, None); rec = {}  # each POS file holds one injection level
            for k, c in AX.items():
                inj = np.array([float(r["inj_" + k]) for r in P[("COMB_OE", "A")].values()])
                rec[k] = dict(b_recovered=partition_b(P, c)["COMB_OE"]["b"] - bsyn[k], inj_var=float(np.var(inj)))
                rec[k]["rel_err"] = abs(rec[k]["b_recovered"] / rec[k]["inj_var"] - 1)
            R["CTRL_POS"].append(dict(file=p, **rec))
        R["CTRL_POS_pass"] = all(x[k]["rel_err"] < 0.15 for x in R["CTRL_POS"] for k in AX)
    if a.run:
        D = load(a.run, a.real_mode)
        R["primary"] = {k: gamma_stats(D, c, sig2[k]) for k, c in AX.items()}
        R["primary_no_gt_subtraction"] = {k: gamma_stats(D, c, 0.0)["gamma2000"] for k, c in AX.items()}
        R["partitions"] = {k: partition_b(D, c) for k, c in AX.items()}
        R["A5_split"] = {k: split_stats(D, c) for k, c in AX.items()}
        if a.uncorr:
            U = load(a.uncorr, a.real_mode); R["A4_b_uncorr_over_corr"] = {k: partition_b(U, c)["COMB_OE"]["b"] / R["partitions"][k]["COMB_OE"]["b"] for k, c in AX.items()}
    json.dump(R, open(a.out, "w"), indent=1); print(json.dumps(R, indent=1)[:4000])

# ---------------- v5 (Claude): primary = COMB with synthetic-baseline subtraction ----------------
def gamma_v5(rows_real, rows_syn, col, sig2_gt, variant="COMB", subtract_syn=True):
    """gamma2000 = 1 + 2000*(b_real - b_syn - sig2_GT)/a_real ; joint block bootstrap over real and synthetic frames."""
    fr, Er = matrix(rows_real, variant, ["A", "B"], col); fa, ak, _ = a_hat(rows_real, col)
    am = dict(zip(fa, ak)); keep = np.array([x in am for x in fr]); fr, Er = fr[keep], Er[keep]; A = np.array([am[x] for x in fr])
    fs, Es = matrix(rows_syn, variant, ["A", "B"], col)
    def g(ir, is_):
        bs = b_hat(Es[is_]) if subtract_syn else 0.0
        return 1 + N0 * (b_hat(Er[ir]) - bs - sig2_gt) / A[ir].mean()
    g0 = g(np.arange(len(fr)), np.arange(len(fs))); blr, bls = blocks(len(fr)), blocks(len(fs)); out = []
    for _ in range(NB):
        ir = np.concatenate([blr[i] for i in rng.integers(0, len(blr), len(blr))])
        is_ = np.concatenate([bls[i] for i in rng.integers(0, len(bls), len(bls))]); out.append(g(ir, is_))
    lo, hi = np.percentile(out, [2.5, 97.5])
    return dict(gamma2000=float(g0), ci=[float(lo), float(hi)], b_real=float(b_hat(Er)), b_syn=float(b_hat(Es)) if subtract_syn else 0.0,
                a=float(A.mean()), n_real=int(len(fr)), n_syn=int(len(fs)))
