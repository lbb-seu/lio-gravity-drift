"""Bootstrap 95% CI for CO(W) = closed/open band power (E1-v2). Resamples Welch segments (blocks of 2 adjacent 50%-overlap segments). Author: Claude."""
import sys, json, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e1v2_verdict as V
rng = np.random.default_rng(0)
def segbp(runs, b, n=256):
    out = []
    for r in runs:
        x = V.drot(r); w = np.hanning(n); f = np.fft.rfftfreq(n, .1); m = (f >= b[0]) & (f <= b[1])
        for i in range(0, len(x) - n + 1, n // 2):
            s = x[i:i+n] - x[i:i+n].mean(0); out.append((np.abs(np.fft.rfft(s * w[:, None], axis=0))**2)[m].sum(0))
    return np.array(out)
def blocks(a): return [a[i:i+2] for i in range(0, len(a) - 1, 2)]
res = {}
for tag, C, O in (("BW", V.closed, V.opn), ("PG", V.pgc, V.pgo)):
    for k, b in V.B.items():
        c = blocks(segbp(C[k], b)); o = blocks(segbp(O[k], b)); bs = []
        for _ in range(4000):
            cc = np.concatenate([c[i] for i in rng.integers(0, len(c), len(c))]); oo = np.concatenate([o[i] for i in rng.integers(0, len(o), len(o))])
            bs.append(cc.mean(0) / oo.mean(0))
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0); res[f"{tag}_{k}"] = dict(lo=lo.round(2).tolist(), hi=hi.round(2).tolist())
        print(f"{tag} {k}: CO 95% CI roll [{lo[0]:.2f},{hi[0]:.2f}] pitch [{lo[1]:.2f},{hi[1]:.2f}]")
json.dump(res, open("/project/experiments/e1-v2/co_bootstrap.json", "w"), indent=1)
