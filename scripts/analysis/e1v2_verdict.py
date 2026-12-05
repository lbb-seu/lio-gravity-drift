"""E1-v2 verdict per experiments/e1-v2/prelock/criteria.json (author: Claude). Metrics exactly as pre-registered."""
import json, numpy as np, pathlib
P = pathlib.Path("/project/outputs"); E = P / "e1-v2"; W1 = P / "e1-window"; S1 = P / "step1"
def drot(rd):
    st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
    return st[20:, 107:109]
def welch(x, n=256, fs=10.0):
    h = n // 2; w = np.hanning(n); s = [x[i:i+n] - x[i:i+n].mean() for i in range(0, len(x) - n + 1, h)]
    return np.fft.rfftfreq(n, 1 / fs), np.mean([np.abs(np.fft.rfft(q * w))**2 for q in s], 0)
def psd(runs):  # mean PSD over runs, per axis
    Ps = [np.stack([welch(drot(r)[:, j])[1] for j in (0, 1)]) for r in runs]
    return welch(np.zeros(2300))[0], np.mean(Ps, 0)
def bp(f, P, b): m = (f >= b[0]) & (f <= b[1]); return P[:, m].sum(1)
def prom(f, P, b):
    m = (f >= b[0]) & (f <= b[1]); s = ((f >= b[0] - .5) & (f <= b[0] - .2)) | ((f >= b[1] + .2) & (f <= b[1] + .5))
    return P[:, m].max(1) / np.median(P[:, s], 1)
def gpk(f, P): m = (f >= 0.8) & (f <= 4.8); return f[m][np.argmax(P[:, m], 1)]
def ev(rd):
    e = json.load(open(rd / "eval.json")); d = np.degrees(np.abs(drot(rd))).max()
    return dict(tilt_drift_max=e["tilt_drift_max_deg"], max_drot=float(d), rpe=json.load(open(rd / "official_metrics.json")).get("rpe_100m_m") if (rd / "official_metrics.json").exists() else None,
                z=e["yaw4dof_z_rmse_m"], xy=e["yaw4dof_xy_rmse_m"])
B = {"W3": (3.0, 3.6), "W5": (1.95, 2.35), "W7": (1.45, 1.80), "W9": (1.10, 1.45)}
closed = {"W3": [W1 / "W3", E / "W3_r2", E / "W3_r3"], "W5": [W1 / "W5"], "W7": [W1 / "W7", E / "W7_r2", E / "W7_r3"], "W9": [W1 / "W9", W1 / "W9_rep2", W1 / "W9_rep3"]}
opn = {"W3": [E / "O_W3"], "W5": [E / "O_W5_a", E / "O_W5_b"], "W7": [E / "O_W7"], "W9": [E / "O_W9"]}
pgc = {"W3": [E / "PG_W3"], "W5": [S1 / "L050/ParkingGarage1/rep1"], "W7": [E / "PG_W7"], "W9": [E / "PG_W9"]}
pgo = {k: [E / f"PG_O_{k}"] for k in B}
R = {}; fmt = lambda a: "/".join(f"{x:.2f}" for x in a)
print("== C1/O1 CO(W) closed/open band power (roll/pitch); C2/O2 open prom; closed & open global peaks")
for k in B:
    f, Pc = psd(closed[k]); _, Po = psd(opn[k]); co = bp(f, Pc, B[k]) / bp(f, Po, B[k])
    R[k] = dict(CO=co.tolist(), open_prom=prom(f, Po, B[k]).tolist(), closed_prom=prom(f, Pc, B[k]).tolist(), closed_pk=gpk(f, Pc).tolist(), open_pk=gpk(f, Po).tolist())
    print(f"BW {k}: CO {fmt(co)} | open prom {fmt(prom(f,Po,B[k]))} closed prom {fmt(prom(f,Pc,B[k]))} | pk closed {fmt(gpk(f,Pc))} open {fmt(gpk(f,Po))}")
print("== C6 PG1")
for k in B:
    f, Pc = psd(pgc[k]); _, Po = psd(pgo[k]); co = bp(f, Pc, B[k]) / bp(f, Po, B[k])
    R["PG_" + k] = dict(CO=co.tolist(), open_prom=prom(f, Po, B[k]).tolist(), closed_pk=gpk(f, Pc).tolist(), open_pk=gpk(f, Po).tolist())
    print(f"PG {k}: CO {fmt(co)} | open prom {fmt(prom(f,Po,B[k]))} | pk closed {fmt(gpk(f,Pc))} open {fmt(gpk(f,Po))}")
print("== C3/O3 delay peaks (d=0 ref = e1-window W5)")
for name in ("W5_d0", "D1", "D2", "D3"):
    rd = W1 / "W5" if name == "W5_d0" else E / name; f, P = psd([rd]); R[name] = dict(pk=gpk(f, P).tolist())
    print(name, "global pk", fmt(gpk(f, P)), "| band2.1 prom", fmt(prom(f, P, B["W5"])))
print("== C4 NV_W5, C5 G vs O")
f, P = psd([E / "NV_W5"]); print("NV_W5 prom[1.95,2.35]", fmt(prom(f, P, B["W5"])), "pk", fmt(gpk(f, P)))
f, Pg = psd([E / "G_W5_DIAGNOSTIC_ONLY_GT"]); _, Po = psd(opn["W5"]); print("G/O band power ratio", fmt(bp(f, Pg, B["W5"]) / bp(f, Po, B["W5"])))
print("== exploratory: alpha, lambda, stability")
for name in ("A005", "A035", "A100", "OA005", "OA035", "OA100", "W3_L025", "W3_L035", "PG_W3", "S_W5"):
    rd = E / name; f, P = psd([rd]); e = ev(rd)
    print(f"{name:8s} pk {fmt(gpk(f,P))} | tilt_drift_max {e['tilt_drift_max']:.2f} max|drot| {e['max_drot']:.3f} | Z {e['z']:.3f} XY {e['xy']:.3f} RPE {e['rpe']}")
for a in ("005", "035", "100"):
    f, Pc = psd([E / f"A{a}"]); _, Po = psd([E / f"OA{a}"]); r = Pc / Po; m = (f >= .8) & (f <= 4.8)
    print(f"alpha {a}: closed/open ratio peak {fmt(f[m][np.argmax(r[:, m], 1)])} value {fmt(r[:, m].max(1))}")
json.dump(R, open("/project/experiments/e1-v2/verdict_numbers.json", "w"), indent=1)
