import sys, numpy as np
for sid in sys.argv[1:]:
    D = np.genfromtxt(f"outputs/blind/{sid}/IEV2/rep1/ie_diag.csv", delimiter=",", names=True)
    th = np.degrees(np.hypot(D["theta_x"], D["theta_y"])); t = D["elapsed_s"]
    dth = np.degrees(np.hypot(np.diff(D["theta_x"]), np.diff(D["theta_y"])))
    big = np.argsort(-dth)[:6]
    print(f"{sid:15s} |Θ| P50 {np.percentile(th,50):.2f} P90 {np.percentile(th,90):.2f} max {th.max():.2f}@{t[np.argmax(th)]:.0f}s | path-sum |ΔΘ| {dth.sum():.1f}° | biggest steps", [(round(float(t[i]),0), round(float(dth[i]),2)) for i in sorted(big)])
