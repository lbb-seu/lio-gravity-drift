import sys, numpy as np
dph = 180/np.pi*3600
for sid in sys.argv[1:]:
    print("===", sid)
    for mode in ["IEV2", "IEV2_cold", "IEV2_noTheta"]:
        try: D = np.genfromtxt(f"outputs/blind/{sid}/{mode}/rep1/ie_diag.csv", delimiter=",", names=True)
        except Exception: continue
        t = D["elapsed_s"]; T = t[-1]
        pts = [0.5, 1, 2, 5, 10, 30, 60, 120, 300, T*0.5, T]
        s = []
        for x in pts:
            k = np.argmin(abs(t - x))
            s.append(f"{x:.0f}:{D['b_gz'][k]*dph:+.1f}(σ{np.sqrt(max(D['P_17'][k],0))*dph:.1f})")
        stat = np.hypot(D["v_x"], D["v_y"]) < 0.05
        print(f"{mode:12s} b_gz[°/h] ", " ".join(s), f"| static frac {stat.mean():.2f} first-move t {t[np.argmax(~stat)]:.1f}s")
    # C0 b_gz from states.csv
    import csv
    for mode in ["C0"]:
        f = f"outputs/blind/{sid}/{mode}/rep1/states.csv"
        h = open(f).readline().strip().split(",")
        A = np.genfromtxt(f, delimiter=",", skip_header=1)
        cols = [i for i, n in enumerate(h) if "bg" in n.lower() or "gyr" in n.lower()]
        if len(cols) >= 3:
            c = cols[2]; t = A[:, 0] - A[0, 0]
            print("C0 cols", [h[i] for i in cols[:3]], " b_gz:", " ".join(f"{x:.0f}:{A[np.argmin(abs(t-x)), c]*dph:+.1f}" for x in [1, 10, 60, 120, 300, t[-1]/2, t[-1]]))
        else:
            print("C0 header", h[:30])
