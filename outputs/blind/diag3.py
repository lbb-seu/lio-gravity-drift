import sys, pathlib, numpy as np
sid, a, b = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
D = np.genfromtxt(f"outputs/blind/{sid}/IEV2/rep1/ie_diag.csv", delimiter=",", names=True)
t = D["elapsed_s"]
m = (t >= a) & (t <= b)
dph = 180/np.pi*3600
for k in np.where(m)[0][::5]:
    v = np.hypot(D["v_x"][k], D["v_y"][k])
    print(f"{t[k]:6.1f} v{v:5.2f} gate{int(D['gate'][k])} feat{int(D['effct_feat_num'][k]):5d} Θ[{np.degrees(D['theta_x'][k]):+.2f},{np.degrees(D['theta_y'][k]):+.2f}] bg[{D['b_gx'][k]*dph:+6.1f},{D['b_gy'][k]*dph:+6.1f},{D['b_gz'][k]*dph:+6.1f}] innov_pre[{np.degrees(D['innov_pre_x'][k]):+.3f},{np.degrees(D['innov_pre_y'][k]):+.3f}] ds{D['ds'][k]:.2f}")
