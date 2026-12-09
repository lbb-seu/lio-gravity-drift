import sys, numpy as np
for rd in sys.argv[1:]:
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
    g = st[:, 35+16:35+19]; t = st[:, 1] - st[0, 1]
    g0 = g[0] / np.linalg.norm(g[0])
    ang = np.degrees(np.arccos(np.clip(g @ g0 / np.linalg.norm(g, axis=1), -1, 1)))
    sg = np.degrees(np.sqrt(st[:, 84+21:84+23]))   # Ppost grav (2 dof) std
    sr = np.degrees(np.sqrt(st[:, 84+3:84+6]))
    for k in [0, 10, 50, 200, len(t)//2, len(t)-1]:
        print(f"{rd} t={t[k]:6.1f} g_moved={ang[k]:.3f}deg  sigma_g={sg[k].round(4)}  sigma_rot={sr[k].round(4)}")
