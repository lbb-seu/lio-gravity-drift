# Independent cross-check: positions only, standard SE3 Umeyama ATE (evo-style). No extrinsic, no leveling.
import numpy as np, sys
SEQ = {"Boreas_freeway": "/mnt/sata/datasets/boreas-rt-view/boreas-2025-07-18-16-24",
       "Boreas_skyway": "/mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-11-45",
       "CountryRoad1": "/mnt/sata/datasets/odyssey/CountryRoad1", "ForestRoad1": "/mnt/sata/datasets/odyssey/ForestRoad1",
       "Highway1": "/mnt/sata/datasets/odyssey/Highway1", "InnerCity1": "/mnt/sata/datasets/odyssey/InnerCity1",
       "Suburb1": "/mnt/sata/datasets/odyssey/Suburb1"}
def umeyama(A, B):  # find R,t: B ~ R A + t
    ma, mb = A.mean(0), B.mean(0)
    U, S, Vt = np.linalg.svd((B - mb).T @ (A - ma))
    D = np.eye(3); D[2, 2] = np.sign(np.linalg.det(U @ Vt))
    R = U @ D @ Vt
    return R, mb - R @ ma
for sid, d in SEQ.items():
    lt = np.loadtxt(f"{d}/metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    P = np.loadtxt(f"{d}/refsys/lidar_poses_ref.txt")
    n = min(len(lt), len(P)); lt = lt[:n]; G = P[:n].reshape(-1, 3, 4)[:, :, 3]
    up = None
    try: up = np.loadtxt(f"{d}/refsys/gravity_up.txt").ravel()[:3]
    except Exception: pass
    row = f"{sid:15s} path {np.sum(np.linalg.norm(np.diff(G,axis=0),axis=1))/1000:6.1f} km |"
    for mode in ["C0", "IEV2"]:
        T = np.loadtxt(f"/project/outputs/blind/{sid}/{mode}/rep1/trajectory.tum")
        k = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
        k = np.where(abs(lt[k-1] - T[:, 0]) < abs(lt[k] - T[:, 0]), k - 1, k)
        ok = abs(lt[k] - T[:, 0]) < 0.02
        E, Gm = T[ok, 1:4], G[k[ok]]
        R, t = umeyama(E, Gm)
        err = (R @ E.T).T + t - Gm
        ate = np.sqrt(np.mean(np.sum(err**2, 1)))
        s = f" {mode} ATE {ate:8.2f} m"
        if up is not None:
            u = up / np.linalg.norm(up); s += f" (vert {np.sqrt(np.mean((err@u)**2)):7.2f})"
        row += s
    print(row)
