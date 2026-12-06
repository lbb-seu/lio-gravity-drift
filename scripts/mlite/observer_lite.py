"""T3 Gauge-Invariant Gravity Observer Core (Pure Python / NumPy).

This module implements the architecture-agnostic, gauge-invariant gravity and
effective accelerometer bias observer specified in:
  - `experiments/e5-insertion-hook/prelock/INTERFACE_E4E5.md` (§1–§3)
  - `docs/design/map-gauge-drift.md` (§3 T3, §4.1)

Both offline evaluation (`scripts/e4/`) and the online ROS wrapper (E5-B) call
the exact same incremental API:
  - `Observer(cfg)`
  - `.push_imu(t, acc, gyr)`
  - `.push_pose(t, R_IM, p_IM)` -> `Estimate | None`

================================================================================
Mathematical Derivation (from relative poses & IMU double preintegration)
================================================================================

1. Coordinates and Gauge Field
   Let M be the LIO map frame, I the IMU body frame, and (R_i, p_i) = (R_MI(t_i),
   p_MI(t_i)) the LIO pose sequence (`I -> M`). Let u^M in S^2 be the true "up"
   unit vector (opposite to gravity) expressed in M. Map horizontality is
   u^M = e_z, and the small-angle map tilt error is:
       theta = (u^M_y, -u^M_x)^T in R^2   (rad),
   such that Exp([theta; 0]_x) u^M ≈ e_z.

2. Kinematics and Exact Zero-Order Gauge Invariance
   In M, assuming u^M is quasi-static over a short non-overlapping window
   [t_0, t_{N-1}] of length T_w = 3.0 s, the IMU specific force obeys:
       f^I(t) = R_MI(t)^T (p_ddot_MI(t) + g_0 u^M) + b_eff + eta_a(t),
   where b_eff = b_a - [g^B]_x delta_theta_IL is the effective accelerometer bias
   (combining accelerometer bias and IMU-LiDAR tilt residual).

   Choose the window midpoint frame c = argmin_i |t_i - (t_0 + t_{N-1})/2| with
   body frame B_c = I(t_c) and centered times tau_i = t_i - t_c. Define the
   relative pose in B_c:
       Delta_p_ci = R_c^T (p_i - p_c),   Delta_R_ci = R_c^T R_i.
   Under ANY constant left-multiplied SE(3) gauge transform G = (R_G, t_G):
       R'_i = R_G R_i,   p'_i = R_G p_i + t_G
       => Delta_p'_ci = Delta_p_ci,   Delta_R'_ci = Delta_R_ci.
   Thus all body-frame quantities are strictly zero-order gauge invariant.

3. IMU Double Preintegration & Velocity Elimination
   Left-multiplying p_ddot_MI(t) = R_MI(t)(f^I(t) - b_eff - eta_a(t)) - g_0 u^M
   by R_c^T and integrating twice from t_c to t_i (forward for tau_i > 0,
   backward for tau_i < 0) using gyro-preintegrated Delta_R_c(r) from t_c:
       Delta_p_ci = v_c tau_i + alpha_i - (1/2) tau_i^2 (g_0 u^{B_c})
                    - Gamma_i b_eff + eps_i,
   where:
       u^{B_c} = R_c^T u^M in S^2,
       v_c     = R_c^T p_dot_MI(t_c),
       alpha_i = int_{t_c}^{t_i} int_{t_c}^{s} Delta_R_c(r) f^I(r) dr ds,
       Gamma_i = int_{t_c}^{t_i} int_{t_c}^{s} Delta_R_c(r) dr ds.

   Forming y_i = alpha_i - Delta_p_ci gives the linear-in-parameters model:
       y_i = c_0 + c_1 tau_i + (1/2) c_2 tau_i^2 + e_i,
   where c_0 absorbs any shared noise on p_c, c_1 = -v_c, and the quadratic
   coefficient is extracted via OLS over all N frames in the window:
       A_i = [1, tau_i, (1/2) tau_i^2],   w^T = e_3^T (A^T A)^{-1} A^T.
   Since w^T 1 = 0, w^T tau = 0, and w^T ((1/2) tau^2) = 1, the unknown midpoint
   velocity v_c and origin offset c_0 are algebraically eliminated:
       z = sum_i w_i y_i = g_0 R_c^T u^M + H_b b_eff + nu,
   with H_b = sum_i w_i Gamma_i in R^{3x3} (H_b ≈ I_3 for small rotations, and
   exact during sharp turns).

4. Self-Consistent Observation Covariance (No Hand-Tuned Scaling)
   Let r = (I - P_A) Y be the N x 3 OLS residual matrix and M_alpha in R^{NxN}
   be the exact geometric covariance kernel of double-integrated white
   acceleration noise at timestamps tau_i:
       [M_alpha]_{ij} = a b m - (1/2)(a+b) m^2 + (1/3) m^3  (if tau_i tau_j > 0)
                      = 0                                    (otherwise),
   with a = |tau_i|, b = |tau_j|, m = min(a, b).
   The high-frequency accelerometer white-noise PSD S_{a,imu} is estimated
   self-consistently from second differences of the window's raw IMU samples:
       S_{a,imu} = (dt_imu / (6 (K - 2))) sum_k (Delta^2 f_k)(Delta^2 f_k)^T.
   From the OLS residuals r and their discrete second differences D_2 r, we
   separate excess white displacement variance sigma_p^2 (from D_2 r) and any
   excess smooth/correlated disturbance Delta_S_{a,smooth} (from r):
       R_obs = (w^T M_alpha w) (S_{a,imu} + Delta_S_{a,smooth})
               + (w^T w) sigma_p^2.
   This is exact under pure white IMU noise, pure white pose noise, mixed noise,
   and automatically inflates under correlated real-world disturbances, with
   zero tuned scale factors and strict zero-order gauge invariance.

5. S^2 x R^2 Manifold EKF (SO(3)-Equivariant)
   State: (u^M in S^2, b = b_{eff,perp} in R^2), with E_xy = [[1,0],[0,1],[0,0]].
   - Initialization (window 0): u^M_0 = R_{c,0} z_0 / ||z_0|| (strictly
     SO(3)-equivariant under left-multiplication G), b_0 = 0,
     P_theta(0) = (0.5 deg)^2 I_2, P_b(0) = (0.2 m/s^2)^2 I_2, followed by the
     standard EKF update on window 0 to establish cross-covariance P_{phi,b}.
   - Prediction between windows:
       Q_phi = (D_theta * Delta_s) I_2   (arc-length driven, D_theta = 1e-2 deg^2/m),
       Q_b   = (q_b * Delta_t) I_2       (time driven, q_b = 1e-4 (m/s^2)^2/s).
   - Update on S^2: tangent basis B(u^M) in R^{3x2}, retraction via minimal
     SO(3) rotation R_ret(u_old -> u_new), and exact parallel transport of P
     into B(u_new).
   - Causal timestamp: `stamp` is strictly the last pose timestamp t_{N-1} of
     the window (never back-dated to t_c).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple
import numpy as np


# ---------------------------------------------------------------------------
# SO(3) and S^2 Geometry Helpers
# ---------------------------------------------------------------------------

def skew(v: np.ndarray) -> np.ndarray:
    """Return 3x3 skew-symmetric matrix [v]_x."""
    return np.array([
        [0.0, -v[2], v[1]],
        [v[2], 0.0, -v[0]],
        [-v[1], v[0], 0.0],
    ], dtype=np.float64)


def exp_so3(w: np.ndarray) -> np.ndarray:
    """Exponential map so(3) -> SO(3) via Rodrigues formula."""
    th = float(np.linalg.norm(w))
    if th < 1e-12:
        return np.eye(3, dtype=np.float64) + skew(w)
    k = w / th
    K = skew(k)
    return np.eye(3, dtype=np.float64) + np.sin(th) * K + (1.0 - np.cos(th)) * (K @ K)


def tangent_basis_s2(u: np.ndarray) -> np.ndarray:
    """Return an orthonormal 3x2 tangent basis B(u) = [e1, e2] of T_u S^2."""
    u = u / np.linalg.norm(u)
    # Pick reference axis least aligned with u to avoid singularity
    if abs(u[0]) < 0.8:
        ref = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    else:
        ref = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    e1 = ref - np.dot(ref, u) * u
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    e2 /= np.linalg.norm(e2)
    return np.column_stack([e1, e2])


def retract_s2(u: np.ndarray, d_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Retract tangent vector d_vec in T_u S^2 onto S^2.

    Returns (u_new, R_ret) where R_ret in SO(3) is the minimal rotation
    mapping u -> u_new (parallel transport map on S^2).
    """
    u = u / np.linalg.norm(u)
    # Project out any numerical radial component
    d_tan = d_vec - np.dot(d_vec, u) * u
    th = float(np.linalg.norm(d_tan))
    if th < 1e-12:
        u_new = u + d_tan
        u_new /= np.linalg.norm(u_new)
        return u_new, np.eye(3, dtype=np.float64)
    # Rotation axis is u x d_tan / ||d_tan||, angle is th
    axis = np.cross(u, d_tan) / th
    R_ret = exp_so3(axis * th)
    u_new = R_ret @ u
    u_new /= np.linalg.norm(u_new)
    return u_new, R_ret


def u_to_theta(u: np.ndarray) -> np.ndarray:
    """Convert unit up-vector u^M in S^2 to interface tilt error theta = (u_y, -u_x)."""
    return np.array([u[1], -u[0]], dtype=np.float64)


def theta_jacobian(B: np.ndarray) -> np.ndarray:
    """2x2 Jacobian d(theta)/d(delta_phi) where delta_u = B @ delta_phi."""
    return np.array([
        [B[1, 0], B[1, 1]],
        [-B[0, 0], -B[0, 1]],
    ], dtype=np.float64)


# ---------------------------------------------------------------------------
# Configuration and Estimate Data Structures
# ---------------------------------------------------------------------------

@dataclass
class ObserverConfig:
    """Locked default parameters from INTERFACE_E4E5.md §3."""
    window_s: float = 3.0                  # Non-overlapping window duration T_w (s)
    D_theta_deg2_per_m: float = 1.0e-2     # Process noise D_theta (deg^2 / m)
    sigma_theta0_deg: float = 0.5          # Initial tilt std (deg)
    sigma_b0: float = 0.2                  # Initial bias std (m/s^2)
    q_b: float = 1.0e-8                    # Physical bias RW PSD ((m/s^2)^2 / s), iNAT-M300 (<50 ug, 2x margin, tau=100s)
    g0: float = 9.81                       # Gravity magnitude (m/s^2)
    min_frames: int = 5                    # Minimum LiDAR poses per window
    min_imu: int = 10                      # Minimum IMU samples per window
    min_obs_var: float = 1.0e-8            # Numerical floor on R_obs ((m/s^2)^2)
    # Optional known gauge angular rate in M (rad/s) for E4-2 feedforward test
    feedforward_omega_G: Optional[np.ndarray] = None

    @classmethod
    def from_any(cls, cfg: Optional[Any]) -> "ObserverConfig":
        if cfg is None:
            return cls()
        if isinstance(cfg, cls):
            return cfg
        if isinstance(cfg, dict):
            valid_keys = {f.name for f in cls.__dataclass_fields__.values()}
            filtered = {k: v for k, v in cfg.items() if k in valid_keys}
            return cls(**filtered)
        raise TypeError(f"Unsupported cfg type: {type(cfg)}")


@dataclass
class Estimate:
    """Observer output at causal window-end timestamp."""
    stamp: float
    theta: np.ndarray        # (2,) rad, (u^M_y, -u^M_x)
    P: np.ndarray            # (2, 2) rad^2, P_theta
    b: np.ndarray            # (2,) m/s^2, b_{eff,perp}
    Pb: np.ndarray           # (2, 2) (m/s^2)^2
    u_M: np.ndarray          # (3,) unit vector on S^2
    valid: int = 1
    diag: Dict[str, Any] = field(default_factory=dict)

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)

    def get(self, key: str, default: Any = None) -> Any:
        return getattr(self, key, default)


# ---------------------------------------------------------------------------
# Preintegration & Window Observation
# ---------------------------------------------------------------------------

def _interp_imu(
    t_query: float,
    imu_t: np.ndarray,
    imu_acc: np.ndarray,
    imu_gyr: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Linearly interpolate IMU acc and gyr at t_query."""
    idx = int(np.searchsorted(imu_t, t_query))
    if idx <= 0:
        return imu_acc[0].copy(), imu_gyr[0].copy()
    if idx >= len(imu_t):
        return imu_acc[-1].copy(), imu_gyr[-1].copy()
    t0, t1 = imu_t[idx - 1], imu_t[idx]
    if t1 <= t0:
        return imu_acc[idx].copy(), imu_gyr[idx].copy()
    w = (t_query - t0) / (t1 - t0)
    acc = (1.0 - w) * imu_acc[idx - 1] + w * imu_acc[idx]
    gyr = (1.0 - w) * imu_gyr[idx - 1] + w * imu_gyr[idx]
    return acc, gyr


def _preintegrate_from_center(
    pose_t: np.ndarray,
    c_idx: int,
    imu_t: np.ndarray,
    imu_acc: np.ndarray,
    imu_gyr: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Double-preintegrate IMU from t_c to each pose timestamp t_i.

    Integrates forward for i > c_idx and backward for i < c_idx using
    midpoint/trapezoidal integration with exact endpoint interpolation at t_i.

    Returns:
      alpha: (N, 3) double-integrated specific force in B_c
      Gamma: (N, 3, 3) double-integrated Delta_R_c(r) (bias Jacobian)
      dR_gyr: (N, 3, 3) gyro-preintegrated Delta_R_c(t_i)
    """
    N = len(pose_t)
    alpha = np.zeros((N, 3), dtype=np.float64)
    Gamma = np.zeros((N, 3, 3), dtype=np.float64)
    dR_gyr = np.zeros((N, 3, 3), dtype=np.float64)
    dR_gyr[c_idx] = np.eye(3, dtype=np.float64)

    t_c = pose_t[c_idx]

    def _integrate_direction(indices: List[int]) -> None:
        if not indices:
            return
        R_cur = np.eye(3, dtype=np.float64)
        beta_cur = np.zeros(3, dtype=np.float64)
        alpha_cur = np.zeros(3, dtype=np.float64)
        Vb_cur = np.zeros((3, 3), dtype=np.float64)
        Gb_cur = np.zeros((3, 3), dtype=np.float64)
        t_cur = t_c
        acc_cur, gyr_cur = _interp_imu(t_cur, imu_t, imu_acc, imu_gyr)

        def _step(t_next: float, acc_next: np.ndarray, gyr_next: np.ndarray) -> None:
            nonlocal R_cur, beta_cur, alpha_cur, Vb_cur, Gb_cur, t_cur, acc_cur, gyr_cur
            dt = t_next - t_cur
            if abs(dt) < 1e-12:
                t_cur, acc_cur, gyr_cur = t_next, acc_next, gyr_next
                return
            w_mid = 0.5 * (gyr_cur + gyr_next)
            R_mid = R_cur @ exp_so3(0.5 * w_mid * dt)
            R_next = R_cur @ exp_so3(w_mid * dt)
            a_cur = R_cur @ acc_cur
            a_next = R_next @ acc_next
            a_mid = 0.5 * (a_cur + a_next)
            alpha_cur = alpha_cur + beta_cur * dt + 0.5 * a_mid * (dt * dt)
            beta_cur = beta_cur + a_mid * dt
            Gb_cur = Gb_cur + Vb_cur * dt + 0.5 * R_mid * (dt * dt)
            Vb_cur = Vb_cur + R_mid * dt
            R_cur = R_next
            t_cur, acc_cur, gyr_cur = t_next, acc_next, gyr_next

        forward = pose_t[indices[0]] >= t_c
        for idx in indices:
            t_target = pose_t[idx]
            if forward:
                # Step through IMU samples strictly between t_cur and t_target
                i0 = int(np.searchsorted(imu_t, t_cur, side="right"))
                i1 = int(np.searchsorted(imu_t, t_target, side="left"))
                for k in range(i0, i1):
                    _step(float(imu_t[k]), imu_acc[k], imu_gyr[k])
            else:
                # Step backward through IMU samples strictly between t_target and t_cur
                i0 = int(np.searchsorted(imu_t, t_target, side="right"))
                i1 = int(np.searchsorted(imu_t, t_cur, side="left"))
                for k in range(i1 - 1, i0 - 1, -1):
                    _step(float(imu_t[k]), imu_acc[k], imu_gyr[k])
            acc_t, gyr_t = _interp_imu(t_target, imu_t, imu_acc, imu_gyr)
            _step(float(t_target), acc_t, gyr_t)
            alpha[idx] = alpha_cur
            Gamma[idx] = Gb_cur
            dR_gyr[idx] = R_cur

    _integrate_direction(list(range(c_idx + 1, N)))
    _integrate_direction(list(range(c_idx - 1, -1, -1)))
    return alpha, Gamma, dR_gyr


def _double_int_cov_kernel(tau: np.ndarray) -> np.ndarray:
    """Exact covariance shape matrix M_alpha for double-integrated white acc noise."""
    N = len(tau)
    M = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        ti = tau[i]
        if ti == 0.0:
            continue
        for j in range(N):
            tj = tau[j]
            if ti * tj > 0.0:
                a, b = abs(ti), abs(tj)
                m = a if a < b else b
                M[i, j] = a * b * m - 0.5 * (a + b) * (m * m) + (m * m * m) / 3.0
    return M


def _estimate_imu_acc_psd(imu_t: np.ndarray, imu_acc: np.ndarray) -> np.ndarray:
    """Self-consistent 3-vector PSD S_{a,imu} ((m/s^2)^2 / Hz) from 2nd differences."""
    if len(imu_t) < 4:
        return np.zeros(3, dtype=np.float64)
    dt = float(np.median(np.diff(imu_t)))
    if dt <= 0.0:
        return np.zeros(3, dtype=np.float64)
    d2 = imu_acc[2:] - 2.0 * imu_acc[1:-1] + imu_acc[:-2]
    # For white noise with per-sample var sigma_f^2 = S_a / dt, Var(d2) = 6 * sigma_f^2
    var_d2 = np.mean(d2 * d2, axis=0)
    return (dt / 6.0) * var_d2


# ---------------------------------------------------------------------------
# Incremental Observer Class
# ---------------------------------------------------------------------------

class Observer:
    """Incremental T3 gauge-invariant gravity observer."""

    def __init__(self, cfg: Optional[Any] = None) -> None:
        self.cfg = ObserverConfig.from_any(cfg)
        self._D_theta_rad2_per_m = (np.deg2rad(1.0) ** 2) * self.cfg.D_theta_deg2_per_m
        self._P_theta0 = (np.deg2rad(self.cfg.sigma_theta0_deg) ** 2) * np.eye(2, dtype=np.float64)
        self._P_b0 = (self.cfg.sigma_b0 ** 2) * np.eye(2, dtype=np.float64)
        self._E_xy = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]], dtype=np.float64)

        # Buffers
        self._imu_t: List[float] = []
        self._imu_acc: List[np.ndarray] = []
        self._imu_gyr: List[np.ndarray] = []

        self._win_t: List[float] = []
        self._win_R: List[np.ndarray] = []
        self._win_p: List[np.ndarray] = []

        # Path length tracking across all poses
        self._last_p: Optional[np.ndarray] = None
        self._prev_second_half_ds: float = 0.0
        self._gap_ds: float = 0.0

        # Filter state (maintained at window midpoint t_c)
        self._initialized: bool = False
        self._u_M: Optional[np.ndarray] = None
        self._b: np.ndarray = np.zeros(2, dtype=np.float64)
        self._P: np.ndarray = np.zeros((4, 4), dtype=np.float64)
        self._last_tc: Optional[float] = None
        self._window_count: int = 0

    def push_imu(self, t: float, acc: np.ndarray, gyr: np.ndarray) -> None:
        """Buffer a raw IMU measurement (timestamp s, acc m/s^2, gyr rad/s)."""
        self._imu_t.append(float(t))
        self._imu_acc.append(np.asarray(acc, dtype=np.float64).reshape(3))
        self._imu_gyr.append(np.asarray(gyr, dtype=np.float64).reshape(3))

    def push_pose(self, t: float, R_IM: np.ndarray, p_IM: np.ndarray) -> Optional[Estimate]:
        """Buffer a LIO pose (I -> M). Returns Estimate when a T_w window completes."""
        t = float(t)
        R = np.asarray(R_IM, dtype=np.float64).reshape(3, 3)
        p = np.asarray(p_IM, dtype=np.float64).reshape(3)

        if len(self._win_t) == 0 and self._last_p is not None:
            self._gap_ds = float(np.linalg.norm(p - self._last_p))
        self._last_p = p.copy()

        self._win_t.append(t)
        self._win_R.append(R)
        self._win_p.append(p)

        if len(self._win_t) < self.cfg.min_frames:
            return None
        if (self._win_t[-1] - self._win_t[0]) < self.cfg.window_s - 1e-9:
            return None

        est = self._process_window()

        # Non-overlapping window: clear pose buffer and prune old IMU samples
        t_end = self._win_t[-1]
        self._win_t.clear()
        self._win_R.clear()
        self._win_p.clear()
        self._prune_imu(t_end - 0.1)
        return est

    def _prune_imu(self, t_keep: float) -> None:
        if not self._imu_t:
            return
        # Binary search for first index >= t_keep
        lo, hi = 0, len(self._imu_t)
        while lo < hi:
            mid = (lo + hi) // 2
            if self._imu_t[mid] < t_keep:
                lo = mid + 1
            else:
                hi = mid
        if lo > 0:
            del self._imu_t[:lo]
            del self._imu_acc[:lo]
            del self._imu_gyr[:lo]

    def _process_window(self) -> Optional[Estimate]:
        pose_t = np.asarray(self._win_t, dtype=np.float64)
        pose_R = np.asarray(self._win_R, dtype=np.float64)
        pose_p = np.asarray(self._win_p, dtype=np.float64)
        N = len(pose_t)

        # Slice IMU samples covering [pose_t[0], pose_t[-1]] with 1-sample margin
        if len(self._imu_t) < self.cfg.min_imu:
            return None
        imu_t_all = np.asarray(self._imu_t, dtype=np.float64)
        i_start = max(0, int(np.searchsorted(imu_t_all, pose_t[0], side="left")) - 1)
        i_end = min(len(imu_t_all), int(np.searchsorted(imu_t_all, pose_t[-1], side="right")) + 1)
        if (i_end - i_start) < self.cfg.min_imu:
            return None
        imu_t = imu_t_all[i_start:i_end]
        imu_acc = np.asarray(self._imu_acc[i_start:i_end], dtype=np.float64)
        imu_gyr = np.asarray(self._imu_gyr[i_start:i_end], dtype=np.float64)

        # Window midpoint frame c
        t_mid_target = 0.5 * (pose_t[0] + pose_t[-1])
        c_idx = int(np.argmin(np.abs(pose_t - t_mid_target)))
        t_c = float(pose_t[c_idx])
        R_c = pose_R[c_idx]
        p_c = pose_p[c_idx]
        tau = pose_t - t_c

        # Gauge-invariant relative displacements in B_c
        dp_c = (pose_p - p_c[None, :]) @ R_c  # (N, 3): R_c^T (p_i - p_c)

        # Double preintegration from t_c
        alpha, Gamma, dR_gyr = _preintegrate_from_center(
            pose_t, c_idx, imu_t, imu_acc, imu_gyr
        )

        # Residual displacements y_i = alpha_i - Delta_p_ci
        Y = alpha - dp_c  # (N, 3)

        # OLS quadratic fit: Y ≈ c_0 + c_1 tau + (1/2) c_2 tau^2
        A = np.column_stack([np.ones(N, dtype=np.float64), tau, 0.5 * tau * tau])
        AtA_inv = np.linalg.inv(A.T @ A)
        pinv_A = AtA_inv @ A.T  # (3, N)
        C = pinv_A @ Y          # (3, 3): rows are c_0, c_1, c_2
        z = C[2].copy()         # (3,) m/s^2, body-frame observation
        w = pinv_A[2]           # (N,) OLS weights for c_2

        # Exact bias Jacobian H_b = sum_i w_i Gamma_i
        H_b_full = np.tensordot(w, Gamma, axes=([0], [0]))  # (3, 3)

        # Optional known gauge-rate feedforward deduction (for E4-2)
        if self.cfg.feedforward_omega_G is not None:
            wG = np.asarray(self.cfg.feedforward_omega_G, dtype=np.float64).reshape(3)
            # Fit position polynomial in M to get v'_c, a'_c at t_c
            C_p = pinv_A @ pose_p  # rows: p'_c_fit, v'_c, a'_c
            p_c_fit, v_c_M, a_c_M = C_p[0], C_p[1], C_p[2]
            # p'_ddot = R_G(t) (a + 2 wG x v + wG x (wG x p))
            # With v' = v + wG x p => 2 wG x v + wG x (wG x p) = 2 wG x v' - wG x (wG x p')
            # Subtracting this fictitious acceleration from -dp_c adds it to z:
            fict_M = 2.0 * np.cross(wG, v_c_M) - np.cross(wG, np.cross(wG, p_c_fit))
            z = z + R_c.T @ fict_M

        # Self-consistent observation covariance R_obs (3x3 diagonal)
        R_fit = Y - A @ C  # (N, 3)
        Q_A = np.eye(N, dtype=np.float64) - A @ pinv_A
        M_alpha = _double_int_cov_kernel(tau)
        D2 = np.zeros((N - 2, N), dtype=np.float64)
        for i in range(N - 2):
            D2[i, i] = 1.0
            D2[i, i + 1] = -2.0
            D2[i, i + 2] = 1.0
        B2 = D2 @ Q_A

        tr_B0_I = float(N - 3)
        tr_B0_M = float(np.trace(Q_A @ M_alpha))
        tr_B2_I = float(np.trace(B2 @ B2.T))
        tr_B2_M = float(np.trace(B2 @ M_alpha @ B2.T))
        w_M_w = float(w @ M_alpha @ w)
        w_w = float(w @ w)

        S_a_imu = _estimate_imu_acc_psd(imu_t, imu_acc)  # (3,)
        E0 = np.sum(R_fit * R_fit, axis=0)                # (3,)
        D2_r = D2 @ R_fit
        E2 = np.sum(D2_r * D2_r, axis=0)                  # (3,)

        dE2 = np.maximum(0.0, E2 - tr_B2_M * S_a_imu)
        sigma_p2 = dE2 / max(tr_B2_I, 1e-12)
        dE0 = np.maximum(0.0, E0 - tr_B0_M * S_a_imu - tr_B0_I * sigma_p2)
        dS_a_smooth = dE0 / max(tr_B0_M, 1e-12)

        obs_var = w_M_w * (S_a_imu + dS_a_smooth) + w_w * sigma_p2
        obs_var = np.maximum(obs_var, self.cfg.min_obs_var)
        R_obs = np.diag(obs_var)

        # Window kinematics diagnostics (for E4-2, E4-4)
        C_dp = pinv_A @ dp_c
        v_body_c = C_dp[1]
        a_body_c = C_dp[2]
        yaw_c = float(np.arctan2(R_c[1, 0], R_c[0, 0]))

        # Exact arc-length split around window midpoint c
        step_ds = np.linalg.norm(np.diff(pose_p, axis=0), axis=1)
        ds_first_half = float(np.sum(step_ds[:c_idx]))
        ds_second_half = float(np.sum(step_ds[c_idx:]))
        delta_s = self._prev_second_half_ds + self._gap_ds + ds_first_half
        self._prev_second_half_ds = ds_second_half
        self._gap_ds = 0.0

        # EKF Initialization / Prediction / Update (at midpoint t_c)
        if not self._initialized:
            z_norm = float(np.linalg.norm(z))
            if z_norm < 1.0:
                return None
            # Strictly SO(3)-equivariant initialization on S^2 (consume z0 once;
            # skip EKF measurement update on window 0 to avoid double-updating z0)
            self._u_M = R_c @ (z / z_norm)
            self._u_M /= np.linalg.norm(self._u_M)
            self._b = np.zeros(2, dtype=np.float64)
            self._P = np.zeros((4, 4), dtype=np.float64)
            self._P[:2, :2] = self._P_theta0.copy()
            self._P[2:, 2:] = self._P_b0.copy()
            self._initialized = True
            self._last_tc = t_c
            dt_win = 0.0
            P_b_pre = self._P[2:, 2:].copy()
            B_new = tangent_basis_s2(self._u_M)
            h_val = self.cfg.g0 * (R_c.T @ self._u_M) + H_b_full @ (self._E_xy @ self._b)
            innov = z - h_val  # (3,)
        else:
            dt_win = max(0.0, t_c - self._last_tc)
            self._last_tc = t_c
            # Prediction from t_{c,prev} to t_c
            self._P[:2, :2] += (self._D_theta_rad2_per_m * delta_s) * np.eye(2, dtype=np.float64)
            self._P[2:, 2:] += (self.cfg.q_b * dt_win) * np.eye(2, dtype=np.float64)

            P_b_pre = self._P[2:, 2:].copy()

            # Measurement update on S^2 x R^2
            B_u = tangent_basis_s2(self._u_M)  # (3, 2)
            h_val = self.cfg.g0 * (R_c.T @ self._u_M) + H_b_full @ (self._E_xy @ self._b)
            innov = z - h_val  # (3,)

            H = np.zeros((3, 4), dtype=np.float64)
            H[:, :2] = self.cfg.g0 * (R_c.T @ B_u)
            H[:, 2:] = H_b_full @ self._E_xy

            S = H @ self._P @ H.T + R_obs
            K = self._P @ H.T @ np.linalg.inv(S)
            dx = K @ innov

            # Joseph-form covariance update for numerical stability
            I_KH = np.eye(4, dtype=np.float64) - K @ H
            P_post = I_KH @ self._P @ I_KH.T + K @ R_obs @ K.T
            P_post = 0.5 * (P_post + P_post.T)

            # Retract u^M on S^2 and parallel-transport P into new tangent basis
            d_vec = B_u @ dx[:2]
            u_new, R_ret = retract_s2(self._u_M, d_vec)
            B_new = tangent_basis_s2(u_new)
            T_trans = B_new.T @ R_ret @ B_u  # (2, 2) orthogonal transport matrix

            T_full = np.eye(4, dtype=np.float64)
            T_full[:2, :2] = T_trans
            self._P = T_full @ P_post @ T_full.T
            self._P = 0.5 * (self._P + self._P.T)
            self._u_M = u_new
            self._b = self._b + dx[2:]

        # Causal output at stamp = pose_t[-1]: propagate covariance from t_c to t_end
        stamp_causal = float(pose_t[-1])
        dt_second_half = max(0.0, stamp_causal - t_c)
        P_causal = self._P.copy()
        P_causal[:2, :2] += (self._D_theta_rad2_per_m * ds_second_half) * np.eye(2, dtype=np.float64)
        P_causal[2:, 2:] += (self.cfg.q_b * dt_second_half) * np.eye(2, dtype=np.float64)

        # Output in interface coordinates: theta = (u^M_y, -u^M_x), P_theta
        theta = u_to_theta(self._u_M)
        J_th = theta_jacobian(B_new)
        P_theta = J_th @ P_causal[:2, :2] @ J_th.T
        P_theta = 0.5 * (P_theta + P_theta.T)
        P_b_post_mid = self._P[2:, 2:].copy()
        P_b_causal = P_causal[2:, 2:].copy()

        self._window_count += 1

        return Estimate(
            stamp=stamp_causal,
            theta=theta,
            P=P_theta,
            b=self._b.copy(),
            Pb=P_b_causal,
            u_M=self._u_M.copy(),
            valid=1,
            diag={
                "window_idx": self._window_count - 1,
                "t_start": float(pose_t[0]),
                "t_c": t_c,
                "t_end": stamp_causal,
                "n_frames": N,
                "n_imu": len(imu_t),
                "delta_s": delta_s,
                "ds_second_half": ds_second_half,
                "dt_win": dt_win,
                "z_body": z.copy(),
                "R_obs_diag": obs_var.copy(),
                "S_a_imu": S_a_imu.copy(),
                "sigma_p2": sigma_p2.copy(),
                "dS_a_smooth": dS_a_smooth.copy(),
                "innov": innov.copy(),
                "yaw_c": yaw_c,
                "v_norm": float(np.linalg.norm(v_body_c)),
                "a_norm": float(np.linalg.norm(a_body_c)),
                "p_norm": float(np.linalg.norm(p_c)),
                "P_b_pre": P_b_pre,
                "P_b_post": P_b_post_mid,
            },
        )
