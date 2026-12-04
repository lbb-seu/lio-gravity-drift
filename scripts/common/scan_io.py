"""Shared LiDAR scan reader for Odyssey sequences and Boreas-RT views (scripts/boreas/make_view.py).

load_scan(seq_dir, ts_ns) returns float32 (N, 6) in the Odyssey layout
  [x, y, z, t_rel_ns (from frame start), intensity/reflectivity, ring (Boreas) / nir (Odyssey)].
Odyssey: reads <seq>/ouster/<ts>.bin as is (128 x 2048 grid, NaN for no return).
Boreas view: reads the raw Alpha-Prime scan [x, y, z, intensity, ring, dt_from_mid_s] and shifts time to the frame start.
"""
import pathlib
import numpy as np

_maps = {}


def is_boreas_view(seq_dir) -> bool:
    return (pathlib.Path(seq_dir) / "metadata" / "boreas_scans.txt").exists()


def _boreas_map(seq_dir):
    key = str(seq_dir)
    if key not in _maps:
        m = {}
        with open(pathlib.Path(seq_dir) / "metadata" / "boreas_scans.txt") as f:
            for line in f:
                s, p = line.split()
                m[int(s)] = p
        _maps[key] = m
    return _maps[key]


def load_scan(seq_dir, ts_ns: int) -> np.ndarray:
    seq_dir = pathlib.Path(seq_dir)
    if not is_boreas_view(seq_dir):
        return np.fromfile(str(seq_dir / "ouster" / f"{int(ts_ns)}.bin"), dtype=np.float32).reshape(-1, 6)
    path = _boreas_map(seq_dir)[int(ts_ns)]
    raw = np.fromfile(path, dtype=np.float32).reshape(-1, 6)
    mid_ns = int(pathlib.Path(path).stem) * 1000
    t_rel = (mid_ns - int(ts_ns)) + raw[:, 5].astype(np.float64) * 1e9
    out = np.empty_like(raw)
    out[:, :3] = raw[:, :3]
    out[:, 3] = np.maximum(t_rel, 0.0)
    out[:, 4] = raw[:, 3]
    out[:, 5] = raw[:, 4]
    return out
