#!/usr/bin/env python3
"""Compare the original AKF run with the isolated voxel-hash race fix."""
import hashlib
import json
import pathlib
import re
import sys

import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = pathlib.Path('/workspace')
HERE = ROOT / 'work/akf-diagnosis'
sys.path.insert(0, str(ROOT / 'scripts/bunker'))
from rtk_math import align_se3, align_yaw, associate

ORIGINAL = ROOT / 'results/akf-lio/20261112T154542+0800-akf-lio-20260720_151037'
fixed = sorted((HERE / 'results').glob('*-racefix'))
if len(fixed) != 1:
    raise ValueError(f'Expected one complete racefix run, got {fixed}')
RUNS = {'original': ORIGINAL, 'racefix': fixed[0]}
GT = ROOT / 'results/bunker/ground_truth/20260720_151037-enu-positions.txt'
gt = np.loadtxt(GT)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_run(path):
    manifest = json.loads((path / 'manifest.json').read_text())
    if manifest['state'] != 'completed':
        raise ValueError(f'Run incomplete: {path}')
    est = np.loadtxt(path / 'trajectory.tum')
    matches = np.asarray(associate(est[:, 0], gt[:, 0], .05))
    ei, gi = matches[:, :2].astype(int).T
    x, y = est[ei, 1:4], gt[gi, 1:4]
    R, t = align_se3(x, y)
    yr, yt = align_yaw(x, y)
    error = np.linalg.norm(x @ R.T + t - y, axis=1)
    dyaw = x @ yr.T + yt - y

    # A common early reference exposes when the long run first leaves the route.
    early = (est[ei, 0] - gt[0, 0]) < 180
    earlyR, earlyt = align_yaw(x[early], y[early])
    early_error = np.linalg.norm(x @ earlyR.T + earlyt - y, axis=1)

    frame = -1
    rows = []
    warning_times = []
    log = path / 'akf-lio.log'
    for line in log.open(errors='replace'):
        fm = re.search(r'\[Frame Time\] Frame (\d+)', line)
        if fm:
            frame = int(fm[1])
        mm = re.search(r'\[ mapping \]: In num: (\d+) downsamp (\d+) Map grid num: (\d+) effect num : (\d+)', line)
        if mm:
            rows.append((frame, *map(int, mm.groups())))
        if 'No Effective Points!' in line:
            tm = re.search(r'\[\s*\d+\.\d+,\s*(\d+\.\d+)\]', line)
            if tm:
                warning_times.append(float(tm[1]) - gt[0, 0])
    rows = np.asarray(rows, dtype=float)
    if len(rows) != len(est) - 5 or not np.all(np.diff(rows[:, 0]) == 1):
        raise ValueError(f'Unexpected frame logging: {path}, {rows.shape}')
    sec = est[rows[:, 0].astype(int) + 5, 0] - gt[0, 0]
    return {
        'path': str(path), 'manifest': manifest, 'trajectory': est,
        'matched': len(matches), 'time': est[ei, 0] - gt[0, 0],
        'ate_rmse_m': float(np.sqrt(np.mean(error ** 2))),
        'yaw_horizontal_rmse_m': float(np.sqrt(np.mean(np.sum(dyaw[:, :2] ** 2, axis=1)))),
        'yaw_vertical_rmse_m': float(np.sqrt(np.mean(dyaw[:, 2] ** 2))),
        'early_yaw_position_error': early_error,
        'mapping': rows, 'mapping_time': sec, 'warning_time': warning_times,
        'source_sha256': sha(path / 'trajectory.tum'),
    }


runs = {name: load_run(path) for name, path in RUNS.items()}
summary = {'reference': 'User-confirmed RTK local ENU, no antenna lever correction',
           'protocol': 'Unique <=0.05 s, no scale or time offset fit; early yaw fit uses only first 180 s',
           'source': {str(p): sha(p) for p in [
               ROOT / 'algorithms/akf-lio/src/akf_lio/src/laser_mapping.cc',
               HERE / 'catkin/src/akf_lio/src/laser_mapping.cc', GT]},
           'runs': {}}

fig, ax = plt.subplots(3, 1, figsize=(12, 9), sharex=True)
for name, r in runs.items():
    mapping = r['mapping']
    result = {'run_dir': r['path'], 'frames': len(r['trajectory']), 'matched_gt': r['matched'],
              'ate_rmse_m': r['ate_rmse_m'], 'yaw_horizontal_rmse_m': r['yaw_horizontal_rmse_m'],
              'yaw_vertical_rmse_m': r['yaw_vertical_rmse_m'],
              'warnings': len(r['warning_time']),
              'first_warning_elapsed_s': min(r['warning_time']) if r['warning_time'] else None,
              'trajectory_sha256': r['source_sha256'], 'bins': []}
    for start in range(0, 901, 30):
        selection = (r['mapping_time'] >= start) & (r['mapping_time'] < start + 30)
        data = mapping[selection]
        pos = r['early_yaw_position_error'][(r['time'] >= start) & (r['time'] < start + 30)]
        if len(data):
            result['bins'].append({'start_s': start, 'frames': len(data),
                                   'median_effective_matches': float(np.median(data[:, 4])),
                                   'zero_match_fraction': float(np.mean(data[:, 4] == 0)),
                                   'median_downsampled_points': float(np.median(data[:, 2])),
                                   'map_grids_end': int(data[-1, 3]),
                                   'median_early_aligned_position_error_m': float(np.median(pos)) if len(pos) else None})
    summary['runs'][name] = result
    ax[0].plot(r['mapping_time'], mapping[:, 4], label=name, alpha=.8)
    ax[1].plot(r['time'], r['early_yaw_position_error'], label=name)
    ax[2].plot(r['mapping_time'], mapping[:, 3], label=name)
ax[0].set_ylabel('Effective matches / frame')
ax[1].set_ylabel('Position error / m (first 180 s yaw fit)')
ax[1].set_yscale('symlog', linthresh=1)
ax[2].set_ylabel('Map grids')
ax[2].set_xlabel('Elapsed sensor time / s')
for a in ax:
    a.legend()
    a.grid(alpha=.3)
fig.tight_layout()
fig.savefig(HERE / 'racefix-comparison.png', dpi=150)
plt.close(fig)
(HERE / 'comparison.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps({k: {n: v[n] for n in ['frames', 'ate_rmse_m', 'yaw_vertical_rmse_m', 'first_warning_elapsed_s']}
                  for k, v in summary['runs'].items()}, indent=2))
