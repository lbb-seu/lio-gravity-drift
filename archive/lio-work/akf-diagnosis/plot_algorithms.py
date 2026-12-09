#!/usr/bin/env python3
"""Plot the isolated AKF race fix beside the four archived baselines and RTK."""
import hashlib
import json
import pathlib
import sys

import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from mpl_toolkits.mplot3d import Axes3D  # registers 3D axes in matplotlib 3.1

ROOT = pathlib.Path('/workspace')
OUT = ROOT / 'work/akf-diagnosis/comparison-plots'
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / 'scripts/bunker'))
from rtk_math import align_se3, align_yaw, associate

STEM = '20260720_151037'
gtpath = ROOT / 'results/bunker/ground_truth' / (STEM + '-enu-positions.txt')
gt = np.loadtxt(gtpath)
old = json.loads((ROOT / 'results/bunker/RTK-SUMMARY.json').read_text())['runs']
kiss = json.loads((ROOT / 'results/kiss-icp/RTK-SUMMARY.json').read_text())['runs']
paths = {}
expected = {}
for row in old:
    if pathlib.Path(row['bag']).stem == STEM:
        paths[row['algorithm']] = ROOT / 'results/bunker' / row['run_id']
        expected[row['algorithm']] = row['se3_rigid_position_alignment']['ate_rmse_m']
for row in kiss:
    if row['bag'] == STEM:
        paths['kiss-icp'] = ROOT / 'results/kiss-icp' / row['run_id']
        expected['kiss-icp'] = row['ate_rmse_m']
audit = json.loads((ROOT / 'work/akf-diagnosis/comparison.json').read_text())
paths['akf-racefix'] = pathlib.Path(audit['runs']['racefix']['run_dir'])
expected['akf-racefix'] = audit['runs']['racefix']['ate_rmse_m']

labels = {'dlio': 'DLIO', 'fastlio2': 'FAST-LIO2', 'bievr-lio': 'BIEVR-LIO',
          'kiss-icp': 'KISS-ICP', 'akf-racefix': 'AKF-LIO (race fix)'}
colors = dict(zip(labels, ['tab:blue', 'tab:orange', 'tab:green', 'tab:red', 'tab:purple']))
curves = {'se3': {}, 'yaw': {}}
metrics = {}
sources = {str(gtpath): hashlib.sha256(gtpath.read_bytes()).hexdigest()}
for name in labels:
    path = paths[name] / 'trajectory.tum'
    sources[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    est = np.loadtxt(path)
    assert np.isfinite(est).all() and np.all(np.diff(est[:, 0]) > 0)
    pairs = np.asarray(associate(est[:, 0], gt[:, 0], .05))
    ei, gi = pairs[:, :2].astype(int).T
    x, y = est[ei, 1:4], gt[gi, 1:4]
    r, t = align_se3(x, y)
    yr, yt = align_yaw(x, y)
    se3 = est[:, 1:4] @ r.T + t
    yaw = est[:, 1:4] @ yr.T + yt
    rmse = float(np.sqrt(np.mean(np.sum((se3[ei] - y) ** 2, axis=1))))
    assert abs(rmse - expected[name]) < 1e-7, (name, rmse, expected[name])
    curves['se3'][name] = (est[:, 0] - gt[0, 0], se3)
    curves['yaw'][name] = (est[:, 0] - gt[0, 0], yaw)
    metrics[name] = {'run': str(paths[name]), 'matched_positions': len(pairs), 'ate_rmse_m': rmse}

for protocol in ['se3', 'yaw']:
    mode = 'SE(3) rigid alignment, scale=1' if protocol == 'se3' else 'Yaw + translation alignment, scale=1'
    allxyz = np.vstack([gt[:, 1:4]] + [xyz for _, xyz in curves[protocol].values()])
    low, high = allxyz.min(axis=0), allxyz.max(axis=0)
    center = (low + high) / 2
    span = float((high - low).max() * 1.12)
    lims = [(mid - span / 2, mid + span / 2) for mid in center]

    fig = plt.figure(figsize=(10, 9))
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(*gt[:, 1:4].T, 'k--', linewidth=2.0, label='RTK GT', zorder=10)
    for name in labels:
        xyz = curves[protocol][name][1]
        ax.plot(*xyz.T, color=colors[name], linewidth=1.25, label=labels[name])
    ax.set_xlim(*lims[0]); ax.set_ylim(*lims[1]); ax.set_zlim(*lims[2])
    ax.set_xlabel('East / m', labelpad=10)
    ax.set_ylabel('North / m', labelpad=10)
    ax.set_zlabel('Up / m', labelpad=10)
    ax.view_init(elev=23, azim=-135)
    ax.legend(loc='upper left', fontsize=9)
    ax.set_title(STEM + ' | ' + mode + '\nAKF isolated race fix; RTK antenna lever arm uncorrected', fontsize=11)
    fig.tight_layout()
    for ext in ['png', 'svg']:
        fig.savefig(OUT / (STEM + '-' + protocol + '-3d.' + ext), dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(18, 5), sharex=True)
    for k, ax in enumerate(axes):
        ax.plot(gt[:, 0] - gt[0, 0], gt[:, k + 1], 'k--', linewidth=1.7, label='RTK GT')
        for name in labels:
            times, xyz = curves[protocol][name]
            ax.plot(times, xyz[:, k], color=colors[name], linewidth=1.1, label=labels[name])
        ax.set_ylim(*lims[k])
        ax.yaxis.set_major_locator(MultipleLocator(1000))
        ax.set_title(['X / East', 'Y / North', 'Z / Up'][k])
        ax.set_xlabel('Elapsed sensor time / s')
        ax.set_ylabel('Position / m')
        ax.grid(alpha=.3)
    axes[0].set_xlim(0, gt[-1, 0] - gt[0, 0])
    handles, text = axes[0].get_legend_handles_labels()
    fig.legend(handles, text, loc='upper center', bbox_to_anchor=(.5, .87), ncol=6, fontsize=9)
    fig.suptitle(STEM + ' | ' + mode + '\nEqual metre scale across X/Y/Z; AKF race fix; antenna lever arm uncorrected', fontsize=11, y=.99)
    fig.tight_layout(rect=(0, 0, 1, .79))
    for ext in ['png', 'svg']:
        fig.savefig(OUT / (STEM + '-' + protocol + '-components.' + ext), dpi=160)
    plt.close(fig)

assert all(hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest() == h for p, h in sources.items())
(OUT / 'provenance.json').write_text(json.dumps({
    'bag': STEM, 'source_hashes_unchanged': sources, 'metrics_verified': metrics,
    'protocol': 'Unique closest timestamps <=0.05s; no time-offset/scale fitting; independent alignment per estimator',
    'note': 'AKF race fix is experimental; original catastrophic AKF baseline is retained in its original result directory.'
}, indent=2) + '\n')
print('Saved eight PNG/SVG comparison figures to', OUT)
