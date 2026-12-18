#!/usr/bin/env python3
"""Draws figure.webp from the outputs of audit.py.  Usage: python3 figure.py DATA_DIR  (needs matplotlib, pillow, astropy)."""
import sys, os, json
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io.votable import parse
from PIL import Image

D = sys.argv[1] if len(sys.argv) > 1 else 'data'; HERE = os.path.dirname(os.path.abspath(__file__)); ID = 5326021891021427840
R = json.load(open(os.path.join(HERE, 'results.json'))); o = R['orbit']; m = R['metallicity']
rv = parse(f'{D}/{ID}_EPOCH_PARAMETERS_RVS_SINGLE.vot').get_first_table().to_table().to_pandas(); rv = rv[rv.rv_validity_flag]
ph = ((rv.obs_time_rv.values + 2455197.5 - o['T0_bjd']) / o['period_d']) % 1
fld = pd.read_csv(f'{D}/field_cmd.csv'); md = np.load(f'{D}/mass_draws.npy')
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw=dict(width_ratios=[1.15, 1, 1], wspace=0.42))
a = ax[0]; err = np.hypot(rv.radial_velocity_error.values, o['extra_scatter_kms'])
for sh in (0, 1):
    a.errorbar(ph + sh, rv.radial_velocity, yerr=err, fmt='o', ms=3, color='#1f4e9c' if sh == 0 else '#9db3d9', elinewidth=0.6, capsize=0, zorder=3)
xx = np.linspace(0, 2, 400); a.plot(xx, o['gamma_kms'] - o['K1_kms'] * np.sin(2 * np.pi * xx), color='k', lw=1, zorder=2)
a.set(xlabel='Orbital phase', ylabel='Radial velocity (km/s)', xlim=(-0.03, 2.03), ylim=(-340, 250)); a.set_title('One star, 215 km/s, 8.12 h', loc='left')
b = ax[1]; f = fld[fld.mg < 10]
b.scatter(f.bp_rp, f.mg, s=2, color='#b0b0b0', lw=0, rasterized=True)
b.text(1.62, 6.45, 'field stars\n< 100 pc', fontsize=7, color='#6B6B6B', ha='center')
b.plot(m['target']['bp_rp'], m['target']['MG'], marker='*', ms=10, color='#c0392b', mec='k', mew=0.4, ls='none', label='ASAS J091029')
b.plot(m['wide_companion']['bp_rp'], m['wide_companion']['MG'], marker='s', ms=5, color='#1f4e9c', mec='k', mew=0.4, ls='none', label='Co-moving\nM dwarf')
b.annotate('', xy=(m['target']['bp_rp'], m['target']['MG'] - 0.12), xytext=(m['target']['bp_rp'], m['target']['field_median_MG']),
           arrowprops=dict(arrowstyle='->', color='#6B6B6B', lw=0.8))
b.text(m['target']['bp_rp'] - 0.04, 6.05, '1.3 mag\nbelow', fontsize=7, color='#6B6B6B', ha='right', va='center')
b.set(xlim=(0.4, 1.95), ylim=(9.3, 4.6), xticks=[0.5, 1.0, 1.5], xlabel='BP − RP (mag)', ylabel='Absolute G (mag)')
b.legend(loc='lower left', handletextpad=0.3, borderaxespad=0.1); b.set_title('Faint, but not metal-poor', loc='left')
c = ax[2]; M1, M2 = md[1], md[2]; k = np.isfinite(M1)
c.hist2d(M1[k], M2[k], bins=[np.linspace(0.05, 0.6, 56), np.linspace(0.45, 1.15, 50)], cmap='Blues', cmin=1)
c.add_patch(plt.Rectangle((0.11, 0.56), 0.53 - 0.11, 1.07 - 0.56, fill=False, ls='--', lw=0.9, color='#444444'))
c.text(0.52, 1.05, "parent's range", fontsize=7, ha='right', va='top', color='#444444')
c.set(xlim=(0.05, 0.6), ylim=(0.45, 1.15), xlabel='Visible star mass (M$_\\odot$)', ylabel='Companion mass (M$_\\odot$)')
c.set_title('Stripped star, dark partner', loc='left')
for A_, L_ in zip(ax, 'abc'): A_.text(-0.18, 1.02, L_, transform=A_.transAxes, fontweight='bold', fontsize=10, va='bottom')
png = os.path.join(HERE, 'figure.png'); fig.savefig(png, dpi=200, bbox_inches='tight'); plt.close(fig)
Image.open(png).save(os.path.join(HERE, 'figure.webp'), 'WEBP', quality=85); os.remove(png)
