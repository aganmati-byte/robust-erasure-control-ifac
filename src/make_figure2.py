# === IFAC revision: regenerate Figure 2 (fig01_periodic_stability) with corrected y-axis label ===
# Google Colab cell. Uses the repository code (src/robust_erasure.py) and the STORED certified weighted gains
# (results/weighted_periodic_designs.csv), so the curves are exactly those of the paper.
import os, sys, json, time, shutil, subprocess, zipfile
import numpy as np, pandas as pd, matplotlib.pyplot as plt

# 1) Google Drive + output folder
from google.colab import drive, files
drive.mount('/content/drive')
OUT = '/content/drive/MyDrive/IFAC_revision/figure2'
os.makedirs(OUT, exist_ok=True)

# 2) Repository (public)
REPO = '/content/robust-erasure-control-ifac'
if not os.path.isdir(REPO):
    subprocess.run(['git', 'clone', '-q', '--depth', '1',
                    'https://github.com/aganmati-byte/robust-erasure-control-ifac.git', REPO], check=True)
sys.path.insert(0, os.path.join(REPO, 'src'))
from robust_erasure import cheb_nodes, periodic_log_growth

# 3) Same two scenarios as in the paper (run_benchmark.py: scenarios[::2])
scenarios = [(1.2, 3.0, 0.92), (1.5, 4.5, 0.98)]
designs = pd.read_csv(os.path.join(REPO, 'results', 'weighted_periodic_designs.csv'))
def stored_weighted_nodes(lo, hi, q):
    row = designs[(np.isclose(designs.a1, lo)) & (np.isclose(designs.a2, hi)) & (np.isclose(designs.q, q))]
    assert len(row) == 1, f'no stored design for [{lo},{hi}], q={q}'
    return np.array(json.loads(row.iloc[0]['nodes']), dtype=float)

# 4) Curves (log geometric-mean second-moment factor per reception = (1/m) log prod_j rho_j)
NPTS = 1201
jobs = [(lo, hi, q, name) for (lo, hi, q) in scenarios for name in ('Chebyshev m=6', 'Weighted LP m=6')]
curves = {}
t0 = time.time(); total = len(jobs) * NPTS; done = 0
for lo, hi, q, name in jobs:
    nodes = cheb_nodes(lo, hi, 6) if name.startswith('Chebyshev') else stored_weighted_nodes(lo, hi, q)
    aa = np.linspace(lo, hi, NPTS); yy = np.empty(NPTS)
    for i, a in enumerate(aa):
        yy[i] = periodic_log_growth(float(a), q, nodes)
        done += 1
        if done % 200 == 0 or done == total:
            el = time.time() - t0; rem = el / done * (total - done)
            print(f'\r{100*done/total:5.1f}%  elapsed {el:5.1f}s  remaining {rem:5.1f}s', end='')
    yy[np.isneginf(yy)] = np.nan          # exact roots (factor 0) are not drawable on a log scale
    curves[(lo, hi, q, name)] = (aa, yy)
print()

# 5) Figure: two panels stacked vertically, drawn at the printed size (5.4 in = text width of the elsarticle preprint)
#    so that fonts are NOT shrunk when LaTeX scales the figure to the text width.
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10,
                     'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9})
fig, axs = plt.subplots(2, 1, figsize=(5.4, 4.6))
styles = {'Chebyshev m=6': dict(color='tab:blue', ls='-', lw=1.6),
          'Weighted LP m=6': dict(color='tab:orange', ls='-.', lw=1.6)}
for ax, (lo, hi, q) in zip(axs, scenarios):
    for name in ('Chebyshev m=6', 'Weighted LP m=6'):
        aa, yy = curves[(lo, hi, q, name)]
        ax.plot(aa, yy, label=name, **styles[name])
    ax.axhline(0, ls='--', color='black', lw=1)
    ax.grid(alpha=.25)
    ax.set(title=f'$\\Theta=[{lo}, {hi}]$, $q={q}$',
           xlabel='plant pole $a$',
           ylabel='log second-moment factor\nper reception')
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=[0, 0, 1, 0.94], h_pad=0.6)   # legend once, above both panels, never over a curve
pdf_path = os.path.join(OUT, 'fig01_periodic_stability.pdf')
png_path = os.path.join(OUT, 'fig01_periodic_stability.png')
fig.savefig(pdf_path); fig.savefig(png_path, dpi=200)
plt.show()

# 6) Check printed for the log (max over each curve; negative = contraction)
for (lo, hi, q, name), (aa, yy) in curves.items():
    print(f'[{lo}, {hi}] q={q}  {name:16s}  max log factor = {np.nanmax(yy):+.6f}')

# 7) ZIP on Drive + automatic download
zpath = os.path.join(OUT, 'figure2_regenerated.zip')
with zipfile.ZipFile(zpath, 'w') as z:
    z.write(pdf_path, 'fig01_periodic_stability.pdf'); z.write(png_path, 'fig01_periodic_stability.png')
files.download(zpath)
print('Saved to', OUT)
