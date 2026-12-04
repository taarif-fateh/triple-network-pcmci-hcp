"""build Figure 1 and Figure 2."""
import argparse, json, re, sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

ap = argparse.ArgumentParser()
ap.add_argument('--results', required=True, help='folder holding the result .json and report .txt files')
ap.add_argument('--out', default='.', help='folder for the PNG files')
a = ap.parse_args()
R, OUT = Path(a.results), Path(a.out); OUT.mkdir(parents=True, exist_ok=True)

def find(suffix):
    hits = sorted(p for p in R.iterdir() if p.name.endswith(suffix))
    if not hits: sys.exit(f'Missing file ending in "{suffix}" in {R}')
    return hits[-1]

have = {f.name for f in font_manager.fontManager.ttflist}
font = next((f for f in ['Arial', 'Liberation Sans', 'DejaVu Sans'] if f in have), 'sans-serif')
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.family': font, 'font.size': 9, 'axes.edgecolor': '#999999', 'text.color': INK,
                     'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK})

# ---------------- Figure 1 ----------------
paths = ['SN_FPCN', 'SN_DMN', 'FPCN_SN', 'FPCN_DMN', 'DMN_SN', 'DMN_FPCN']
def selected(suffix):
    out = {}
    for line in find(suffix).read_text(encoding='utf-8', errors='replace').splitlines():
        m = re.match(r'(\w+_\w+) SELECTED \(frozen\) r\s+(-?[\d.]+) \[\s*(-?[\d.]+),\s*(-?[\d.]+)\]', line)
        if m and m.group(1) in paths and m.group(1) not in out:   # first block = all 864 subjects
            out[m.group(1)] = tuple(float(x) for x in m.groups()[1:])
    if len(out) != 6: sys.exit(f'{suffix}: found {len(out)} of 6 paths')
    return out
data = {'No deconvolution': selected('nodeconv_all_report.txt'),
        'Wiener (primary)': selected('qc_fixed_lag_report.txt'),
        'Fourier': selected('fourier_all_report.txt')}
(OUT / 'fig1_values.json').write_text(json.dumps(data, indent=1))
col = {'No deconvolution': '#257de0', 'Wiener (primary)': '#f47230', 'Fourier': '#00b894'}
mk = {'No deconvolution': 'o', 'Wiener (primary)': 's', 'Fourier': 'D'}
off = {'No deconvolution': 0.22, 'Wiener (primary)': 0.0, 'Fourier': -0.22}
y = {p: i for i, p in enumerate(paths[::-1])}
fig, ax = plt.subplots(figsize=(6.5, 3.9), dpi=300)
for k in col:
    for j, p in enumerate(paths):
        r, lo, hi = data[k][p]
        ax.plot([lo, hi], [y[p] + off[k]] * 2, color=col[k], lw=2, solid_capstyle='round', zorder=2)
        ax.plot(r, y[p] + off[k], mk[k], color=col[k], ms=6, mec='white', mew=0.8, zorder=3, label=k if j == 0 else None)
ax.axvline(0, color='#777777', lw=1, zorder=1)
ax.set_yticks(list(y.values()), [p.replace('_', ' → ') for p in y])
ax.set_xlim(-0.2, 0.6); ax.set_xlabel('REST1–REST2 Pearson r of the selected coefficient (95% CI)')
ax.xaxis.grid(True, color=GRID, lw=.8); ax.set_axisbelow(True)
for s in ['top', 'right', 'left']: ax.spines[s].set_visible(False)
ax.tick_params(axis='y', length=0)
ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(0.45, 1.0), ncol=3, fontsize=9)
plt.tight_layout(); plt.savefig(OUT / 'fig1.png'); plt.close()

# ---------------- Figure 2 ----------------
def J(suffix): return json.loads(find(suffix).read_text(encoding='utf-8'))['analyses']
h, c = J('h2_h3_results.json'), J('h6c_h3_results.json')
rows = []
def add(label, d, pre=''):
    rows.append((label, d[pre + 'outliers_included']['observed']['delta'], d[pre + 'outliers_excluded']['observed']['delta']))
add('Primary (Wiener), N = 864', h, 'full|')
add('No deconvolution, 864', J('h6a_h3_results.json'))
add('Fourier deconvolution, 864', J('fourier_h3_results.json'))
add('REST1 only, 864', c, 'REST1|')
add('REST2 only, 864', c, 'REST2|')
add('Split half A, 432', h, 'A|')
add('Split half B, 432', h, 'B|')
add('Structural flags removed, 820', J('h6x_h6e_results.json'))
add('FD dropped from adjustment, 864', J('h6x_motion_drop_results.json'))
add('Features FD-residualized, 864', J('motion_fdres_h3_results.json'))
add('Female only, 463', J('h6x_sex_F_results.json'))
add('Male only, 401', J('h6x_sex_M_results.json'))
(OUT / 'fig2_values.json').write_text(json.dumps(rows, indent=1))
n = len(rows)
fig, ax = plt.subplots(figsize=(6.5, 4.3), dpi=300)
for i, (lab, u, v) in enumerate(rows):
    yy = n - 1 - i
    ax.plot([u, v], [yy, yy], color='#bbbbbb', lw=1, zorder=1)
    ax.plot(u, yy, 'o', color='#257de0', ms=6.5, zorder=3, label='Outliers included' if i == 0 else None)
    ax.plot(v, yy, 'o', mfc='white', mec='#257de0', mew=1.5, ms=6.5, zorder=4 if abs(u - v) > 2e-4 else 2.5,
            label='Outliers excluded' if i == 0 else None)
ax.axvline(0, color='#777777', lw=1, zorder=0)
ax.axvline(0.02, color=INK, lw=1.2, ls=(0, (4, 3)), zorder=0)
ax.text(0.0196, n - 0.6, 'Criterion ΔR² = .02', ha='right', va='center', fontsize=8.5, color=INK)
ax.set_yticks(range(n), [r[0] for r in rows[::-1]])
ax.set_xlim(-0.0065, 0.022); ax.set_ylim(-0.6, n - 0.2)
ax.set_xlabel('ΔR² (FC + EC minus FC alone), out-of-fold')
ax.xaxis.grid(True, color=GRID, lw=.8); ax.set_axisbelow(True)
for s in ['top', 'right', 'left']: ax.spines[s].set_visible(False)
ax.tick_params(axis='y', length=0)
ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(0.35, 1.0), ncol=2, fontsize=9)
plt.tight_layout(); plt.savefig(OUT / 'fig2.png'); plt.close()
print('Wrote', OUT / 'fig1.png', 'and', OUT / 'fig2.png', '| font:', font)
