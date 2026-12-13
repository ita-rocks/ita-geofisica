"""Step 4: figures in results/figures (ASA maps with the complexes, S-curves).
Usage: python scripts/04_figures.py <work dir> [--despiked]"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from ita import baseline as B
WORK = sys.argv[1]; DESPIKED = '--despiked' in sys.argv; W = lambda f: os.path.join(WORK, f)
OUT = os.path.join(os.path.dirname(__file__), '..', 'results', 'figures'); os.makedirs(OUT, exist_ok=True)
CR = (slice(0, 2650), slice(0, 2480))
gt = np.load(W('GT.npy'))[CR]; asa = np.load(W('ita_asa.npy')); nss = np.load(W('ita_nss.npy'))
G = B.Grid(*gt.shape, 183200.0, 8009100.0, 100.0); aoi = G.aoi(gt, asa)
INK, INK2, GRID = '#1f2328', '#5b6168', '#d0d4d8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False})
SEQ = LinearSegmentedColormap.from_list('seq', ['#f4f8fd', '#cce3fd', '#84b9f3', '#338ced', '#1b64be', '#0e3d7e', '#06204a'])
# percentile of the ASA within the AOI (heavy-tailed field: rank display)
s = np.sort(asa[aoi]); pct = np.full(asa.shape, np.nan); pct[aoi] = np.searchsorted(s, asa[aoi]) / s.size
ext = [G.x[0] / 1e3, G.x[-1] / 1e3, G.y[-1] / 1e3, G.y[0] / 1e3]
C = {c[0]: c for c in B.CPX}


def outlines(ax, ids, label=True, fs=8):
    t = np.linspace(0, 2 * np.pi, 120)
    for i in ids:
        _, _, cx, cy = G.ll2ij(C[i][3], C[i][2]); r = C[i][4]
        ax.plot(cx / 1e3 + r * np.cos(t), cy / 1e3 + r * np.sin(t), color='#f47230', lw=1.4)
        if label:
            ax.annotate(C[i][1], (cx / 1e3 + r, cy / 1e3), xytext=(4, 0), textcoords='offset points', fontsize=fs, color=INK, va='center',
                        bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8))


def hero():
    fig, ax = plt.subplots(figsize=(8.2, 7.4), dpi=110)
    im = ax.imshow(np.where(aoi, pct, np.nan), extent=ext, cmap=SEQ, vmin=0.5, vmax=1.0, interpolation='antialiased')
    ids = [c[0] for c in B.CPX if G.disk(c[3], c[2], c[4]).any()]
    outlines(ax, ids)
    _, _, px, py = G.ll2ij(B.PRAT[3], B.PRAT[2])
    ax.plot(px / 1e3, py / 1e3, marker='+', ms=11, mew=1.6, color='#f47230')
    ax.annotate('Pratinha I (blind)', (px / 1e3, py / 1e3), xytext=(-6, 9), ha='right', textcoords='offset points', fontsize=8, color=INK, bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8))
    yy, xx = np.where(aoi); ax.set_xlim(G.x[xx.min()] / 1e3 - 3, G.x[xx.max()] / 1e3 + 3); ax.set_ylim(G.y[yy.max()] / 1e3 - 3, G.y[yy.min()] / 1e3 + 3)
    ax.set_xlabel('Easting (km, EPSG:22523)'); ax.set_ylabel('Northing (km)')
    ax.set_title('Analytic signal amplitude (ASA, +100 m) · GeoSGB 3069 · AOI ∩ survey, 34 934 km²', fontsize=10, color=INK, loc='left')
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02); cb.set_label('ASA percentile within the AOI'); cb.outline.set_visible(False)
    cb.set_ticks([0.5, 0.75, 0.9, 0.99]); cb.set_ticklabels(['≤ p50', 'p75', 'p90', 'p99'])
    if not DESPIKED:
        ax.annotate('N–S stripe: FFT ringing from a spike\nin the SGB AM grid (CROSSCHECK.md §5.1)', (311, 7770), xytext=(328, 7752), fontsize=7.5, color=INK2,
                    arrowprops=dict(arrowstyle='-', color=INK2, lw=0.8), bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.85))
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'asa_aoi.png')); plt.close(fig)


def zoom():
    fig, ax = plt.subplots(figsize=(6.4, 7.6), dpi=110)
    a = np.where(aoi, asa, np.nan)
    im = ax.imshow(np.log10(np.maximum(a, 1e-3)), extent=ext, cmap=SEQ, vmin=-2, vmax=0.5, interpolation='antialiased')
    outlines(ax, ['sn', 'sal1', 'sal2', 'sal3', 'arx', 'tap'])
    xs = [G.ll2ij(C[i][3], C[i][2])[2] / 1e3 for i in ('sn', 'arx', 'tap')]; ys = [G.ll2ij(C[i][3], C[i][2])[3] / 1e3 for i in ('sn', 'arx', 'tap')]
    ax.set_xlim(min(xs) - 22, max(xs) + 26); ax.set_ylim(min(ys) - 14, max(ys) + 14)
    ax.set_xlabel('Easting (km, EPSG:22523)'); ax.set_ylabel('Northing (km)')
    ax.set_title('ASA (+100 m) · Serra Negra, Salitre I–III, Araxá, Tapira', fontsize=10, color=INK, loc='left')
    cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.02); cb.set_label('ASA (nT/m)'); cb.outline.set_visible(False)
    cb.set_ticks([-2, -1, 0]); cb.set_ticklabels(['0.01', '0.1', '1'])
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'asa_complexes.png')); plt.close(fig)


def scurves():
    series = [('ASA (Itá, +100 m)', asa, '#257de0'), ('NSS (Itá, +100 m)', nss, '#f47230'), ('Total gradient (SGB grid)', gt, '#00b894')]
    groups = [('G2 · Serra Negra + Salitre I–III', B.GROUPS['G2']), ('G3 · Araxá', ['arx']), ('G4 · Tapira', ['tap'])]
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.6), dpi=110, sharey=True)
    for ax, (title, ids) in zip(axs, groups):
        poly = np.zeros_like(aoi)
        for i in ids:
            poly |= G.disk(C[i][3], C[i][2], C[i][4])
        n = aoi.sum(); pa = poly[aoi]; npoly = pa.sum(); f = np.logspace(-4.5, 0, 400)
        ax.plot(f, np.minimum(1, f * n / npoly), color=INK2, lw=1, ls=(0, (4, 3)), label='perfect ranking')
        ax.plot(f, f, color=GRID, lw=1, label='random')
        for lab, sc, col in series:
            o = np.argsort(-sc[aoi], kind='stable'); c = np.cumsum(pa[o]) / npoly
            idx = np.clip((f * n).astype(int) - 1, 0, n - 1); ax.plot(f, c[idx], color=col, lw=2, label=lab)
        ax.axhline(0.5, color=GRID, lw=0.8); ax.set_xscale('log'); ax.set_xlim(3e-5, 1); ax.set_ylim(0, 1.02)
        ax.set_title(title, fontsize=9.5, color=INK, loc='left'); ax.set_xlabel('fraction of AOI (decreasing score)')
        ax.grid(axis='x', color=GRID, lw=0.5, alpha=0.6)
    axs[0].set_ylabel('fraction of polygon captured')
    h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=5, frameon=False, fontsize=8.5)
    fig.suptitle('Area-to-capture curves · S(50%) is where a curve crosses 0.5', x=0.01, ha='left', fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0.08, 1, 0.97)); fig.savefig(os.path.join(OUT, 's_curves.png')); plt.close(fig)


hero(); zoom(); scurves()
for f in sorted(os.listdir(OUT)):
    print(f, os.path.getsize(os.path.join(OUT, f)))
