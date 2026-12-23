"""Step 7. Figures for the paper (300 dpi, colour-blind-safe palettes)."""
import json
from grid import *
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, LightSource
from matplotlib.patches import Patch, FancyBboxPatch
D, O, R = np.load('inputs.npz'), np.load('outputs.npz'), json.load(open('results.json'))
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 8, 'axes.linewidth': .6})
E_ = (X0, X0+W*c.CELL, Y1-H*c.CELL, Y1); bx, by = np.array(SITE.exterior.coords).T; x0, y0, x1, y1 = SITE.bounds
M = lambda a: np.where(IN, a, np.nan)
def frame(ax, title=None):
    ax.plot(bx, by, 'k', lw=.9); ax.set_xlim(x0-120, x1+120); ax.set_ylim(y0-120, y1+120); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    if title: ax.set_title(title, loc='left', fontsize=8.5)
def scale(ax, col='k'):
    X, Y = x0+80, y0+150
    ax.plot([X, X+2000], [Y, Y], color=col, lw=2, solid_capstyle='butt'); ax.text(X+1000, Y+90, '2 km', ha='center', color=col, fontsize=7.5)
    ax.annotate('N', xy=(X+2550, Y+640), xytext=(X+2550, Y-60), ha='center', color=col, fontsize=8, arrowprops=dict(arrowstyle='-|>', color=col, lw=1))
def leg(ax, items, ncol, y=-.0): ax.legend(handles=[Patch(fc=a, ec='#555', lw=.4, label=b) for a, b in items], loc='upper center', bbox_to_anchor=(.5, y), ncol=ncol, frameon=False, fontsize=7, handlelength=1.1, columnspacing=1)
def cat(ax, a, cols): ax.imshow(M(a), extent=E_, cmap=ListedColormap(cols), norm=BoundaryNorm(np.arange(len(cols)+1)-.5, len(cols)), interpolation='nearest')
def save(n): plt.savefig(f'figures/Figure_{n}.png', dpi=300); plt.close()

# 1 study area
f, ax = plt.subplots(figsize=(7.48, 5.9)); rgb = np.clip((D['rgb']-1000)/1900, 0, 1)**.75; ax.imshow(rgb, extent=E_, interpolation='bilinear')
ax.plot(bx, by, color='#ffd400', lw=1.8); ax.set_xlim(x0-300, x1+300); ax.set_ylim(y0-300, y1+300)
g = Transformer.from_crs(4326, c.EPSG, always_xy=True); ym = (y0+y1)/2
ax.set_xticks([g.transform(l, 8.555)[0] for l in (-12.12, -12.09, -12.06)], ['12.12° W', '12.09° W', '12.06° W']); ax.set_yticks([g.transform(-12.09, l)[1] for l in (8.53, 8.55, 8.57)], ['8.53° N', '8.55° N', '8.57° N']); ax.tick_params(length=3)
X, Y = x0-150, y0-120; ax.plot([X, X+2000], [Y, Y], color='w', lw=3, solid_capstyle='butt'); ax.text(X+1000, Y+90, '2 km', ha='center', color='w'); ax.annotate('N', xy=(X+2550, Y+750), xytext=(X+2550, Y), ha='center', color='w', fontsize=10, arrowprops=dict(arrowstyle='-|>', color='w', lw=1.4))
plt.tight_layout(); save(1)

# 2 workflow
f, ax = plt.subplots(figsize=(7.48, 5.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 72); ax.axis('off')
def box(x, y, w, h, head, txt, col): ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=.8', fc=col, ec='#333', lw=.8)); ax.text(x+w/2, y+h-2.4, head, ha='center', va='center', fontsize=8.3, weight='bold'); ax.text(x+w/2, y+(h-4)/2, txt, ha='center', va='center', fontsize=7.5, linespacing=1.4)
def arr(a, b): ax.annotate('', xy=b, xytext=a, arrowprops=dict(arrowstyle='-|>', lw=1, color='#333', shrinkA=0, shrinkB=0))
g1, g2, g3 = '#eef3f8', '#fdf2e3', '#e8f3ea'
box(1, 53, 29, 17, '1. Open inputs', 'Elevation (3 DEMs), Landsat 8,\nSentinel-1, Sentinel-2, land cover\nread as rasters, never as points', g1)
box(35.5, 53, 29, 17, '2. Criterion screen', 'Drop criteria that do not vary\nor have < 10 source cells\n(here soil and rainfall)', g1)
box(70, 53, 29, 17, '3. Scores and weights', '8 criteria scored 1–5\nAHP weights\nConsistency ratio < 0.10', g1)
box(35.5, 30, 29, 16, '4. Suitability and sites', 'Suitability index and classes\nAll squares of the project size\ncompared; five best kept', g1)
box(1, 30, 29, 16, '5. Stress tests', 'Other DEMs, interpolated LST,\nomitted criteria, changed weights,\n1000 combined runs', g2)
box(70, 30, 29, 16, 'Independent checks', 'Wet-season radar water,\nsecond land cover map,\nsplit-half LST', g2)
box(18, 5, 64, 17, '6. Site decision', 'Recommended site and how often it ranks first\nStability of each cell: robust, conditional or low priority\nPlan for the field survey of the best sites', g3)
arr((30, 61.5), (35.5, 61.5)); arr((64.5, 61.5), (70, 61.5)); ax.plot([84.5, 84.5, 50], [53, 49.5, 49.5], color='#333', lw=1); arr((50, 49.5), (50, 46)); arr((35.5, 38), (30, 38)); arr((64.5, 38), (70, 38)); arr((15.5+6, 30), (15.5+6, 22)); arr((78.5, 30), (78.5, 22))
plt.subplots_adjust(0, 0, 1, 1); save(2)

# 3 criteria scores
nm = dict(depression='Depression depth', slope='Slope', lst='Surface temperature', drainage='Distance to channel', landcover='Land cover', elevation='Elevation', ndvi='NDVI', aspect='Aspect')
C5 = ['#8c510a', '#d8b365', '#f0ead6', '#80cdc1', '#01665e']; f, axs = plt.subplots(4, 2, figsize=(7.48, 10.2))
for ax, k, l in zip(axs.flat, c.ORDER, 'abcdefgh'): cat(ax, O['score_'+k]-1, C5); frame(ax, f"({l}) {nm[k]} (weight {R['ahp']['weights'][k]*100:.1f}%)")
scale(axs[0, 0]); f.legend(handles=[Patch(fc=a, ec='#555', lw=.4, label=b) for a, b in zip(C5, ('1 (least suitable)', '2', '3', '4', '5 (most suitable)'))], loc='lower center', ncol=5, frameon=False)
plt.subplots_adjust(.01, .04, .99, .975, .03, .10); save(3)

# 4 index and single map
f, axs = plt.subplots(1, 2, figsize=(7.48, 3.5)); im = axs[0].imshow(M(np.where(O['ok'], O['I0'], np.nan)), extent=E_, cmap='YlGnBu', vmin=3, vmax=5, interpolation='nearest'); frame(axs[0], '(a) Suitability index'); scale(axs[0])
cb = f.colorbar(im, cax=f.add_axes([.06, .085, .38, .03]), orientation='horizontal', extend='min'); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=7)
SC_ = ['#d0d0d0', '#fdd49e', '#78c679', '#006837']; cat(axs[1], O['suit'], SC_); frame(axs[1], '(b) Suitability classes'); leg(axs[1], [(SC_[3], 'High'), (SC_[2], 'Moderate'), (SC_[1], 'Marginal'), (SC_[0], 'Not suitable')], 4)
plt.subplots_adjust(.01, .14, .99, .93, .04); save(4)

# 5 candidate sites
f, axs = plt.subplots(1, 2, figsize=(7.48, 3.6), gridspec_kw=dict(width_ratios=[1.25, 1])); ax = axs[0]; cat(ax, O['suit'], SC_); frame(ax, '(a) Candidate sites'); scale(ax); si = R['sites']; n = round(si['side_m']/c.CELL)
def squares(ax):
    for k in si['candidates']:
        X, Y = X0+k['col']*c.CELL, Y1-k['row']*c.CELL; a = k['name'] == 'A'
        ax.plot([X, X+n*c.CELL, X+n*c.CELL, X, X], [Y, Y, Y-n*c.CELL, Y-n*c.CELL, Y], color='k', lw=2.4 if a else 1.3); ax.text(X+n*c.CELL/2, Y-n*c.CELL/2, k['name'], ha='center', va='center', fontsize=9, weight='bold', bbox=dict(boxstyle='circle,pad=.22', fc='#ffd84d' if a else 'w', ec='k', lw=.7))
squares(ax); ax = axs[1]; K = si['candidates'][::-1]; ax.barh(range(5), [k['first']*100 for k in K], color=['#9aa5ad']*4+['#006837'], height=.6); ax.set_yticks(range(5), [f"Site {k['name']}" for k in K]); ax.tick_params(axis='y', length=0)
for q, k in enumerate(K): ax.text(k['first']*100+1.5, q, f"{k['first']*100:.1f}%", va='center', fontsize=8)
ax.set_xlim(0, 104); ax.set_xlabel('Runs in which the site ranks first (%)'); ax.set_title('(b) Result of 1000 combined runs', loc='left', fontsize=8.5)
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
plt.subplots_adjust(.01, .14, .985, .93, .20); save(5)

# 5 interpolation
f, axs = plt.subplots(2, 2, figsize=(7.48, 6.6)); kw = dict(extent=E_, cmap='RdBu_r', vmin=-4, vmax=4, interpolation='nearest')
for ax, a, t in ((axs[0, 0], O['lst'], '(a) Direct raster'), (axs[0, 1], O['idw20'], '(b) IDW from 20 points'), (axs[1, 0], O['idw200'], '(c) IDW from 200 points')): im = ax.imshow(M(a), **kw); frame(ax, t)
scale(axs[0, 0]); cx = f.add_axes([.06, .065, .38, .016]); cb = f.colorbar(im, cax=cx, orientation='horizontal'); cb.outline.set_visible(False); cb.set_label('Surface temperature, difference from site median (°C)', fontsize=7.5); cb.ax.tick_params(labelsize=7)
ax = axs[1, 1]; m = [10, 20, 50, 100, 200, 500]
for key, col, lb, dy in (('kept', '#225ea8', 'Selected land unchanged', 4), ('rho', '#b35806', 'Rank correlation with raster', -9)):
    q = np.array([R['idw'][str(i)][key] for i in m]); ax.fill_between(m, q[:, 1], q[:, 2], color=col, alpha=.18, lw=0); ax.plot(m, q[:, 0], 'o-', color=col, lw=1.5, ms=4); ax.text(11, dict(kept=.80, rho=.10)[key], lb, color=col, fontsize=7.5)
ax.set_xscale('log'); ax.set_xticks(m, m); ax.minorticks_off(); ax.set_ylim(0, 1); ax.set_xlabel('Number of sample points'); ax.set_ylabel('Share or coefficient'); ax.set_title('(d) Loss caused by interpolation', loc='left', fontsize=8.5)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
plt.subplots_adjust(.01, .11, .985, .96, .17, .13); p = ax.get_position(); ax.set_position([p.x0+.035, p.y0, p.width-.035, p.height]); save(6)

# 6 depressions
f, axs = plt.subplots(2, 2, figsize=(7.48, 6.4))
for ax, d, t in ((axs[0, 0], 'glo30', '(a) GLO-30 (base model)'), (axs[0, 1], 'srtm', '(b) SRTM'), (axs[1, 0], 'fabdem', '(c) FABDEM')):
    a = (O['dep_'+d] > 1)*1; a[O['wet']] = 2; cat(ax, a, ['#eeeeee', '#4393c3', '#d6604d']); frame(ax, f"{t}: {R['terrain'][d]['dep_gt']['1']*100:.1f}% of site")
scale(axs[0, 0]); leg(axs[1, 0], [('#4393c3', 'Depression > 1 m'), ('#d6604d', 'Radar water (Sentinel-1)')], 2)
ax = axs[1, 1]; t = [.25, .5, 1, 1.5, 2]
for d, col, ls, l in (('srtm', '#b35806', 's-', 'SRTM'), ('glo30', '#225ea8', 'o-', 'GLO-30'), ('fabdem', '#1b7837', '^-', 'FABDEM')): ax.plot(t, [R['terrain'][d]['dep_gt'][str(i)]*100 for i in (.25, .5, 1, 1.5, 2)], ls, color=col, ms=4, lw=1.5, label=l)
ax.legend(frameon=False, fontsize=7.5); ax.set_ylim(0, 35); ax.set_xticks(t); ax.set_xlabel('Depth threshold (m)'); ax.set_ylabel('Share of site mapped as depression (%)'); ax.set_title('(d) Effect of the depth threshold', loc='left', fontsize=8.5)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
plt.subplots_adjust(.01, .085, .985, .96, .17, .14); p = ax.get_position(); ax.set_position([p.x0+.035, p.y0, p.width-.035, p.height]); save(7)

# 7 which choice matters
f, ax = plt.subplots(figsize=(5.51, 3.5)); T = [('Any one weight ±20%', R['oat_min_kept'], 0), ('LST interpolated from 200 points', R['idw']['200']['kept'][0], 1), ('FABDEM instead of GLO-30', R['dem_test']['fabdem']['kept'], 1), ('Equal weights', R['equal_weights_kept'], 0), ('LST interpolated from 20 points', R['idw']['20']['kept'][0], 1), ('SRTM instead of GLO-30', R['dem_test']['srtm']['kept'], 1), ('LST criterion omitted', R['omission']['lst']['kept'], 2)]
T.sort(key=lambda x: -x[1]); col = ['#8073ac', '#e08214', '#777777']
for i, (l, v, k) in enumerate(T): ax.barh(i, (1-v)*100, color=col[k], height=.62); ax.text((1-v)*100+.7, i, f'{(1-v)*100:.1f}%', va='center', fontsize=8)
ax.set_yticks(range(len(T)), [t[0] for t in T]); ax.invert_yaxis(); ax.set_xlim(0, 42); ax.set_xlabel('Base-model selection that is replaced (%)'); ax.tick_params(axis='y', length=0)
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
ax.legend(handles=[Patch(fc=a, label=b) for a, b in zip(col, ('Weights', 'Input data', 'Criteria'))], frameon=False, fontsize=7.5, loc='upper right'); plt.tight_layout(); save(8)

# 8 decision map
f, axs = plt.subplots(1, 2, figsize=(7.48, 3.55)); im = axs[0].imshow(M(O['F']), extent=E_, cmap='YlGnBu', vmin=0, vmax=1, interpolation='nearest'); frame(axs[0], '(a) Selection frequency, 1000 combined runs'); scale(axs[0])
cb = f.colorbar(im, cax=f.add_axes([.06, .085, .38, .03]), orientation='horizontal'); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=7)
DC = ['#eeeeee', '#fdb863', '#1b7837']; cat(axs[1], O['cls']-1, DC); frame(axs[1], '(b) Decision classes and candidate sites'); squares(axs[1])
leg(axs[1], [(DC[2], 'Robust priority'), (DC[1], 'Conditional'), (DC[0], 'Low priority')], 3); plt.subplots_adjust(.01, .14, .99, .93, .04); save(9)
