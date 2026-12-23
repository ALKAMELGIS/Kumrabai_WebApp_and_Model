"""Steps 2-6. Criteria, AHP weights, weighted overlay, stress tests, decision classes, independent checks."""
import heapq, json, csv, os
from grid import *
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
D = dict(np.load('inputs.npz')); R = {}
open_ = lambda a: float(np.round(a, 4))

# ---- step 2: terrain criteria -------------------------------------------------------------
def slope_aspect(z):
    p = np.pad(z, 1, 'edge'); k = 8*c.CELL
    dx = ((p[:-2, 2:]+2*p[1:-1, 2:]+p[2:, 2:])-(p[:-2, :-2]+2*p[1:-1, :-2]+p[2:, :-2]))/k
    dn = ((p[:-2, :-2]+2*p[:-2, 1:-1]+p[:-2, 2:])-(p[2:, :-2]+2*p[2:, 1:-1]+p[2:, 2:]))/k
    return np.degrees(np.arctan(np.hypot(dx, dn))), np.degrees(np.arctan2(-dx, -dn)) % 360
def hydrology(z):
    """Priority-flood: filled surface, drainage direction and drained area in one pass."""
    h, w = z.shape; f = z.astype(float).copy(); rec = -np.ones(z.size, int); seen = np.zeros(z.shape, bool); q = []; order = []; n = 0
    for i in range(h):
        for j in (range(w) if i in (0, h-1) else (0, w-1)): heapq.heappush(q, (f[i, j], n, i, j)); n += 1; seen[i, j] = True
    while q:
        v, _, i, j = heapq.heappop(q); order.append(i*w+j)
        for a, b in ((-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)):
            y, x = i+a, j+b
            if 0 <= y < h and 0 <= x < w and not seen[y, x]:
                seen[y, x] = True; f[y, x] = max(z[y, x], v); rec[y*w+x] = i*w+j; heapq.heappush(q, (f[y, x], n, y, x)); n += 1
    acc = np.ones(z.size)
    for k in order[::-1]:
        if rec[k] >= 0: acc[rec[k]] += acc[k]
    return f-z, acc.reshape(z.shape)*c.CELL**2/1e6
def score(v, name): b, s = c.BREAKS[name]; return np.array(s, float)[np.digitize(v, b)]
lc = D['landcover']; ndvi = np.nan_to_num(D['ndvi'], nan=np.nanmedian(D['ndvi'][IN])); lst = np.nan_to_num(D['lst'])
RAW, SC = {}, {}
for dem in (c.BASE_DEM, *c.ALT_DEMS):
    z = D[dem]; s, az = slope_aspect(z); dep, area = hydrology(z); dist = nd.distance_transform_edt(area < c.CHANNEL_KM2)*c.CELL
    RAW[dem] = dict(depression=dep, slope=s, drainage=dist, elevation=z, aspect=az)
    south = -np.cos(np.radians(az))
    SC[dem] = dict(depression=score(dep, 'depression'), slope=score(s, 'slope'), lst=score(lst, 'lst'), drainage=score(dist, 'drainage'),
        landcover=np.select([lc == k for k in c.LANDCOVER], list(c.LANDCOVER.values()), 5).astype(float),
        elevation=np.array([5., 3, 1])[np.digitize(z, np.quantile(z[IN], [1/3, 2/3]))], ndvi=score(ndvi, 'ndvi'),
        aspect=np.where(s < 2.27, 5, np.array([1., 2, 3, 4, 5])[np.digitize(south, [-.707, -.383, .383, .707])]))
ok = ~np.isin(lc, c.EXCLUDED)

# ---- step 3: AHP weights ------------------------------------------------------------------
n = len(c.ORDER); A = np.ones((n, n))
for i, row in enumerate(c.JUDGEMENTS):
    for j, v in enumerate(row): A[i, i+j] = v; A[i+j, i] = 1/v
ev, vec = np.linalg.eig(A); k = ev.real.argmax(); lam = ev[k].real; w = np.abs(vec[:, k].real); w /= w.sum(); WT = dict(zip(c.ORDER, w))
R['ahp'] = dict(lambda_max=open_(lam), CI=open_((lam-n)/(n-1)), CR=open_((lam-n)/(n-1)/1.41), weights={k: open_(v) for k, v in WT.items()})

# ---- step 4: overlay and ranking ----------------------------------------------------------
def index(S, w): t = sum(w.values()); return sum(v/t*S[k] for k, v in w.items())*ok
tie = np.random.default_rng(0).random((H, W))*1e-6       # breaks ties so that every map selects the same area
def pick(I, share=c.BUDGET): I = I+tie; return IN & (I >= np.quantile(I[IN], 1-share))
jac = lambda a, b: open_((a & b).sum()/(a | b).sum())
kept = lambda a, b: open_((a & b).sum()/b.sum())         # share of b that is also in a
S0 = SC[c.BASE_DEM]; I0 = index(S0, WT); P0 = pick(I0)
R['index_percentiles_0_25_50_75_100'] = [open_(v) for v in np.percentile(I0[IN], [0, 25, 50, 75, 100])]
R['site_ha'] = round(SITE.area/1e4, 1); R['grid_ha'] = round(IN.sum()*HA, 1); R['priority_ha'] = round(P0.sum()*HA, 1); R['index_cutoff'] = open_(I0[P0].min())
R['class_shares'] = {k: {str(int(s)): open_((S0[k][IN] == s).mean()) for s in (5, 4, 3, 2, 1)} for k in c.ORDER}
R['terrain'] = {d: dict(p1=open_(np.percentile(D[d][IN], 1)), p99=open_(np.percentile(D[d][IN], 99)), slope_lt_5_8=open_((RAW[d]['slope'][IN] < 5.8).mean()),
    channel_share=open_((RAW[d]['drainage'][IN] == 0).mean()), dep_gt={str(t): open_((RAW[d]['depression'][IN] > t).mean()) for t in (.25, .5, 1, 1.5, 2)}) for d in RAW}
R['landcover'] = {str(k): open_((lc[IN] == k).mean()) for k in np.unique(lc[IN])}

# ---- step 5: stress tests -----------------------------------------------------------------
R['dem_test'] = {d: dict(jaccard=jac(P0, pick(index(SC[d], WT))), kept=kept(pick(index(SC[d], WT)), P0)) for d in c.ALT_DEMS}
R['omission'] = {k: dict(kept=kept(pick(index(S0, {a: b for a, b in WT.items() if a != k})), P0)) for k in c.ORDER}
R['oat_min_kept'] = open_(min(kept(pick(index(S0, {**WT, k: WT[k]*f})), P0) for k in WT for f in (.8, 1.2)))
R['equal_weights_kept'] = kept(pick(index(S0, {k: 1 for k in WT})), P0)
R['budget'] = {str(b): dict(kept_in_30=kept(P0, pick(I0, b)) if b < .3 else None) for b in (.2, .4)}
# point sampling + inverse distance weighting (power 2, 12 neighbours) against the direct raster
yy, xx = np.nonzero(IN); pts = np.c_[xx, yy]*c.CELL; v = lst[IN]; tree = lc[IN] == 10; hot = v > np.quantile(v, .75); rng = np.random.default_rng(c.SEED); IDW = {}
for m in (10, 20, 50, 100, 200, 500):
    out = []
    for r in range(40):
        i = rng.choice(len(v), m, False); d, j = cKDTree(pts[i]).query(pts, k=min(12, m)); q = 1/np.maximum(d, 1)**2; t = (q*v[i][j]).sum(1)/q.sum(1)
        g = np.zeros((H, W)); g[IN] = t; S = {**S0, 'lst': score(g, 'lst')}
        out.append([spearmanr(t, v).statistic, (hot & (t > np.quantile(t, .75))).sum()/hot.sum(), np.median(t[tree])-np.median(t[~tree]), kept(pick(index(S, WT)), P0)])
        if r == 0: IDW[m] = np.where(IN, g, np.nan)
    a = np.array(out); R.setdefault('idw', {})[str(m)] = dict(zip(('rho', 'hot_found', 'tree_minus_open', 'kept'), [[open_(x) for x in np.percentile(a[:, k], [50, 10, 90])] for k in range(4)]))
R['lst'] = dict(scenes=len(D['lst_days']), first=str(min(D['lst_days'])), last=str(max(D['lst_days'])), nov_apr=int(sum(x[5:7] in ('11', '12', '01', '02', '03', '04') for x in D['lst_days'])),
    split_half_rho=open_(spearmanr(D['lst_a'][IN], D['lst_b'][IN], nan_policy='omit').statistic), tree_minus_open=open_(np.median(v[tree])-np.median(v[~tree])), p1_p99=[open_(x) for x in np.percentile(v, [1, 99])], sd=open_(v.std()))
# combined test: every run draws a DEM and a set of weights
rng = np.random.default_rng(c.SEED); F = np.zeros((H, W)); dems = (c.BASE_DEM, *c.ALT_DEMS); FW = np.zeros((H, W))
for r in range(c.RUNS):
    ww = {k: x*rng.uniform(1-c.WEIGHT_SPREAD, 1+c.WEIGHT_SPREAD) for k, x in WT.items()}
    F += pick(index(SC[dems[rng.integers(len(dems))]], ww)); FW += pick(index(S0, ww))
F /= c.RUNS; FW /= c.RUNS

# ---- step 6: decision classes, survey blocks, checks --------------------------------------
cls = np.where(F >= c.ROBUST, 3, np.where(F >= c.LOW, 2, 1))*IN
R['decision_ha'] = {n_: [round((cls == i).sum()*HA, 1), open_((cls == i).sum()/IN.sum())] for i, n_ in ((3, 'robust priority'), (2, 'conditional'), (1, 'low priority'))}
R['weights_only_robust'] = open_(((FW >= c.ROBUST) & IN).sum()/IN.sum()); R['single_map_that_is_robust'] = kept(cls == 3, P0); R['single_map_that_is_low'] = kept(cls == 1, P0)
x0, y0, x1, y1 = SITE.bounds; X, Y = np.meshgrid(X0+c.CELL*(np.arange(W)+.5), Y1-c.CELL*(np.arange(H)+.5))
ci, ri = np.clip((X-x0)/((x1-x0)/3), 0, 2).astype(int), np.clip((y1-Y)/((y1-y0)/3), 0, 2).astype(int); R['sectors'] = {}
for r in range(3):
    for q in range(3):
        m = IN & (ri == r) & (ci == q); R['sectors'][('North', 'Centre', 'South')[r]+'-'+('west', 'centre', 'east')[q]] = dict(ha=round(m.sum()*HA, 1), **{d: open_((pick(index(SC[d], WT)) & m).sum()/m.sum()) for d in dems}, robust=open_(((cls == 3) & m).sum()/m.sum()), low=open_(((cls == 1) & m).sum()/m.sum()))
lab, nb = nd.label(nd.binary_opening(cls == 3), np.ones((3, 3))); back = Transformer.from_crs(c.EPSG, 4326, always_xy=True); B = []
for i in range(1, nb+1):
    m = lab == i
    if m.sum()*HA >= c.MIN_BLOCK_HA:
        d = nd.distance_transform_edt(m); a, b = np.unravel_index(d.argmax(), d.shape); lon, lat = back.transform(X[a, b], Y[a, b])
        B.append(dict(ha=round(m.sum()*HA, 1), lat=round(lat, 4), lon=round(lon, 4), median_index=open_(np.median(I0[m])), median_frequency=open_(np.median(F[m])), slope=open_(np.median(RAW[c.BASE_DEM]['slope'][m])), lst=open_(np.median(lst[m])), channel_m=round(float(np.median(RAW[c.BASE_DEM]['drainage'][m]))), i=i))
B.sort(key=lambda x: -x['ha']); blocks = np.zeros((H, W), int)
for k, b in enumerate(B, 1): b['block'] = k; blocks[lab == b.pop('i')] = k
R['blocks'] = B; R['blocks_ha'] = round(sum(b['ha'] for b in B), 1)
wet = (D['water_freq-13'] >= .10) & IN; l2, nw = nd.label(wet, np.ones((3, 3))); sz = np.sort(np.bincount(l2.ravel())[1:])[::-1]*HA
R['radar'] = dict(scenes=int(D['s1_n']), wet_ha=round(wet.sum()*HA, 1), patches=int(nw), largest_ha=[round(float(x), 1) for x in sz[:3]],
    depressions={d: {str(t): dict(share=open_(((RAW[d]['depression'] > t) & IN).sum()/IN.sum()), recall=kept(RAW[d]['depression'] > t, wet), precision=open_(((RAW[d]['depression'] > t) & wet).sum()/max(((RAW[d]['depression'] > t) & IN).sum(), 1))) for t in (.25, .5, 1, 1.5, 2)} for d in dems},
    other_thresholds={str(th): dict(ha=round(((D[f'water_freq{th}'] >= .1) & IN).sum()*HA, 1), recall_base_1m=kept(RAW[c.BASE_DEM]['depression'] > 1, (D[f'water_freq{th}'] >= .1) & IN)) for th in (-12, -13, -14)},
    outside_largest_recall=kept(RAW[c.BASE_DEM]['depression'] > 1, wet & (l2 != np.bincount(l2.ravel())[1:].argmax()+1)), wet_in_robust=open_((wet & (cls == 3)).sum()/(cls == 3).sum()), wet_in_low=open_((wet & (cls == 1)).sum()/wet.sum()))
a, b = (D['landcover_check'] == 2)[IN], tree; po = (a == b).mean(); pe = a.mean()*b.mean()+(1-a.mean())*(1-b.mean()); R['tree_check'] = dict(agreement=open_(po), kappa=open_((po-pe)/(1-pe)), tree_share_check=open_(a.mean()))
R['robust_profile'] = {n_: dict(tree=open_((lc[cls == i] == 10).mean()), slope=open_(np.median(RAW[c.BASE_DEM]['slope'][cls == i])), channel=float(np.median(RAW[c.BASE_DEM]['drainage'][cls == i])), lst=open_(np.median(lst[cls == i])), dep=open_((RAW[c.BASE_DEM]['depression'][cls == i] > 1).mean())) for i, n_ in ((3, 'robust'), (2, 'conditional'), (1, 'low'))}
# ---- step 7: suitability classes and site selection ---------------------------------------
usable = IN & ok & (lc != 10) & (RAW[c.BASE_DEM]['depression'] <= c.UNUSABLE_DEPTH)      # no forest, buildings, water or deep depressions
def jenks(v, k, bins=400):
    h, e = np.histogram(v, bins); x = (e[1:]+e[:-1])/2; W_, S_, Q_ = [np.r_[0, np.cumsum(h*x**p)] for p in (0, 1, 2)]
    sse = lambda i, j: Q_[j]-Q_[i]-np.divide((S_[j]-S_[i])**2, W_[j]-W_[i], out=np.zeros(np.shape(S_[j]-S_[i])), where=(W_[j]-W_[i]) > 0)
    cost = np.array([sse(0, j) for j in range(bins+1)]); back_ = []
    for _ in range(k-1):
        n_, b_ = np.zeros(bins+1), np.zeros(bins+1, int)
        for j in range(1, bins+1): t = cost[:j]+sse(np.arange(j), j); b_[j] = t.argmin(); n_[j] = t.min()
        cost = n_; back_.append(b_)
    cuts, j = [], bins
    for b_ in back_[::-1]: j = b_[j]; cuts.append(e[j])
    return cuts[::-1]
cuts = jenks(I0[usable], 3); suit = np.where(usable, 1+np.digitize(I0, cuts), 0)*IN      # 3 high, 2 moderate, 1 marginal, 0 not suitable
R['suitability'] = dict(limits=[open_(x) for x in cuts], ha={n_: [round(((suit == i) & IN).sum()*HA, 1), open_(((suit == i) & IN).sum()/IN.sum())] for i, n_ in ((3, 'high'), (2, 'moderate'), (1, 'marginal'), (0, 'not suitable'))})
def windows(a, n_): t = np.pad(np.cumsum(np.cumsum(a.astype(float), 0), 1), ((1, 0), (1, 0))); return (t[n_:, n_:]-t[:-n_, n_:]-t[n_:, :-n_]+t[:-n_, :-n_])/n_**2
def choose(I, n_, k):
    s_ = np.where(windows(IN, n_) >= c.MIN_INSIDE, windows(I*usable, n_), -1); out = []; t = s_.copy()
    for _ in range(k):
        i, j = np.unravel_index(t.argmax(), t.shape)
        if t[i, j] <= 0: break
        out.append((int(i), int(j))); t[max(0, i-n_+1):i+n_, max(0, j-n_+1):j+n_] = -1
    return out, s_
side = round((c.SITE_HA*1e4)**.5/c.CELL); cand, base_s = choose(I0, side, c.SITE_COUNT); valid = base_s >= 0
rng = np.random.default_rng(c.SEED); first = np.zeros(len(cand)); top10 = np.zeros(len(cand)); best_hit = np.zeros(len(cand)); ranks = []
for r in range(c.RUNS):
    ww = {k: x*rng.uniform(1-c.WEIGHT_SPREAD, 1+c.WEIGHT_SPREAD) for k, x in WT.items()}
    s_ = np.where(valid, windows(index(SC[dems[rng.integers(len(dems))]], ww)*usable, side), -1); v_ = np.array([s_[q] for q in cand]); ranks.append((-v_).argsort().argsort()+1)
    first[v_.argmax()] += 1; top10 += v_ >= np.quantile(s_[valid], .9); bi, bj = np.unravel_index(s_.argmax(), s_.shape)
    best_hit += [max(0, side-abs(bi-i))*max(0, side-abs(bj-j))/side**2 >= .5 for i, j in cand]
R['sites'] = dict(side_m=side*c.CELL, ha=round(side**2*HA, 1), windows=int(valid.sum()), whole_area=dict(mean_score=open_((I0*usable)[IN].mean()), usable=open_(usable.sum()/IN.sum()), high=R['suitability']['ha']['high'][1]), candidates=[])
sites = np.zeros((H, W), int)
for n_, (i, j) in enumerate(cand):
    m = np.zeros((H, W), bool); m[i:i+side, j:j+side] = True; m &= IN; sites[m] = n_+1; lon, lat = back.transform(X0+(j+side/2)*c.CELL, Y1-(i+side/2)*c.CELL); rr = np.array(ranks)[:, n_]
    R['sites']['candidates'].append(dict(name='ABCDEFGHIJ'[n_], lat=round(lat, 4), lon=round(lon, 4), row=i, col=j, score=open_(base_s[i, j]), usable=open_(usable[m].mean()), high=open_((suit[m] == 3).mean()), robust=open_((cls[m] == 3).mean()), first=open_(first[n_]/c.RUNS), best10=open_(top10[n_]/c.RUNS), near_overall_best=open_(best_hit[n_]/c.RUNS), rank_range=[int(np.percentile(rr, 5)), int(np.median(rr)), int(np.percentile(rr, 95))],
        slope=open_(np.median(RAW[c.BASE_DEM]['slope'][m])), lst=open_(np.median(lst[m])), channel_m=round(float(np.median(RAW[c.BASE_DEM]['drainage'][m]))), trees=open_((lc[m] == 10).mean()), scores={k: open_(S0[k][m].mean()) for k in c.ORDER}))
R['sites']['by_dem_first'] = {d: 'ABCDEFGHIJ'[int(np.argmax([windows(index(SC[d], WT)*usable, side)[q] for q in cand]))] for d in dems}
R['sites']['other_sizes'] = {}
for a_ in (50, 200, 400):
    s2 = round((a_*1e4)**.5/c.CELL); (q,), t = choose(I0, s2, 1); lon, lat = back.transform(X0+(q[1]+s2/2)*c.CELL, Y1-(q[0]+s2/2)*c.CELL); R['sites']['other_sizes'][str(a_)] = dict(lat=round(lat, 4), lon=round(lon, 4), score=open_(t[q]), usable=open_(windows(usable, s2)[q]))
def lead(I): t = windows(I*usable, side); return 'ABCDEFGHIJ'[int(np.argmax([t[q] for q in cand]))]
R['sites']['one_change_first'] = {'equal weights': lead(index(S0, {k: 1 for k in WT})), 'lst omitted': lead(index(S0, {a: b for a, b in WT.items() if a != 'lst'})), **{'without '+k: lead(index(S0, {a: b for a, b in WT.items() if a != k})) for k in c.ORDER}}
R['sites']['weights_20'] = sorted({lead(index(S0, {**WT, k: WT[k]*f})) for k in WT for f in (.8, 1.2)})
rng = np.random.default_rng(c.SEED+1); hit = {}
for m_ in (20, 200):
    n1 = 0
    for r in range(40):
        i = rng.choice(len(v), m_, False); d, j = cKDTree(pts[i]).query(pts, k=12); q = 1/np.maximum(d, 1)**2; g = np.zeros((H, W)); g[IN] = (q*v[i][j]).sum(1)/q.sum(1); n1 += lead(index({**S0, 'lst': score(g, 'lst')}, WT)) == 'A'
    hit[str(m_)] = n1/40
R['sites']['idw_site_A_first'] = hit
json.dump(R, open('results.json', 'w'), indent=1); os.makedirs('rasters', exist_ok=True)
def tif(name, a):
    with rasterio.open(f'rasters/{name}.tif', 'w', driver='GTiff', height=H, width=W, count=1, dtype='float32', crs=f'EPSG:{c.EPSG}', transform=TR, nodata=-9999, compress='deflate') as d: d.write(np.where(IN, a*1.0, -9999).astype('float32'), 1)
for nme, a in dict(suitability_index=I0, single_map_priority=P0, selection_frequency=F, decision_class=cls, suitability_class=suit, candidate_sites=sites, lst_anomaly=lst, radar_water_frequency=D['water_freq-13'], landcover=lc, ndvi=ndvi, **{'score_'+k: S0[k] for k in c.ORDER}, constraint=ok, **{k: RAW[c.BASE_DEM][k] for k in RAW[c.BASE_DEM]}).items(): tif(nme, a)
np.savez_compressed('outputs.npz', I0=I0, P0=P0, F=F, cls=cls, blocks=blocks, suit=suit, sites=sites, lst=lst, wet=wet, ok=ok, **{'score_'+k: S0[k] for k in c.ORDER}, **{f'dep_{d}': RAW[d]['depression'] for d in dems}, **{f'P_{d}': pick(index(SC[d], WT)) for d in dems}, **{f'idw{m}': IDW[m] for m in IDW})
