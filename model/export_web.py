"""Step 8. Pack the score grids and display layers for the web application (web/data.js, web/basemap.jpg)."""
import json, base64, gzip, sys
exec(open('model.py').read().split("# ---- step 5")[0])          # steps 2-4: scores, weights, base ranking
from PIL import Image
OUT = sys.argv[1] if len(sys.argv) > 1 else 'web'
r, q = np.nonzero(IN); r0, r1, q0, q1 = r.min()-1, r.max()+2, q.min()-1, q.max()+2; cut = np.s_[r0:r1, q0:q1]
O = np.load('outputs.npz'); dems = [c.BASE_DEM, *c.ALT_DEMS]; own = ['depression', 'slope', 'drainage', 'elevation', 'aspect']
G, M = {}, {}
G['in'] = IN*1; G['ok'] = ok*1
for d in dems:
    for k in own: G[f'{k}_{d}'] = SC[d][k]
for k in ('lst', 'landcover', 'ndvi'): G[k] = SC[c.BASE_DEM][k]
G['lst_idw'] = score(np.nan_to_num(O['idw20']), 'lst')
def cont(n, a, lo, hi): G['v_'+n] = np.clip(np.round((a-lo)/(hi-lo)*255), 0, 255); M[n] = [lo, hi]
for d in dems: cont('elevation_'+d, D[d], 55, 95); cont('depression_'+d, RAW[d]['depression'], 0, 5)
cont('slope', RAW[c.BASE_DEM]['slope'], 0, 15); cont('drainage', RAW[c.BASE_DEM]['drainage'], 0, 1530); cont('lst', lst, -8, 8); cont('lst_idw', np.nan_to_num(O['idw20']), -8, 8); cont('ndvi', ndvi, 0, 1)
G['v_radar'] = O['wet']*1; G['v_lc'] = lc
buf = b''.join(np.asarray(a)[cut].astype('uint8').tobytes() for a in G.values())
h, w_ = r1-r0, q1-q0; ox, oy = X0+q0*c.CELL, Y1-r0*c.CELL
inv = Transformer.from_crs(c.EPSG, 4326, always_xy=True); cor = [inv.transform(ox+i*w_*c.CELL, oy-j*h*c.CELL) for j in (0, 1) for i in (0, 1)]
meta = dict(w=int(w_), h=int(h), cell=c.CELL, layers=list(G), ranges=M, order=c.ORDER, own=own, dems=dems, weights=WT, corners=cor, robust=c.ROBUST, low=c.LOW, budget=c.BUDGET, spread=c.WEIGHT_SPREAD, runs=c.RUNS, minInside=c.MIN_INSIDE, siteHa0=c.SITE_HA, judgements=c.JUDGEMENTS,
            boundary=[[(x-ox)/c.CELL, (oy-y)/c.CELL] for x, y in SITE.exterior.coords], siteHa=round(SITE.area/1e4, 1), image=[int(-q0), int(-r0), W, H])
os.makedirs(OUT, exist_ok=True); z = gzip.compress(buf, 9)
open(OUT+'/data.js', 'w').write('window.KUM='+json.dumps(meta)+';window.KUM.gz="'+base64.b64encode(z).decode()+'";')
rgb = np.clip((D['rgb']-1000)/1900, 0, 1)**.75; Image.fromarray((np.nan_to_num(rgb)*255).astype('uint8')).save(OUT+'/basemap.jpg', quality=80, optimize=True)   # site plus 3 km
print(h, w_, len(G), 'KB', len(z)//1024)
np.savez('web_ref.npz', P0=P0[cut], F=O['F'][cut], cls=O['cls'][cut], I0=I0[cut], suit=O['suit'][cut])
