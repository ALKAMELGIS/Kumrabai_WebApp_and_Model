"""Step 9. Contour and channel lines for the map-sheet design of the web application (sheet.js)."""
import base64, gzip, json, os, sys
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR')
from grid import *
import contourpy
from scipy.ndimage import gaussian_filter
from shapely.geometry import LineString
from shapely.ops import linemerge
OUT = sys.argv[1] if len(sys.argv) > 1 else 'web'
TILE = '/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N08_00_W0{0}_00_DEM/Copernicus_DSM_COG_10_N08_00_W0{0}_00_DEM.tif'
STEP = 2                                                       # contour interval, m
r, q = np.nonzero(IN); ox, oy = X0+(q.min()-1)*c.CELL, Y1-(r.min()-1)*c.CELL   # grid origin of data.js
cx, cy = (SITE.bounds[0]+SITE.bounds[2])/2, (SITE.bounds[1]+SITE.bounds[3])/2
w, h = 1000, 520                                               # 30 x 15.6 km, so that a wide screen is filled
x0, y1 = cx-w*c.CELL/2, cy+h*c.CELL/2
el = np.full((h, w), np.nan, 'float32')
for t in ('13', '12'):
    with rasterio.open(TILE.format(t)) as d:
        b = transform_bounds(f'EPSG:{c.EPSG}', d.crs, x0-200, y1-h*c.CELL-200, x0+w*c.CELL+200, y1+200)
        win = d.window(*b).intersection(rasterio.windows.Window(0, 0, d.width, d.height)).round_offsets().round_lengths()
        a = np.full((h, w), np.nan, 'float32')
        reproject(d.read(1, window=win), a, src_transform=d.window_transform(win), src_crs=d.crs, dst_transform=from_origin(x0, y1, c.CELL, c.CELL),
                  dst_crs=f'EPSG:{c.EPSG}', resampling=Resampling.bilinear, dst_nodata=np.nan)
        el = np.where(np.isfinite(el), el, a)
print('missing cells', int(np.isnan(el).sum()))
bad = np.isnan(el)
if bad.any():                                                  # one-cell seam between two tiles
    from scipy.ndimage import distance_transform_edt
    el = el[tuple(distance_transform_edt(bad, return_distances=False, return_indices=True))]
el = gaussian_filter(el, 1.6)
gx, gy = (x0+c.CELL*(np.arange(w)+.5)-ox)/c.CELL, (oy-y1+c.CELL*(np.arange(h)+.5))/c.CELL
G = contourpy.contour_generator(gx, gy, el); groups = {'index': [], 'line': [], 'channel': []}
for z in np.arange(np.floor(el.min()/STEP)*STEP, el.max(), STEP):
    for l in G.lines(z):
        if len(l) < 12: continue
        groups['index' if z % 10 == 0 else 'line'].append(np.array(LineString(l).simplify(.12).coords))
dr = rasterio.open('rasters/drainage.tif').read(1); C = {(y, x) for y, x in zip(*np.nonzero((dr >= 0) & (dr < 1)))}; seg = []
for y, x in C:                                                 # link neighbouring channel cells; skip diagonals that cut a corner
    for a, b in ((0, 1), (1, 0), (1, 1), (1, -1)):
        if (y+a, x+b) in C and not (a and b and ((y, x+b) in C or (y+a, x) in C)): seg.append(((x+.5, y+.5), (x+b+.5, y+a+.5)))
m = linemerge(seg)
for l in getattr(m, 'geoms', [m]):
    p = np.array(l.simplify(.75).coords); p[:, 0] = (X0+p[:, 0]*c.CELL-ox)/c.CELL; p[:, 1] = (oy-Y1+p[:, 1]*c.CELL)/c.CELL; groups['channel'].append(p)
meta = {}; buf = []; n = 0                                     # per line: count, then x, y in tenths of a cell; first point absolute, the rest as steps
for k, L in groups.items():
    meta[k] = [n, 0]
    for p in L:
        i = np.round(p*10).astype(int); d = np.vstack([i[:1], np.diff(i, axis=0)]); assert abs(d).max() < 32000
        buf += [len(i), *d.ravel()]; n += 1+2*len(i)
    meta[k][1] = n
z = gzip.compress(np.array(buf, '<i2').tobytes(), 9); s = base64.b64encode(z).decode()
os.makedirs(OUT, exist_ok=True); open(OUT+'/sheet.js', 'w').write('window.KUMSHEET='+json.dumps(meta)[:-1]+',"step":'+str(STEP)+',"gz":"'+s+'"};')
print({k: len(v) for k, v in groups.items()}, 'elevation', el.min().round(1), el.max().round(1), 'KB', len(s)//1024)
