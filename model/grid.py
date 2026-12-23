"""Common grid: every source raster is resampled straight to it; nothing is sampled to points."""
import re, numpy as np, rasterio
from rasterio.warp import reproject, Resampling, transform_bounds
from rasterio.transform import from_origin
from rasterio.features import geometry_mask
from pyproj import Transformer
from shapely.geometry import Polygon, mapping
import config as c
_t = open(c.BOUNDARY, encoding='utf8').read()
LL = [tuple(map(float, p.split(',')[:2])) for p in re.search(r'<coordinates>(.*?)</', _t, re.S).group(1).split()]
_f = Transformer.from_crs(4326, c.EPSG, always_xy=True)
SITE = Polygon([_f.transform(*p) for p in LL])
_b = SITE.bounds
X0, Y1 = np.floor((_b[0]-c.BUFFER)/c.CELL)*c.CELL, np.ceil((_b[3]+c.BUFFER)/c.CELL)*c.CELL
W, H = int((_b[2]+c.BUFFER-X0)//c.CELL)+1, int((Y1-_b[1]+c.BUFFER)//c.CELL)+1
TR = from_origin(X0, Y1, c.CELL, c.CELL)
IN = ~geometry_mask([mapping(SITE)], (H, W), TR)
HA = c.CELL**2/1e4

def load(src, how=Resampling.bilinear, dtype='float32', cell=None):
    cell = cell or c.CELL; k = c.CELL//cell
    fill = np.nan if dtype == 'float32' else 0
    out = np.full((H*k, W*k), fill, dtype)
    with rasterio.open(src) as d:
        b = transform_bounds(f'EPSG:{c.EPSG}', d.crs, X0-200, Y1-H*c.CELL-200, X0+W*c.CELL+200, Y1+200)
        w = d.window(*b).round_offsets().round_lengths()
        a = d.read(1, window=w, boundless=True, fill_value=d.nodata if d.nodata is not None else 0)
        reproject(a, out, src_transform=d.window_transform(w), src_crs=d.crs, dst_transform=from_origin(X0, Y1, cell, cell),
                  dst_crs=f'EPSG:{c.EPSG}', resampling=how, src_nodata=d.nodata, dst_nodata=fill)
    return out
