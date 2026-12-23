"""Step 1. Read all open inputs for the site and save them on the common grid (inputs.npz)."""
import os, json, gzip, shutil, urllib.request
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', GDAL_HTTP_MAX_RETRY='5', GDAL_HTTP_RETRY_DELAY='1')
from concurrent.futures import ThreadPoolExecutor
from grid import *
from scipy.ndimage import uniform_filter
PC = 'https://planetarycomputer.microsoft.com/api/'
V = '/vsicurl/https://'
def search(col, dates, query=None):
    lon, lat = zip(*LL)
    q = dict(collections=[col], bbox=[min(lon), min(lat), max(lon), max(lat)], datetime='/'.join(dates), limit=500)
    if query: q['query'] = query
    r = urllib.request.Request(PC+'stac/v1/search', json.dumps(q).encode(), {'Content-Type': 'application/json'})
    return json.load(urllib.request.urlopen(r, timeout=90))['features']
def many(items, asset, col, how, dtype='float32'):
    t = json.load(urllib.request.urlopen(PC+f'sas/v1/token/{col}'))['token']
    with ThreadPoolExecutor(12) as ex:
        return list(ex.map(lambda x: load(f"/vsicurl/{x['assets'][asset]['href']}?{t}", how, dtype), items))
O = {}
if not os.path.exists('N08W013.hgt'):
    urllib.request.urlretrieve('https://elevation-tiles-prod.s3.amazonaws.com/skadi/N08/N08W013.hgt.gz', 's.gz')
    shutil.copyfileobj(gzip.open('s.gz'), open('N08W013.hgt', 'wb')); os.remove('s.gz')
O['srtm'] = load('N08W013.hgt')
O['glo30'] = load(V+'copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N08_00_W013_00_DEM/Copernicus_DSM_COG_10_N08_00_W013_00_DEM.tif')
O['fabdem'] = load('/vsizip//vsicurl/https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn/N00W020-N10W010_FABDEM_V1-2.zip/N08W013_FABDEM_V1-2.tif')
O['landcover'] = load(V+'esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_N06W015_Map.tif', Resampling.mode, 'uint8')
io = [x for x in search('io-lulc-annual-v02', ('2021-01-01', '2021-12-31')) if x['id'].endswith('2021')]
O['landcover_check'] = many(io, 'data', 'io-lulc-annual-v02', Resampling.mode, 'uint8')[0]
# Landsat 8 surface temperature: every clear pixel, no interpolation
L = search('landsat-c2-l2', c.YEARS_L8, {'platform': {'eq': 'landsat-8'}, 'eo:cloud_cover': {'lt': 60}})
st, qa = many(L, 'lwir11', 'landsat-c2-l2', Resampling.nearest), many(L, 'qa_pixel', 'landsat-c2-l2', Resampling.nearest, 'uint16')
keep, days = [], []
for x, s, q in zip(L, st, qa):
    t = np.where((q & 31 > 0) | (q == 0) | ~(s > 0), np.nan, s*0.00341802+149-273.15)
    if np.isfinite(t[IN]).mean() > 0.9: keep.append(t-np.nanmedian(t[IN])); days.append(x['properties']['datetime'][:10])
keep = np.array(keep)
O['lst'], O['lst_a'], O['lst_b'] = np.nanmedian(keep, 0), np.nanmedian(keep[::2], 0), np.nanmedian(keep[1::2], 0); O['lst_days'] = np.array(days)
# Sentinel-1: how often each cell looks like open water in the rainy season
S = [x for x in search('sentinel-1-rtc', c.YEARS_S1) if x['properties']['datetime'][5:7] in c.WET and 'vv' in x['assets']]
vv = [10*np.log10(np.maximum(uniform_filter(np.nan_to_num(a, nan=1e-3), 3), 1e-5)) for a in many(S, 'vv', 'sentinel-1-rtc', Resampling.average)]
for th in (-12, -13, -14): O[f'water_freq{th}'] = (np.array(vv) < th).mean(0)
O['s1_n'] = len(S)
# Sentinel-2: one cloud-free dry-season scene for NDVI and the background image
for x in sorted(search('sentinel-2-l2a', ('2025-01-01', '2025-12-31'), {'eo:cloud_cover': {'lt': 5}}), key=lambda x: x['properties']['datetime']):
    r = many([x], 'B04', 'sentinel-2-l2a', Resampling.average)[0]; n = many([x], 'B08', 'sentinel-2-l2a', Resampling.average)[0]
    scl = many([x], 'SCL', 'sentinel-2-l2a', Resampling.nearest, 'uint8')[0]
    if np.isin(scl[IN], [0, 3, 8, 9, 10]).mean() < .01:
        O['ndvi'] = (n-r)/(n+r-2000); O['s2_id'] = x['id']; t = json.load(urllib.request.urlopen(PC+'sas/v1/token/sentinel-2-l2a'))['token']
        O['rgb'] = np.stack([load(f"/vsicurl/{x['assets'][b]['href']}?{t}", cell=10) for b in ('B04', 'B03', 'B02')], -1); break
np.savez_compressed('inputs.npz', **O)
print('Landsat scenes', len(keep), '| Sentinel-1 scenes', len(S), '| Sentinel-2', O['s2_id'], '| site ha', round(SITE.area/1e4, 1))
