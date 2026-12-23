PRE-FIELD LAND SCREENING MODEL (Supplementary File S1)

Run
  pip install numpy scipy rasterio pyproj shapely matplotlib
  python fetch_data.py     reads the open data      (inputs.npz, needs internet)
  python model.py          runs model and tests     (results.json, rasters/)
  python figures.py        draws the paper figures  (figures/)

Web application
  python export_web.py ..    packs the score grids (data.js, basemap.jpg)
  python export_sheet.py ..  draws the contour and channel lines (sheet.js, needs internet and contourpy)

Files
  config.py                all settings: boundary, score limits, judgements, survey share, test ranges
  results.json             every number used in the paper
  rasters/                 GeoTIFF, 30 m, EPSG:32628, nodata -9999

Check the overlay yourself in ArcGIS Pro or QGIS (Raster Calculator)
  constraint * (0.2964*score_depression + 0.1939*score_slope + 0.1939*score_lst + 0.1266*score_drainage
              + 0.0855*score_landcover + 0.0597*score_elevation + 0.0251*score_ndvi + 0.0189*score_aspect)
  The result should equal suitability_index.tif to within 0.001.

decision_class.tif: 3 robust priority, 2 conditional, 1 low priority
suitability_class.tif: 3 high, 2 moderate, 1 marginal, 0 not suitable
candidate_sites.tif: 1 to 5 = sites A to E (Table 4), 0 = none

Another site: replace kmz/boundary.kml, set EPSG in config.py, and change the tile names of the
elevation and land cover files in fetch_data.py. Review the score limits and judgements for the crop.

Licences: FABDEM is CC BY-NC-SA 4.0 (non-commercial). To leave it out, set ALT_DEMS = ('srtm',) in config.py
and remove the FABDEM parts of figures.py; the figures and paper values will change.
Copernicus DEM, Sentinel, Landsat and ESA WorldCover are open; keep their source credits.
