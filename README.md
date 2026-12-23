# Kumrabai land screener

A farm project was proposed inside a 5,003.3 ha area at Kumrabai, Sierra Leone, with no field data. This GIS, remote sensing and AHP model rates the land, compares about 41,000 possible 98 ha sites and shows how often the best one wins when data and weights change. English and Arabic (`?lang=ar`).

Steps: AHP weights → suitability classes → site selection → 1000 combined runs.

**This is a desk-based screening. It does not confirm that a site is suitable.**

| Path | What it is |
|---|---|
| `index.html`, `engine.js`, `data.js`, `sheet.js`, `basemap.jpg` | Web application. No server is needed; opening `index.html` also works. |
| `model/` | Python model, settings, results and GeoTIFF outputs. See `model/README.txt`. |
| `tests/compare.js` | Compares the browser engine with the Python model (`node tests/compare.js`). |

## Live site
https://alkamelgis.github.io/Kumrabai_WebApp_and_Model/

The page is laid out as a printed map sheet. Choose another background under *Layers*, or by link: `?basemap=sat`, `s2`, `topo` or `dark`.

If the page is not there yet: open *Settings → Pages*, set *Source* to *GitHub Actions*, then run the workflow *Deploy site to GitHub Pages* from the *Actions* tab.

## Update the application after changing the model
```bash
cd model
python fetch_data.py && python model.py && python export_web.py .. && python export_sheet.py ..
```
Then change the `?v=` numbers of the four files in `index.html`, so that browsers do not reuse old copies.

## Data and licences
Online background maps: Esri World Imagery and other Esri basemaps, under Esri's terms of use; they are not part of this repository. Contains modified Copernicus Sentinel data (2019–2025) and Landsat data from the U.S. Geological Survey. Copernicus DEM GLO-30: © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA; all rights reserved. ESA WorldCover 2021. SRTM. FABDEM V1-2 is CC BY-NC-SA 4.0, so files derived from it (`data.js`, some rasters) are for non-commercial use.
