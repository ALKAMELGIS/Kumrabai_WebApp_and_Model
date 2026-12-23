"""All settings of the pre-field screening model. Change these to use the model at another site."""
BOUNDARY = 'kmz/boundary.kml'      # KML with one polygon
EPSG, CELL, BUFFER = 32628, 30, 3000   # map projection, cell size (m), margin for hydrology (m)
YEARS_S1, YEARS_L8 = ('2019-01-01', '2024-12-31'), ('2019-01-01', '2025-12-31')
WET, DRY = ('07', '08', '09', '10'), ('01', '02', '03')
BASE_DEM, ALT_DEMS = 'glo30', ('srtm', 'fabdem')
CHANNEL_KM2 = 0.5                  # drained area that starts a channel
BUDGET = 0.30                      # share of the site that can be surveyed first
RUNS, WEIGHT_SPREAD, SEED = 1000, 0.30, 42
ROBUST, LOW = 0.90, 0.10           # selection-frequency limits of the decision classes
MIN_BLOCK_HA = 10

# Pairwise judgements (Saaty 1-9), upper triangle, order as in ORDER.
ORDER = ['depression', 'slope', 'lst', 'drainage', 'landcover', 'elevation', 'ndvi', 'aspect']
JUDGEMENTS = [[1, 2, 2, 3, 4, 5, 8, 9], [1, 1, 2, 3, 4, 7, 8], [1, 2, 3, 4, 7, 8], [1, 2, 3, 6, 7],
              [1, 2, 5, 6], [1, 4, 5], [1, 2], [1]]
# Class limits and scores (5 = best).
BREAKS = {
    'depression': ([1.0, 1.5, 2.0], [5, 3, 2, 1]),            # m below spill level
    'slope': ([2.27, 5.8, 9.07, 11.85], [5, 4, 3, 2, 1]),     # degrees
    'lst': ([-0.5, 0.5, 1.5, 2.5], [5, 4, 3, 2, 1]),          # deg C from the site median
    'drainage': ([250, 500, 750, 1000], [5, 4, 3, 2, 1]),     # m to a channel
    'ndvi': ([0.34, 0.42, 0.50, 0.62], [2, 4, 5, 3, 1]),
}
LANDCOVER = {10: 1, 90: 3}         # ESA WorldCover: trees, wetland; all other land scores 5
EXCLUDED = (50, 80)                # built-up, permanent water

# Site selection
SITE_HA = 100                      # land the project needs; candidate sites are squares of about this area
SITE_COUNT = 5                     # number of candidate sites that do not overlap
MIN_INSIDE = 0.98                  # share of a candidate square that must lie inside the boundary
UNUSABLE_DEPTH = 2.0               # m; deeper depressions cannot be used
