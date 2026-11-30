# Season-to-date snowfall map for WSI Max

Builds the "Total Snow So Far This Season" layer (contours plus 0.1"+ totals) from NWS CLI reports
(IEM: `https://mesonet.agron.iastate.edu/geojson/cli.py?dt=YYYY-MM-DD&fmt=csv`) and publishes it to a fixed URL every morning.

**WSI Max URL:** `https://<github-user>.github.io/season-snow-map/season_snow.kmz`

Other layers at the same address: `season_snow_contours.kmz`, `season_snow_totals.kmz`, `season_snow_zeros.kmz`, `season_snow_ALL.kmz`.

- Runs daily at 13:17 UTC. Actions tab -> "Build season snowfall KMZ" -> **Run workflow** to refresh by hand.
- Uses the newest day with at least 150 stations reporting season snowfall (normally yesterday).
- Run locally: `python3 snowmap.py --fetch season_snow` or `python3 snowmap.py cli.csv season_snow`.
