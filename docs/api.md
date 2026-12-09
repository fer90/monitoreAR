# How the page reads a candidate

`scripts/m5_api.py` serves the rows the poller already stored. It does not recompute the 20 K score, and the page does not download NetCDF. Run it from the repository root, after `scripts/m4_poll.py` has created the database:

```bash
.venv/bin/python scripts/m5_api.py
```

The process listens on [http://127.0.0.1:8000/](http://127.0.0.1:8000/) until interrupted. The startup check is `outputs/m5_api.txt`.

## The JSON

`GET /detections` returns candidates only: rows whose status is `emit` or `held_back`, newest scan start first. `since` filters `scan_start`. The stored text is `YYYY-MM-DD HH:MM:SS.t`. A `T` or a trailing `Z` is accepted and compared the same way.

```text
GET /detections?since=2025-10-13T23:24:00Z
```

That call returns every stored candidate at or after 23:24:00, and leaves out the 23:23:54.9 scan. With no `since`, the list is the two Roman emits and the two Flight 11 emits:

| Scan start | Watch | Score | Maximum | Distance | Fire product |
| --- | --- | --- | --- | --- | --- |
| 2026-08-30 11:27:26.1 | lc-39a | 32.43 K | 331.15 K | 15.46 km | no code 10–35 within 20 km. Nearest mask 150 |
| 2026-08-30 11:26:26.1 | lc-39a | 22.13 K | 320.84 K | 0.85 km | code 12, logged, does not hold the row. Nearest mask 12 |
| 2025-10-13 23:24:54.9 | starbase-pad-1 | 45.37 K | 345.55 K | 10.09 km | code 10, 3.39 km, 17.74 MW. Nearest mask 150 |
| 2025-10-13 23:23:54.9 | starbase-pad-1 | 39.29 K | 339.43 K | 1.24 km | no code 10–35 within 20 km. Nearest mask 150 |

Temperatures in the JSON are rounded to 0.01 K, the same precision as the reports. The response also carries the baseline samples, the pad-pixel temperature, the solar zenith, the DQF counts, the saturated flag, the source object key, and `crop_url`.

`GET /coverage` is the newest stored scan for each armed watch, whatever its status, plus any open row in the `gaps` table. On this database Pad 1's newest scan is 2026-11-23 22:40:54.9, sector M2, `sector_not_covering`. LC-39A's newest scan is 2026-08-30 11:59:56.1, sector M2, `sector_not_covering`. Open gap rows: 0. The map draws each pad for that state. A launch marker comes from a candidate row, so the two Roman emits still appear.

## The crop

The crop is a PNG in `outputs/crops/`, named from the object key. `crop_url` points at `/crops/<that file>`. A new candidate is written by the poller from the file it just scored. This script fills in a PNG that is still missing, using a local NetCDF copy when one is already on disk.

Each crop is the window for that watch, geolocated on the fixed grid, with the same colour scale: 283.43 K to 350 K. The open circle is the pad the row belongs to. The white cross is the hottest pixel within 20 km when that pixel is more than 10 K above the crop median and more than 3 km from the pad, which is the mark on the Milestone 1 figure. The 23:23:54.9 hot pixel is the Pad 1 pixel, so that crop has no cross. The 23:24:54.9 hot pixel is 10.09 km away, and the cross is on it. The 11:26:26.1 hot pixel is the LC-39A pixel, so that crop has no cross. The 11:27:26.1 hot pixel is 15.46 km north, and the cross is on it.

## The page

`GET /` reads `monitorear/map.html` on every request. `scripts/m5_map.html` is that same file. The page fetches `/detections` and `/coverage`. The orange points are emitted hot pixels. A held candidate would be gray. The open circles are the pads, Starbase Pad 1 and LC-39A, and neither is a detection. Each point's popup and each card show the crop. The limits on the page are the pixel size at Pad 1, the 60 s revisit, the coverage gap, the 20 K rule, the miss on small vehicles, and the NOAA attribution.

The basemap is OpenStreetMap, loaded in the browser along with Leaflet. The Cafecito control links to `https://cafecito.app/ferno90`. There is no account, no write route, and no alert.

## What this page does not settle

The two points are the Flight 11 scans the threshold was chosen from. The newest stored scan is a later hour when neither mesoscale sector contained the pad. A fire that ignites in view can still be emitted for two scans before the persistence rule holds the third. The coordinate is the hot pixel on the ellipsoid. The 10 km offset is left as measured. The colour scale is the Flight 11 scale, so a much colder night will sit near the bottom of the same range.
