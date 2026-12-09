"""LC-39A case study: one Falcon Heavy, the frozen rule.

The watch point is Launch Complex 39A. The launch is NROL-97, a Falcon
Heavy, reported at 03:54 UTC on 2 October 2026. Liftoff is a label in
this report. The score does not read it.

The rule is the one frozen on Flight 11: hottest usable band-7 pixel
within 20 km, minus the median of that maximum on up to five previous
covering scans, held on the third hot scan or on fire-mask codes 30–35.
Nothing here refits 20 K.

Run from the repository root:

    .venv/bin/python scripts/cape_lc39a.py
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta, timezone

import numpy as np
import s3fs
import xarray as xr

from monitorear.geolocate import (
    haversine_km,
    initial_bearing_deg,
    latlon_to_scan_angles,
    projection_constants,
    satellite_zenith_deg,
    scan_angles_to_latlon,
    solar_zenith_deg,
)
from monitorear.goes_io import BUCKET, ROOT, download, list_c07
from monitorear.score import (
    THRESHOLD_K,
    finalize,
    fmt_latlon,
    fmt_time,
    read_watch,
)

# Launch Library 2 pad 87: 28.60822681 N, 80.60428186 W, rounded to
# 0.0001°. A band-7 pixel here is about 2 km across.
PAD_LAT = 28.6082
PAD_LON = -80.6043
WATCH = {
    "name": "lc-39a",
    "lat": PAD_LAT,
    "lon": PAD_LON,
    "armed": False,
    "note": "Kennedy LC-39A. Case study only. Not armed until a mesoscale file contains the pad.",
}

# Space Coast Daily reported liftoff at 11:54 p.m. EDT on 1 Oct 2026,
# which is 03:54 UTC on 2 Oct. The target had been 11:53 p.m. ET.
LIFTOFF = datetime(2026, 10, 2, 3, 54, tzinfo=timezone.utc)
WINDOW_START = datetime(2026, 10, 2, 3, 35, tzinfo=timezone.utc)
WINDOW_END = datetime(2026, 10, 2, 4, 12, tzinfo=timezone.utc)

DATA_DIR = ROOT / "data" / "cape"
REPORT_PATH = ROOT / "outputs" / "cape_lc39a.txt"


def prefixes():
    """Mesoscale hours that contain the window. Day 275 is 2 Oct 2026."""
    found = []
    hour = WINDOW_START.replace(minute=0, second=0, microsecond=0)
    last = WINDOW_END.replace(minute=0, second=0, microsecond=0)
    while hour <= last:
        doy = int(hour.strftime("%j"))
        found.append(f"{BUCKET}/ABI-L1b-RadM/{hour.year}/{doy:03d}/{hour.hour:02d}/")
        hour += timedelta(hours=1)
    return found


def sector_center(path):
    """Latitude and longitude of the middle scan angle. This is where the sector was aimed."""
    ds = xr.open_dataset(path)
    try:
        consts = projection_constants(ds)
        x = np.asarray(ds["x"].values, dtype=np.float64)
        y = np.asarray(ds["y"].values, dtype=np.float64)
        lat, lon = scan_angles_to_latlon(
            float(np.median(x)),
            float(np.median(y)),
            consts["r_eq"],
            consts["r_pol"],
            consts["h_persp"],
            consts["lon0"],
        )
        return float(lat), float(lon)
    finally:
        ds.close()


def aims_near(missed, when):
    """One file per sector, the one closest to `when`, and where that sector was aimed."""
    by = {}
    for key, meta in missed:
        by.setdefault(meta["sector"], []).append((key, meta))
    aims = []
    for sector, items in sorted(by.items()):
        _key, meta = min(items, key=lambda item: abs((item[1]["start"] - when).total_seconds()))
        path = DATA_DIR / meta["name"]
        lat, lon = sector_center(path)
        aims.append(
            {
                "sector": sector,
                "count": len(items),
                "file": meta["name"],
                "lat": lat,
                "lon": lon,
                "distance_km": float(haversine_km(PAD_LAT, PAD_LON, lat, lon)),
            }
        )
    return aims


def night_sample(fs):
    """Mid-hour file of each sector from 00:00 through 06:00 UTC. The launch sits in hour 03."""
    samples = []
    for hour in range(7):
        start = datetime(2026, 10, 2, hour, 0, tzinfo=timezone.utc)
        doy = int(start.strftime("%j"))
        prefix = f"{BUCKET}/ABI-L1b-RadM/{start.year}/{doy:03d}/{hour:02d}/"
        end = start + timedelta(hours=1) - timedelta(microseconds=1)
        listed = list_c07(fs, prefix, start, end)
        by = {}
        for key, meta in listed:
            by.setdefault(meta["sector"], []).append((key, meta))
        for sector, items in sorted(by.items()):
            key, meta = items[len(items) // 2]
            path = download(fs, key, DATA_DIR)
            row = read_watch(path, meta, PAD_LAT, PAD_LON)
            lat, lon = sector_center(path)
            samples.append(
                {
                    "hour": hour,
                    "sector": sector,
                    "listed": len(items),
                    "covers": row is not None,
                    "lat": lat,
                    "lon": lon,
                }
            )
            print(f"  night {hour:02d} {sector} cover={row is not None}")
    return samples


def pad_geometry(path):
    """Nearest pixel, spacing, zenith, and parallax from one covering file."""
    ds = xr.open_dataset(path)
    try:
        consts = projection_constants(ds)
        x = np.asarray(ds["x"].values, dtype=np.float64)
        y = np.asarray(ds["y"].values, dtype=np.float64)
        x0, y0 = latlon_to_scan_angles(
            PAD_LAT, PAD_LON, consts["r_eq"], consts["r_pol"], consts["h_persp"], consts["lon0"]
        )
        ix = int(np.argmin(np.abs(x - x0)))
        iy = int(np.argmin(np.abs(y - y0)))

        def point(i, j):
            lat, lon = scan_angles_to_latlon(
                x[i], y[j], consts["r_eq"], consts["r_pol"], consts["h_persp"], consts["lon0"]
            )
            return float(lat), float(lon)

        plat, plon = point(ix, iy)
        elat, elon = point(min(ix + 1, x.size - 1), iy)
        nlat, nlon = point(ix, min(iy + 1, y.size - 1))
        zenith = float(
            satellite_zenith_deg(
                PAD_LAT, PAD_LON, consts["r_eq"], consts["r_pol"], consts["h_persp"], consts["lon0"]
            )
        )
        return {
            "file": path.name,
            "lon0": consts["lon0"],
            "pixel_lat": plat,
            "pixel_lon": plon,
            "offset_km": float(haversine_km(PAD_LAT, PAD_LON, plat, plon)),
            "dx_km": float(haversine_km(plat, plon, elat, elon)),
            "dy_km": float(haversine_km(plat, plon, nlat, nlon)),
            "zenith_deg": zenith,
            "parallax_km_per_10km": 10.0 * math.tan(math.radians(zenith)),
            "bearing_deg": float(initial_bearing_deg(0.0, consts["lon0"], PAD_LAT, PAD_LON)),
            "platform": str(ds.attrs.get("platform_ID", "")),
        }
    finally:
        ds.close()


def gather(fs):
    listed = []
    for prefix in prefixes():
        found = list_c07(fs, prefix, WINDOW_START, WINDOW_END)
        print(f"{prefix} {len(found)} files in the window")
        listed.extend(found)
    listed.sort(key=lambda item: item[1]["start"])
    rows = []
    missed = []
    for key, meta in listed:
        path = download(fs, key, DATA_DIR)
        print(f"  {path.name}")
        row = read_watch(path, meta, PAD_LAT, PAD_LON)
        if row is None:
            missed.append((key, meta))
            continue
        row["source_key"] = key
        row["watch"] = WATCH["name"]
        row["armed"] = False
        row["path"] = path
        rows.append(row)
    rows.sort(key=lambda row: row["meta"]["start"])
    return rows, missed, len(listed)


def write_report(rows, missed, listed_n, geometry, aims, night):
    lines = []
    add = lines.append
    add("LC-39A case study — NROL-97 Falcon Heavy, GOES-19 ABI band 7")
    add("")
    add(f"Liftoff reference: {LIFTOFF.isoformat()}  (quoted; not an input to the score)")
    add(f"Pad: {PAD_LAT:.4f} N, {abs(PAD_LON):.4f} W  (Launch Library 2 pad 87, rounded to 0.0001°)")
    add(f"Window: {fmt_time(WINDOW_START)} to {fmt_time(WINDOW_END)}")
    add(f"Threshold: {THRESHOLD_K:.0f} K, the Flight 11 constant. This run does not refit it.")
    add(f"Listed {listed_n} mesoscale band-7 files. {len(rows)} contain the pad. {len(missed)} do not.")
    add("")
    if geometry is None:
        add("Neither mesoscale sector contained LC-39A in this window.")
        add("That is a coverage gap. CONUS and full-disk files were not scored.")
        add("The site is not armed. Pixel size and satellite zenith still have to come from a file that contains the pad.")
        add("")
        add("Where the sectors were aimed, from the file closest to the quoted liftoff")
        for aim in aims:
            add(
                f"  sector {aim['sector']}: {aim['count']} files, centre near "
                f"{aim['lat']:.1f} N, {abs(aim['lon']):.1f} W, "
                f"{aim['distance_km']:.0f} km from LC-39A"
            )
            add(f"    {aim['file']}")
        covered_later = [item for item in night if item["covers"]]
        add("")
        if covered_later:
            add("A mid-hour sample from 00:00 to 06:00 UTC did contain the pad:")
            for item in covered_later:
                add(f"  hour {item['hour']:02d} sector {item['sector']}")
        else:
            add("A mid-hour file of each sector from 00:00 through 06:00 UTC also missed the pad.")
            for sector in ("M1", "M2"):
                group = [item for item in night if item["sector"] == sector]
                if not group:
                    continue
                same = all(
                    round(item["lat"], 1) == round(group[0]["lat"], 1)
                    and round(item["lon"], 1) == round(group[0]["lon"], 1)
                    for item in group
                )
                dist = haversine_km(PAD_LAT, PAD_LON, group[0]["lat"], group[0]["lon"])
                if same:
                    add(
                        f"  sector {sector}: {group[0]['lat']:.1f} N, {abs(group[0]['lon']):.1f} W, "
                        f"{dist:.0f} km from LC-39A, on all {len(group)} sampled hours"
                    )
                else:
                    for item in group:
                        dist = haversine_km(PAD_LAT, PAD_LON, item["lat"], item["lon"])
                        add(
                            f"  hour {item['hour']:02d} sector {sector}: "
                            f"{item['lat']:.1f} N, {abs(item['lon']):.1f} W, {dist:.0f} km"
                        )
            add("The launch minute was not a near miss at the edge of a Florida sector.")
    else:
        sun = float(solar_zenith_deg(PAD_LAT, PAD_LON, LIFTOFF))
        add("View from the first covering file")
        add(f"  file: {geometry['file']}")
        add(f"  platform_ID: {geometry['platform']}")
        add(f"  fixed-grid origin: {geometry['lon0']:.1f}°")
        add(f"  nearest pixel: {fmt_latlon(geometry['pixel_lat'], geometry['pixel_lon'])}")
        add(f"  distance from the pad to that pixel centre: {geometry['offset_km']:.2f} km")
        add(f"  pixel spacing: {geometry['dx_km']:.2f} km east–west, {geometry['dy_km']:.2f} km north–south")
        add(f"  satellite zenith: {geometry['zenith_deg']:.1f}°")
        add(
            f"  parallax: {geometry['parallax_km_per_10km']:.1f} km on the ground "
            f"for each 10 km of altitude, bearing {geometry['bearing_deg']:.0f}° from the subsatellite point"
        )
        add(f"  solar zenith at the quoted liftoff: {sun:.1f}°")
        add("  The hot pixel is left on the ellipsoid. This run does not correct parallax.")
        add("")
        add("Covering scans")
        add("  scan start            near K   max20 K   dist km   score K   status")
        for row in rows:
            score = "     -" if row["score_k"] is None else f"{row['score_k']:7.2f}"
            add(
                f"  {fmt_time(row['meta']['start'])}  "
                f"{row['near_bt']:7.2f}  {row['max_bt']:7.2f}  "
                f"{row['max_dist_km']:7.2f}  {score}   {row['status']}"
            )
        emitted = [row for row in rows if row["status"] == "emit"]
        held = [row for row in rows if row["status"] == "held_back"]
        add("")
        add(f"Emitted: {len(emitted)}. Held back: {len(held)}.")
        if not emitted and not held:
            scored = [row for row in rows if row["scored"]]
            peak = max(scored, key=lambda row: row["score_k"]) if scored else None
            if peak is None:
                add("No covering scan had three previous looks, so nothing was scored.")
            else:
                add(
                    f"Largest score: {peak['score_k']:.2f} K at {fmt_time(peak['meta']['start'])} "
                    f"({peak['max_bt']:.2f} K minus baseline {peak['baseline_k']:.2f} K). "
                    f"That is under {THRESHOLD_K:.0f} K."
                )
        else:
            for row in emitted + held:
                add(
                    f"  {row['status']} {fmt_time(row['meta']['start'])}  "
                    f"score {row['score_k']:.2f} K  max {row['max_bt']:.2f} K  "
                    f"{row['max_dist_km']:.2f} km  {fmt_latlon(row['max_lat'], row['max_lon'])}"
                )
                if row["hold_reasons"]:
                    add(f"    hold: {', '.join(row['hold_reasons'])}")
        add("")
        add("SLC-40 is not a second watch point. It sits inside this 20 km window,")
        add("so arming both pads would score one plume twice.")
        add("A miss here is a result about this vehicle and this rule. The 20 K cut stays the Flight 11 constant.")
    text = "\n".join(lines) + "\n"
    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    REPORT_PATH.write_text(text)
    return text


def main():
    fs = s3fs.S3FileSystem(anon=True, client_kwargs={"region_name": "us-east-1"})
    rows, missed, listed_n = gather(fs)
    geometry = None
    aims = []
    night = []
    if rows:
        geometry = pad_geometry(rows[0]["path"])
        finalize(rows, fs, {})
    else:
        aims = aims_near(missed, LIFTOFF)
        night = night_sample(fs)
    text = write_report(rows, missed, listed_n, geometry, aims, night)
    print(text)


if __name__ == "__main__":
    main()
