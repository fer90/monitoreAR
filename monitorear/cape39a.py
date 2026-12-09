"""LC-39A case studies: one Falcon Heavy at a time, the frozen rule.

The watch point is Launch Complex 39A. scripts/cape_lc39a.py runs
NROL-97. scripts/cape_roman.py runs the Roman Space Telescope hour.
Liftoff is a label in the report. The score does not read it.

The rule is the one frozen on Flight 11: hottest usable band-7 pixel
within 20 km, minus the median of that maximum on up to five previous
covering scans, held on the third hot scan or on fire-mask codes 30–35.
Nothing here refits 20 K.

Run from the repository root:

    .venv/bin/python scripts/cape_lc39a.py
    .venv/bin/python scripts/cape_roman.py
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
    "note": "Kennedy LC-39A. This runner does not poll. The live watch is score.WATCH.",
}

# Space Coast Daily reported liftoff at 11:54 p.m. EDT on 1 Oct 2026,
# which is 03:54 UTC on 2 Oct. The target had been 11:53 p.m. ET.
LIFTOFF = datetime(2026, 10, 2, 3, 54, tzinfo=timezone.utc)
WINDOW_START = datetime(2026, 10, 2, 3, 35, tzinfo=timezone.utc)
WINDOW_END = datetime(2026, 10, 2, 4, 12, tzinfo=timezone.utc)

DATA_DIR = ROOT / "data" / "cape"
REPORT_PATH = ROOT / "outputs" / "cape_lc39a.txt"

# NASA and SpaceX: 7:26 a.m. EDT on 30 Aug 2026, which is 11:26 UTC.
# Space Launch Now records 11:26:04 UTC. The score does not read either clock.
ROMAN = {
    "title": "LC-39A case study — Roman Space Telescope, Falcon Heavy, GOES-19 ABI band 7",
    "liftoff": datetime(2026, 8, 30, 11, 26, tzinfo=timezone.utc),
    "extra_liftoff": (
        "NASA and SpaceX give 7:26 a.m. EDT on 30 August 2026. "
        "Space Launch Now records 11:26:04 UTC. This report uses 11:26:00 UTC."
    ),
    "window_start": datetime(2026, 8, 30, 11, 0, tzinfo=timezone.utc),
    "window_end": datetime(2026, 8, 30, 11, 59, 59, tzinfo=timezone.utc),
    "report_path": ROOT / "outputs" / "cape_roman.txt",
    "sample_span": "08:00 through 14:00",
    "sample_day": datetime(2026, 8, 30, tzinfo=timezone.utc),
    "sample_hours": range(8, 15),
    "record_sun": True,
}


def prefixes(window_start=None, window_end=None):
    """Mesoscale hours that contain the window."""
    window_start = WINDOW_START if window_start is None else window_start
    window_end = WINDOW_END if window_end is None else window_end
    found = []
    hour = window_start.replace(minute=0, second=0, microsecond=0)
    last = window_end.replace(minute=0, second=0, microsecond=0)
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
                "start": meta["start"],
                "distance_km": float(haversine_km(PAD_LAT, PAD_LON, lat, lon)),
            }
        )
    return aims


def night_sample(fs, day=None, hours=None):
    """Mid-hour file of each sector. Used only when the launch window misses the pad."""
    if day is None:
        day = datetime(2026, 10, 2, tzinfo=timezone.utc)
    if hours is None:
        hours = range(7)
    samples = []
    for hour in hours:
        start = day.replace(hour=hour, minute=0, second=0, microsecond=0)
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
            print(f"  sample {hour:02d} {sector} cover={row is not None}")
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
        clat, clon = scan_angles_to_latlon(
            float(np.median(x)),
            float(np.median(y)),
            consts["r_eq"],
            consts["r_pol"],
            consts["h_persp"],
            consts["lon0"],
        )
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
            "centre_lat": float(clat),
            "centre_lon": float(clon),
            "centre_km": float(haversine_km(PAD_LAT, PAD_LON, float(clat), float(clon))),
            "dx_km": float(haversine_km(plat, plon, elat, elon)),
            "dy_km": float(haversine_km(plat, plon, nlat, nlon)),
            "zenith_deg": zenith,
            "parallax_km_per_10km": 10.0 * math.tan(math.radians(zenith)),
            "bearing_deg": float(initial_bearing_deg(0.0, consts["lon0"], PAD_LAT, PAD_LON)),
            "platform": str(ds.attrs.get("platform_ID", "")),
        }
    finally:
        ds.close()


def gather(fs, window_start=None, window_end=None):
    window_start = WINDOW_START if window_start is None else window_start
    window_end = WINDOW_END if window_end is None else window_end
    listed = []
    for prefix in prefixes(window_start, window_end):
        found = list_c07(fs, prefix, window_start, window_end)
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


def write_report(rows, missed, listed_n, geometry, aims, night, case=None):
    case = {} if case is None else case
    title = case.get("title", "LC-39A case study — NROL-97 Falcon Heavy, GOES-19 ABI band 7")
    liftoff = case.get("liftoff", LIFTOFF)
    window_start = case.get("window_start", WINDOW_START)
    window_end = case.get("window_end", WINDOW_END)
    report_path = case.get("report_path", REPORT_PATH)
    sample_span = case.get("sample_span", "00:00 through 06:00")
    lines = []
    add = lines.append
    add(title)
    add("")
    add(f"Liftoff reference: {liftoff.isoformat()}  (quoted; not an input to the score)")
    if case.get("extra_liftoff"):
        add(case["extra_liftoff"])
    add(f"Pad: {PAD_LAT:.4f} N, {abs(PAD_LON):.4f} W  (Launch Library 2 pad 87, rounded to 0.0001°)")
    add(f"Window: {fmt_time(window_start)} to {fmt_time(window_end)}")
    add(f"Threshold: {THRESHOLD_K:.0f} K, the Flight 11 constant. This run does not refit it.")
    add(f"Listed {listed_n} mesoscale band-7 files. {len(rows)} contain the pad. {len(missed)} do not.")
    add("")
    if geometry is None:
        add("Neither mesoscale sector contained LC-39A in this window.")
        add("That is a coverage gap. CONUS and full-disk files were not scored.")
        add("This script does not change the poller. Pixel size and satellite zenith still have to come from a file that contains the pad.")
        if case.get("record_sun"):
            sun = float(solar_zenith_deg(PAD_LAT, PAD_LON, liftoff))
            add(
                f"Solar zenith at the quoted liftoff: {sun:.1f}°. "
                "Band 7 still contains reflected sunlight."
            )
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
            add(f"A mid-hour sample from {sample_span} UTC did contain the pad:")
            for item in covered_later:
                add(f"  hour {item['hour']:02d} sector {item['sector']}")
        else:
            add(f"A mid-hour file of each sector from {sample_span} UTC also missed the pad.")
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
        sun = float(solar_zenith_deg(PAD_LAT, PAD_LON, liftoff))
        add("View from the first covering file")
        add(f"  file: {geometry['file']}")
        add(f"  platform_ID: {geometry['platform']}")
        add(f"  fixed-grid origin: {geometry['lon0']:.1f}°")
        add(f"  sector centre: {geometry['centre_lat']:.1f} N, {abs(geometry['centre_lon']):.1f} W, {geometry['centre_km']:.0f} km from the pad")
        add(f"  nearest pixel: {fmt_latlon(geometry['pixel_lat'], geometry['pixel_lon'])}")
        add(f"  distance from the pad to that pixel centre: {geometry['offset_km']:.2f} km")
        add(f"  pixel spacing: {geometry['dx_km']:.2f} km east–west, {geometry['dy_km']:.2f} km north–south")
        add(f"  satellite zenith: {geometry['zenith_deg']:.1f}°")
        add(
            f"  parallax: {geometry['parallax_km_per_10km']:.1f} km on the ground "
            f"for each 10 km of altitude, bearing {geometry['bearing_deg']:.0f}° from the subsatellite point"
        )
        add(f"  solar zenith at the quoted liftoff: {sun:.1f}°")
        add("  Band 7 still contains reflected sunlight.")
        add("  The hot pixel is left on the ellipsoid. This run does not correct parallax.")
        if aims:
            add("")
            add("Where the files that missed the pad were aimed, closest to the quoted liftoff")
            for aim in aims:
                add(
                    f"  sector {aim['sector']}: {aim['count']} files, centre near "
                    f"{aim['lat']:.1f} N, {abs(aim['lon']):.1f} W, "
                    f"{aim['distance_km']:.0f} km from LC-39A, "
                    f"file at {fmt_time(aim['start'])}"
                )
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
                if row.get("fire_file"):
                    meaning = row.get("fire_nearest_meaning") or ""
                    add(
                        f"    fire file: {row['fire_file']}"
                        f"  nearest mask {row.get('fire_nearest_mask')} {meaning}".rstrip()
                    )
                    logged = [hit for hit in row.get("fire_hits") or [] if 10 <= hit["code"] <= 15]
                    if logged:
                        add(
                            f"    codes 10–15 within 20 km of the hot pixel: {len(logged)}. "
                            "Those are logged and do not hold the candidate."
                        )
        add("")
        add("Falcon Heavy side boosters were due back at Cape Canaveral about 7 min 40 s after liftoff.")
        add("A hot pixel on that later scan can be a landing. The distance column is the check.")
        add("SLC-40 is not a second watch point. It sits inside this 20 km window,")
        add("so arming both pads would score one plume twice.")
        add("A miss here is a result about this vehicle and this rule. The 20 K cut stays the Flight 11 constant.")
    text = "\n".join(lines) + "\n"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(text)
    return text


def main(case=None):
    case = {} if case is None else case
    window_start = case.get("window_start", WINDOW_START)
    window_end = case.get("window_end", WINDOW_END)
    liftoff = case.get("liftoff", LIFTOFF)
    fs = s3fs.S3FileSystem(anon=True, client_kwargs={"region_name": "us-east-1"})
    rows, missed, listed_n = gather(fs, window_start, window_end)
    geometry = None
    aims = []
    night = []
    if rows:
        geometry = pad_geometry(rows[0]["path"])
        finalize(rows, fs, {})
        aims = aims_near(missed, liftoff) if missed else []
    else:
        aims = aims_near(missed, liftoff)
        night = night_sample(fs, case.get("sample_day"), case.get("sample_hours"))
    text = write_report(rows, missed, listed_n, geometry, aims, night, case)
    print(text)


if __name__ == "__main__":
    main()
