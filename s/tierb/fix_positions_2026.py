#!/usr/bin/env python3
"""
fix_positions_2026.py - GPS position fixes for the 2026 HabCam metadata (allimg_2026.RData).

Some 2026 frames carry impossible positions. Rule agreed 2026-11-25:
  * a CLEAR sign mistake is reversed: latitude plausible, longitude positive, the negated
    longitude plausible, AND the corrected position lies within 200 m of the nearest valid
    position recorded within 60 s (so the fix agrees with the track);
  * anything else that is not a plausible position (non-finite, garbage values, a sign flip
    that does not agree with the track) is unusable: the image is not used, annotated or not.
Plausible = latitude 35-45 N, longitude 77-65 W (the survey spans about 37.2-42.2 N, 74.8-67.0 W).

Writes ../data/raw/allimg_2026_position_fixes.csv (one row per frame that needs action):
  image_id, latitude_raw, longitude_raw, action (flip_longitude_sign | exclude), latitude,
  longitude (corrected; empty when excluded), reason, nearest_valid_m, nearest_valid_s
tierb_common.R (annotated images) and tierb_survey.R (survey images) apply it.

Run from s/:  python3 tierb/fix_positions_2026.py      (reads the RData with tierb/rdata_min.py; needs numpy, pandas)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rdata_min import load_rdata  # noqa: E402

LAT_OK, LON_OK = (35.0, 45.0), (-77.0, -65.0)


def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return 2 * 6371000 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rdata", default="../data/raw/allimg_2026.RData")
    ap.add_argument("--out", default="../data/raw/allimg_2026_position_fixes.csv")
    ap.add_argument("--max_dist_m", type=float, default=200)
    ap.add_argument("--max_dt_s", type=float, default=60)
    a = ap.parse_args()

    d = load_rdata(a.rdata)
    cols = next(v["cols"] for v in d.values() if isinstance(v, dict) and "cols" in v)
    m = pd.DataFrame({"image_id": pd.Series(cols["imagename"]).str.replace(r"\.(tif|png)$", "", regex=True),
                      "lat": cols["Latitude"], "lon": cols["Longitude"]}).drop_duplicates("image_id")
    del d, cols
    p = m["image_id"].str.split(".", expand=True)
    m["t"] = (pd.to_datetime(p[1] + p[2].str[:6], format="%Y%m%d%H%M%S")
              + pd.to_timedelta(p[2].str[6:].astype(int), unit="ms")).astype("int64") / 1e9
    fin = np.isfinite(m["lat"]) & np.isfinite(m["lon"])
    ok = fin & m["lat"].between(*LAT_OK) & m["lon"].between(*LON_OK)
    cand = fin & ~ok & m["lat"].between(*LAT_OK) & (-m["lon"]).between(*LON_OK)
    print(f"Frames: {len(m):,}; plausible: {int(ok.sum()):,}; sign-flip candidates: {int(cand.sum()):,}; "
          f"other unusable: {int((~ok & ~cand).sum()):,}")

    v = m[ok].sort_values("t"); tv = v["t"].to_numpy()
    c = m[cand].copy(); tc = c["t"].to_numpy()
    j = np.searchsorted(tv, tc)
    best_d = np.full(len(c), np.inf); best_t = np.full(len(c), np.inf)
    for s in (np.clip(j - 1, 0, len(v) - 1), np.clip(j, 0, len(v) - 1)):
        dt = np.abs(tc - tv[s])
        dd = hav(c["lat"].to_numpy(), -c["lon"].to_numpy(), v["lat"].to_numpy()[s], v["lon"].to_numpy()[s])
        better = dt < best_t
        best_t = np.where(better, dt, best_t); best_d = np.where(better, dd, best_d)
    c["nearest_valid_m"], c["nearest_valid_s"] = best_d, best_t
    agree = (best_t <= a.max_dt_s) & (best_d <= a.max_dist_m)

    flip = c[agree].assign(action="flip_longitude_sign", latitude=lambda x: x["lat"], longitude=lambda x: -x["lon"],
                           reason="longitude sign reversed; corrected position agrees with the track")
    nof = c[~agree].assign(action="exclude", latitude=np.nan, longitude=np.nan,
                           reason="sign flip does not agree with the track")
    rest = m[~ok & ~cand].assign(action="exclude", latitude=np.nan, longitude=np.nan,
                                 reason=np.where(fin[~ok & ~cand], "implausible value", "missing / non-finite"),
                                 nearest_valid_m=np.nan, nearest_valid_s=np.nan)
    out = pd.concat([flip, nof, rest], ignore_index=True).rename(columns={"lat": "latitude_raw", "lon": "longitude_raw"})
    out = out[["image_id", "latitude_raw", "longitude_raw", "action", "latitude", "longitude", "reason",
               "nearest_valid_m", "nearest_valid_s"]].sort_values("image_id")
    out.to_csv(a.out, index=False, float_format="%.7g")
    print(out.groupby(["action", "reason"]).size().to_string())
    print(f"Wrote {a.out}")


if __name__ == "__main__":
    sys.exit(main())
