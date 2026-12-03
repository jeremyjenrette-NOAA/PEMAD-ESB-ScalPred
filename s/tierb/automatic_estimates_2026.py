#!/usr/bin/env python3
"""
automatic_estimates_2026.py - package of the automatic (detector + calibration) estimates for the 2026 HabCam survey.

Takes the outputs of tierb_survey.R for ONE calibration (default arm r0050_d1 = the
two-stage YOLOv12n calibration fitted on all 2026 annotations, transferred forms) and
writes a self-contained folder: per-image corrected counts, per-detection shell
heights, length frequencies, summaries at region / day / tow scale, calibration
performance (10-fold rotating holdout, tierb_effort_cv.R) at image / block / day /
region scale, figures and a README with a data dictionary.

Run from s/ after tierb_survey.R:
    python3 tierb/automatic_estimates_2026.py
Inputs (relative to s/):
    ../data/processed/tierb2026/survey/  survey_images_2026.csv.gz, survey_image_estimates_2026.csv.gz,
                                         survey_detections_p_2026.csv.gz, survey_detections_2026.csv.gz,
                                         survey_arms.csv, survey_totals.csv
    ../data/processed/tierb2026/effort_cv/  effort_cv_predictions.csv, effort_cv_pooled.csv, effort_cv_summary.csv
    ../data/raw/dataset_split_tierb2026.csv, ../data/processed/tierb2026/annotated_meta_2026.csv
    ../data/raw/allimg_2026_position_fixes.csv (fix_positions_2026.py), survey/survey_prep_accounting.csv
Output: ../data/processed/tierb2026/automatic_estimates2026/

Biomass: meat weight from shell height with the region-level shell-height-only models of
Hennen & Hart (2012, J. Shellfish Res. 31:1133-1144, Table 4): W (g) = exp(a + b ln SH(mm)),
GB a = -10.25, b = 2.85; MAB a = -10.80, b = 2.97 (override with --swm_gb / --swm_mab).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates
import matplotlib.ticker
from matplotlib.colors import LogNorm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
try:
    from palette import TWO_STAGE, F1_YOLO, STAGE1_YOLO, INK
except Exception:  # standalone use
    TWO_STAGE, F1_YOLO, STAGE1_YOLO, INK = "#1B9E77", "#D7301F", "#EB6834", "#1A1A1A"
GB_COL, MAB_COL = "#2171B5", "#E6A100"
REG_COL = {"GB": GB_COL, "MAB": MAB_COL}
REG_NAME = {"GB": "Georges Bank", "MAB": "Mid-Atlantic Bight"}
MAX_SH_MM, LF_BIN = 180, 5
LAT_OK, LON_OK = (35.0, 45.0), (-77.0, -65.0)   # plausible survey positions
FRAME_W, FRAME_H, EDGE_PX = 1936, 1216, 1       # left frame (px); edge box = within EDGE_PX of a frame edge
EDGE_SET = "edge-corrected"                     # interior boxes weighted by 1 / P(box fits inside the frame)
SIZE_CLASSES = [(0, 40), (40, 80), (80, 120), (120, 180)]


def fmt(x, d=0):
    return f"{x:,.{d}f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--survey_dir", default="../data/processed/tierb2026/survey")
    ap.add_argument("--cv_dir", default="../data/processed/tierb2026/effort_cv")
    ap.add_argument("--split", default="../data/raw/dataset_split_tierb2026.csv")
    ap.add_argument("--ann_meta", default="../data/processed/tierb2026/annotated_meta_2026.csv")
    ap.add_argument("--out", default="../data/processed/tierb2026/automatic_estimates2026")
    ap.add_argument("--pos_fix", default="../data/raw/allimg_2026_position_fixes.csv")
    ap.add_argument("--swm_gb", default="-10.25,2.85", help="Shell height-meat weight a,b for GB (ln g ~ ln mm)")
    ap.add_argument("--swm_mab", default="-10.80,2.97", help="Shell height-meat weight a,b for MAB")
    ap.add_argument("--arm", default="r0050_d1", help="Calibration arm from tierb_survey.R (r0050_d1 = all annotations)")
    ap.add_argument("--tow_gap_s", type=float, default=600, help="A gap longer than this (s) starts a new tow segment")
    a = ap.parse_args()
    S, CV, out = Path(a.survey_dir), Path(a.cv_dir), Path(a.out)
    fig = out / "figures"; fig.mkdir(parents=True, exist_ok=True)
    arm = a.arm
    t0 = time.time()

    # ------------------------------------------------------------------ images
    cols = ["image_id", "drive", "date", "time", "frame", "other_copy_differs", "n_det", "latitude", "longitude",
            "altitude", "bottom_depth", "field_of_view_sq_meter", "millimeter_per_pixel", "ctd_temperature_celsius",
            "region", "cov_imputed", "exclude", "included", "position_fix"]
    hdr = pd.read_csv(S / "survey_images_2026.csv.gz", nrows=0).columns
    im = pd.read_csv(S / "survey_images_2026.csv.gz", usecols=[c for c in cols if c in hdr],
                     dtype={"image_id": str, "date": str, "time": str, "exclude": str, "position_fix": str},
                     low_memory=False)
    if "position_fix" not in im:
        im["position_fix"] = np.nan
        print("!! survey_images has no position_fix column: rerun tierb_survey.R after fix_positions_2026.py")
    im["position_fix"] = im["position_fix"].fillna("")
    im["exclude"] = im["exclude"].fillna("")
    im["included"] = im["included"].astype(str).str.upper().eq("TRUE")
    im["datetime"] = (pd.to_datetime(im["date"] + im["time"].str[:6], format="%Y%m%d%H%M%S")
                      + pd.to_timedelta(im["time"].str[6:].astype(int), unit="ms"))
    # GPS glitches: finite but impossible positions (e.g. longitude sign flipped to +73), which put
    # MAB images in GB and feed nonsense to the position smooth. tierb_survey.R (before 2026-11-24)
    # only required finite positions, so these are dropped here.
    bad_pos = im["included"] & ~(im["latitude"].between(*LAT_OK) & im["longitude"].between(*LON_OK))
    im.loc[bad_pos, "exclude"] = "implausible GPS position"
    im.loc[bad_pos, "included"] = False
    print(f"Implausible positions dropped: {int(bad_pos.sum())}")
    exc = im[~im["included"]]
    exc[["image_id", "date", "datetime", "latitude", "longitude", "region", "altitude", "exclude"]].rename(
        columns={"exclude": "reason", "altitude": "altitude_m"}).to_csv(out / "excluded_images_2026.csv", index=False)
    n_survey_total = len(im)
    im = im[im["included"]].copy()

    est = pd.read_csv(S / "survey_image_estimates_2026.csv.gz", dtype={"image_id": str},
                      usecols=["image_id", f"f1_count_{arm}", f"stage1_{arm}", f"two_stage_{arm}"])
    est.columns = ["image_id", "f1_count", "stage1_sum", "corrected_count"]
    im = im.merge(est, on="image_id", how="left", validate="one_to_one")
    assert im["corrected_count"].notna().all(), "images without an estimate"

    # tow segments: new segment on a new date or a gap > tow_gap_s
    im = im.sort_values("datetime").reset_index(drop=True)
    gap = im["datetime"].diff().dt.total_seconds().fillna(np.inf)
    new = (gap > a.tow_gap_s) | (im["date"] != im["date"].shift())
    seg = new.cumsum()
    seq_in_day = seg - seg.groupby(im["date"]).transform("min") + 1
    im["tow_id"] = im["date"] + "_t" + seq_in_day.astype(int).map("{:02d}".format)

    # manual counts and 10-fold cross-validated corrected counts for annotated images
    split = pd.read_csv(a.split, usecols=["imagename", "platform", "n_annotations", "transect_block_id"], low_memory=False)
    split = split[split["platform"].eq("primary")].copy()
    split["image_id"] = split["imagename"].str.replace(r"\.[A-Za-z0-9]+$", "", regex=True)
    oof = pd.read_csv(CV / "effort_cv_predictions.csv", dtype={"image_id": str},
                      usecols=["image_id", "region", "transect_block_id", "n_annotations", "f1_count", "stage1",
                               "two_stage", "fraction", "rep", "outer_fold"])
    oof = oof[(oof["fraction"] == 1) & (oof["rep"] == 1)].drop(columns=["fraction", "rep"]).drop_duplicates("image_id")
    im = im.merge(oof[["image_id", "n_annotations", "two_stage"]].rename(
        columns={"n_annotations": "manual_count", "two_stage": "corrected_count_cv"}), on="image_id", how="left")
    im["annotated"] = im["manual_count"].notna()

    im["corrected_density_m2"] = im["corrected_count"] / im["field_of_view_sq_meter"]
    im["position_corrected"] = im["position_fix"].eq("flip_longitude_sign")

    # ------------------------------------------------------------------ detections, shell height, meat weight
    arms = pd.read_csv(S / "survey_arms.csv")
    arms = arms[arms["arm"].eq(arm)].set_index("region")
    thr = arms["f1_threshold"].to_dict()
    dp = pd.read_csv(S / "survey_detections_p_2026.csv.gz", dtype={"image_id": str},
                     usecols=["det_id", "image_id", "region", "conf", "length_px", "length_mm", "edge", "edge_split",
                              "edge_border", f"p_{arm}"])
    dp = dp[dp["image_id"].isin(set(im["image_id"]))]
    box = pd.read_csv(S / "survey_detections_2026.csv.gz", usecols=["det_id", "t_lx", "t_ly", "b_rx", "b_ry", "bw", "bh"])
    dp = dp.merge(box, on="det_id", how="left").rename(columns={f"p_{arm}": "p_true_scallop", "length_mm": "shell_height_mm"})
    for c in ("edge", "edge_split", "edge_border"):
        dp[c] = dp[c].astype(str).str.upper().eq("TRUE")
    dp["above_f1_threshold"] = dp["conf"] >= dp["region"].map(thr)
    swm = {"GB": tuple(map(float, a.swm_gb.split(","))), "MAB": tuple(map(float, a.swm_mab.split(",")))}
    sh_ok = dp["shell_height_mm"].between(0, MAX_SH_MM, inclusive="right")
    ab = dp["region"].map(lambda r: swm[r])
    dp["meat_weight_g"] = np.where(sh_ok, np.exp(ab.str[0] + ab.str[1] * np.log(dp["shell_height_mm"].where(sh_ok, 1))), np.nan)
    # image meat weight = corrected count x p-weighted mean meat weight of the image's measured detections
    # (regional p-weighted mean when the image has none)
    wd = dp[sh_ok]
    img_w = (wd.assign(pw=wd["p_true_scallop"] * wd["meat_weight_g"]).groupby("image_id")
             .agg(pw=("pw", "sum"), p=("p_true_scallop", "sum")))
    img_w = (img_w["pw"] / img_w["p"]).rename("mean_w")
    reg_w = (wd.assign(pw=wd["p_true_scallop"] * wd["meat_weight_g"]).groupby("region")
             .apply(lambda x: x["pw"].sum() / x["p_true_scallop"].sum()))
    im["mean_meat_weight_g"] = im["image_id"].map(img_w).fillna(im["region"].map(reg_w))
    im["meat_weight_g"] = im["corrected_count"] * im["mean_meat_weight_g"]
    im["meat_weight_density_g_m2"] = im["meat_weight_g"] / im["field_of_view_sq_meter"]
    img_out = im.rename(columns={"altitude": "altitude_m", "bottom_depth": "bottom_depth_m",
                                 "ctd_temperature_celsius": "temperature_c", "field_of_view_sq_meter": "image_area_m2",
                                 "millimeter_per_pixel": "mm_per_pixel", "n_det": "n_detections",
                                 "drive": "image_copy", "cov_imputed": "covariates_imputed"})[
        ["image_id", "date", "datetime", "tow_id", "frame", "latitude", "longitude", "region", "altitude_m",
         "bottom_depth_m", "temperature_c", "image_area_m2", "mm_per_pixel", "n_detections", "f1_count", "stage1_sum",
         "corrected_count", "corrected_density_m2", "meat_weight_g", "meat_weight_density_g_m2", "annotated",
         "manual_count", "corrected_count_cv", "image_copy", "other_copy_differs", "covariates_imputed",
         "position_corrected"]]
    img_out.to_csv(out / "images_2026_corrected.csv.gz", index=False, compression="gzip", float_format="%.6g")

    # ------------------------------------------------------------------ detections and lengths
    det_out = dp.rename(columns={"t_lx": "x1_px", "t_ly": "y1_px", "b_rx": "x2_px", "b_ry": "y2_px",
                                 "bw": "box_width_px", "bh": "box_height_px", "conf": "confidence"})[
        ["det_id", "image_id", "region", "confidence", "p_true_scallop", "above_f1_threshold", "shell_height_mm",
         "meat_weight_g", "box_width_px", "box_height_px", "x1_px", "y1_px", "x2_px", "y2_px", "edge", "edge_split", "edge_border"]]
    det_out.to_csv(out / "detections_2026_measured.csv.gz", index=False, compression="gzip", float_format="%.6g")

    reg_tot = im.groupby("region")["corrected_count"].sum()
    reg_bio = im.groupby("region")["meat_weight_g"].sum()
    d = dp[dp["shell_height_mm"].between(0, MAX_SH_MM, inclusive="right")].copy()
    d["bin_mm"] = np.minimum((d["shell_height_mm"] // LF_BIN) * LF_BIN, MAX_SH_MM - LF_BIN).astype(int)
    # Edge correction (minus sampling, Miles-Lantuejoul): boxes cut by a frame edge measure short, and large
    # scallops touch an edge more often. Measure only interior boxes and weight each by 1 / the probability that
    # a box of its size lies fully inside the frame: (W - w - 2e)(H - h - 2e) / (W H).
    d["p_inside"] = (np.clip(FRAME_W - d["bw"].abs() - 2 * EDGE_PX, 0, None)
                     * np.clip(FRAME_H - d["bh"].abs() - 2 * EDGE_PX, 0, None)) / (FRAME_W * FRAME_H)
    interior = d[~d["edge"] & (d["p_inside"] > 0)].copy()
    interior["wt"] = 1 / interior["p_inside"]
    SETS = (("all detections", d.assign(wt=1.0)), (EDGE_SET, interior))
    rows = []
    for set_name, dd in SETS:
        g = dd.assign(pp=dd["p_true_scallop"] * dd["wt"], pw=dd["p_true_scallop"] * dd["wt"] * dd["meat_weight_g"],
                      f1w=dd["above_f1_threshold"] * dd["wt"]).groupby(["region", "bin_mm"]).agg(
            n_weighted=("pp", "sum"), pw=("pw", "sum"), n_f1=("f1w", "sum"))
        full = pd.MultiIndex.from_product([sorted(d["region"].unique()), range(0, MAX_SH_MM, LF_BIN)],
                                          names=["region", "bin_mm"])
        g = g.reindex(full, fill_value=0).reset_index()
        g["edge_set"] = set_name
        g["share"] = g["n_weighted"] / g.groupby("region")["n_weighted"].transform("sum")
        g["share_f1"] = g["n_f1"] / g.groupby("region")["n_f1"].transform("sum")
        g["abundance_corrected"] = g["share"] * g["region"].map(reg_tot)
        g["meat_weight_kg_corrected"] = (g["pw"] / g.groupby("region")["pw"].transform("sum")) * g["region"].map(reg_bio) / 1000
        rows.append(g)
    lf = pd.concat(rows, ignore_index=True)[["region", "edge_set", "bin_mm", "n_weighted", "share",
                                             "abundance_corrected", "meat_weight_kg_corrected", "n_f1", "share_f1"]]
    lf.to_csv(out / "length_frequency_2026.csv", index=False, float_format="%.6g")
    sc = []
    for set_name, dd in SETS:
        for r, x in dd.groupby("region"):
            w = x["p_true_scallop"] * x["wt"]
            row = {"region": r, "edge_set": set_name, "weighted_n": w.sum(),
                   "mean_mm": np.average(x["shell_height_mm"], weights=w),
                   "median_mm": weighted_quantile(x["shell_height_mm"].to_numpy(), w.to_numpy(), 0.5)}
            for lo, hi in SIZE_CLASSES:
                k = (x["shell_height_mm"] >= lo) & (x["shell_height_mm"] < hi if hi < MAX_SH_MM else x["shell_height_mm"] <= hi)
                row[f"share_{lo}_{hi}mm"] = w[k].sum() / w.sum()
            sc.append(row)
    size_summary = pd.DataFrame(sc)
    size_summary.to_csv(out / "size_summary_2026.csv", index=False, float_format="%.4f")
    n_long = int((dp["shell_height_mm"] > MAX_SH_MM).sum())

    # ------------------------------------------------------------------ summaries by scale
    def summarise(df, keys):
        g = df.groupby(keys)
        s = g.agg(images=("image_id", "size"), area_m2=("field_of_view_sq_meter", "sum"),
                  n_detections=("n_det", "sum"), f1_count=("f1_count", "sum"), stage1_sum=("stage1_sum", "sum"),
                  corrected_count=("corrected_count", "sum"), meat_weight_kg=("meat_weight_g", lambda v: v.sum() / 1000),
                  annotated_images=("annotated", "sum"), manual_count_annotated=("manual_count", "sum"),
                  corrected_count_cv_annotated=("corrected_count_cv", "sum"))
        s["corrected_density_m2"] = s["corrected_count"] / s["area_m2"]
        s["f1_density_m2"] = s["f1_count"] / s["area_m2"]
        s["corrected_per_image"] = s["corrected_count"] / s["images"]
        s["meat_weight_g_m2"] = 1000 * s["meat_weight_kg"] / s["area_m2"]
        return s.reset_index()

    by_region = summarise(im, ["region"])
    tot = pd.read_csv(S / "survey_totals.csv")
    tot = tot[tot["arm"].eq(arm)].set_index("region")
    for c in ("manual_density_per_m2", "annotated_f1_density_per_m2", "ratio_expected_density_per_m2",
              "pct_diff_two_stage_vs_ratio"):
        if c in tot:
            by_region[c] = by_region["region"].map(tot[c])
    allrow = summarise(im.assign(all="All"), ["all"]).rename(columns={"all": "region"})
    by_region = pd.concat([by_region, allrow], ignore_index=True)
    by_region.to_csv(out / "summary_by_region_2026.csv", index=False, float_format="%.6g")
    by_day = summarise(im, ["date", "region"])
    by_day.to_csv(out / "summary_by_day_2026.csv", index=False, float_format="%.6g")
    tw = summarise(im, ["tow_id"])
    g = im.groupby("tow_id")
    extra = pd.DataFrame({"date": g["date"].first(), "start": g["datetime"].min(), "end": g["datetime"].max(),
                          "start_lat": g["latitude"].first(), "start_lon": g["longitude"].first(),
                          "end_lat": g["latitude"].last(), "end_lon": g["longitude"].last(),
                          "mean_lat": g["latitude"].mean(), "mean_lon": g["longitude"].mean(),
                          "region": g["region"].agg(lambda s: s.value_counts().index[0]),
                          "share_gb": g["region"].agg(lambda s: (s == "GB").mean())}).reset_index()
    by_tow = extra.merge(tw, on="tow_id")
    by_tow.to_csv(out / "summary_by_tow_2026.csv", index=False, float_format="%.6g")

    # ------------------------------------------------------------------ calibration performance (rotating holdout)
    pooled = pd.read_csv(CV / "effort_cv_pooled.csv")
    pooled = pooled[(pooled["fraction"] == 1) & (pooled["rep"] == 1)]
    perf = pooled[["region", "method", "n_images", "total_true", "total_pred", "pct_bias_total", "bias_lo", "bias_hi",
                   "rmse", "rmse_lo", "rmse_hi", "mae", "r2_1to1", "calibration_slope"]].copy()
    summ_f = CV / "effort_cv_summary.csv"
    if summ_f.exists():
        sm = pd.read_csv(summ_f)
        sm = sm[sm["fraction"] == 1][["region", "method", "fold_sd_bias", "fold_sd_rmse"]]
        perf = perf.merge(sm, on=["region", "method"], how="left")
    perf.to_csv(out / "calibration_performance_cv.csv", index=False, float_format="%.4f")

    oo = oof.merge(split[["image_id"]], on="image_id")
    oo["day"] = oo["image_id"].str.split(".").str[1]
    scales = []
    for scale, keys in (("image", ["image_id"]), ("transect block (20 annotated images)", ["transect_block_id"]),
                        ("day", ["day", "region"]), ("region", ["region"])):
        x = oo.groupby(keys + (["region"] if "region" not in keys else []), as_index=False)[
            ["n_annotations", "f1_count", "two_stage"]].sum()
        for r, xr in list(x.groupby("region")) + [("All", x)]:
            y, yh, yf = xr["n_annotations"], xr["two_stage"], xr["f1_count"]
            scales.append({"scale": scale, "region": r, "units": len(xr), "manual_total": y.sum(),
                           "corrected_total_cv": yh.sum(), "pct_diff_total": 100 * (yh.sum() / y.sum() - 1),
                           "mae": (yh - y).abs().mean(), "rmse": np.sqrt(((yh - y) ** 2).mean()),
                           "r2_1to1": 1 - ((y - yh) ** 2).sum() / ((y - y.mean()) ** 2).sum() if len(xr) > 1 else np.nan,
                           "median_abs_pct_diff": np.nanmedian(np.where(y > 0, 100 * np.abs(yh - y) / y, np.nan))
                           if (y > 0).any() else np.nan,
                           "f1_total": yf.sum()})
    by_scale = pd.DataFrame(scales)
    by_scale.to_csv(out / "calibration_by_scale_cv.csv", index=False, float_format="%.4f")

    # ------------------------------------------------------------------ figures
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK,
                         "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
    # 1 map
    f, ax = plt.subplots(figsize=(7.2, 5.2))
    dens = im["corrected_density_m2"].clip(lower=1e-3)
    hb = ax.hexbin(im["longitude"], im["latitude"], C=im["corrected_density_m2"], reduce_C_function=np.mean,
                   gridsize=140, cmap="viridis", norm=LogNorm(vmin=1e-3, vmax=max(dens.quantile(0.999), 0.01)),
                   mincnt=5, linewidths=0)
    ax.axvline(-71, color="grey", lw=0.6, ls="--"); ax.text(-70.95, im["latitude"].max(), "GB", va="top", fontsize=8)
    ax.text(-71.05, im["latitude"].max(), "MAB", va="top", ha="right", fontsize=8)
    ax.set_aspect(1 / np.cos(np.deg2rad(im["latitude"].mean())))
    ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude")
    cb = f.colorbar(hb, ax=ax, shrink=0.8); cb.set_label("Corrected density (scallops per m², mean per hexagon)")
    ax.set_title("2026 HabCam survey: automatic corrected scallop density (every 5th frame)", loc="left", fontsize=9)
    f.tight_layout(); f.savefig(fig / "fig1_map_corrected_density.png", dpi=250); plt.close(f)

    # 2 density by day
    f, ax = plt.subplots(figsize=(7.2, 3.6))
    for r, x in by_day.groupby("region"):
        x = x[x["images"] >= 200]
        dts = pd.to_datetime(x["date"])
        ax.plot(dts, x["corrected_density_m2"], "-o", color=REG_COL[r], ms=3.5, lw=1, label=f"{REG_NAME[r]} corrected")
        ax.plot(dts, x["f1_density_m2"], ":", color=REG_COL[r], lw=1, label=f"{REG_NAME[r]} uncorrected (F1 count)")
    ax.set_ylabel("Scallops per m²")
    ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.14))
    ax.xaxis.set_major_locator(matplotlib.dates.DayLocator(interval=2))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
        lambda x, _: f"{matplotlib.dates.num2date(x).month}-{matplotlib.dates.num2date(x).day}"))
    ax.set_xlabel("Date (month-day, 2026)")
    ax.set_title("Daily density by region (days with ≥ 200 images)", loc="left", fontsize=9)
    f.tight_layout(); f.savefig(fig / "fig2_density_by_day.png", dpi=250); plt.close(f)

    # 3 calibration at three scales (rotating holdout)
    f, axs = plt.subplots(1, 3, figsize=(7.4, 2.7))
    xi = oo.copy(); xi["m"] = xi["n_annotations"].clip(upper=15)
    for r, x in xi.groupby("region"):
        s = x.groupby("m")["two_stage"].agg(["mean", "std", "size"])
        s = s[s["size"] >= 5]; se = 1.96 * s["std"] / np.sqrt(s["size"])
        axs[0].errorbar(s.index + (0.12 if r == "MAB" else -0.12), s["mean"], yerr=se,
                        fmt="o", ms=3, color=REG_COL[r], lw=0.8, label=REG_NAME[r])
    lim = 15; axs[0].plot([0, lim], [0, lim], color="grey", lw=0.6, ls="--")
    axs[0].set_xlabel("Manual count per image (15 = 15+)"); axs[0].set_ylabel("Corrected count (mean, 95% CI)")
    axs[0].set_title("Image", loc="left", fontsize=8.5); axs[0].legend(frameon=False, fontsize=6.5)
    xb = oo.groupby(["transect_block_id", "region"], as_index=False)[["n_annotations", "two_stage"]].sum()
    for r, x in xb.groupby("region"):
        axs[1].scatter(x["n_annotations"], x["two_stage"], s=5, alpha=0.4, color=REG_COL[r], lw=0)
    m = max(xb["n_annotations"].max(), xb["two_stage"].max()); axs[1].plot([0, m], [0, m], color="grey", lw=0.6, ls="--")
    axs[1].set_xlabel("Manual count per block"); axs[1].set_ylabel("Corrected count")
    axs[1].set_title("Transect block (20 images)", loc="left", fontsize=8.5)
    xd = oo.groupby(["day", "region"], as_index=False)[["n_annotations", "two_stage"]].sum()
    for r, x in xd.groupby("region"):
        axs[2].scatter(x["n_annotations"], x["two_stage"], s=14, color=REG_COL[r])
    m = max(xd["n_annotations"].max(), xd["two_stage"].max()); axs[2].plot([0, m], [0, m], color="grey", lw=0.6, ls="--")
    axs[2].set_xlabel("Manual count per day"); axs[2].set_ylabel("Corrected count")
    axs[2].set_title("Day x region", loc="left", fontsize=8.5)
    f.suptitle("Corrected vs manual counts on annotated images (10-fold rotating holdout)", x=0.01, ha="left", fontsize=9)
    f.tight_layout(); f.savefig(fig / "fig3_calibration_by_scale.png", dpi=250); plt.close(f)

    # 4 length frequency
    f, axs = plt.subplots(2, 1, figsize=(6, 4.6), sharex=True)
    for ax, r in zip(axs, ["GB", "MAB"]):
        for set_name, col, ls, lab in (("all detections", STAGE1_YOLO, "--", "all detections (cut boxes included)"),
                                       (EDGE_SET, TWO_STAGE, "-", "edge-corrected (interior boxes, inclusion-weighted)")):
            x = lf[(lf["region"] == r) & (lf["edge_set"] == set_name)]
            ax.step(x["bin_mm"] + LF_BIN / 2, x["abundance_corrected"], where="mid", color=col, ls=ls, lw=1.1,
                    label=lab)
        ax.set_ylabel("Scallops (corrected)"); ax.set_title(REG_NAME[r], loc="left", fontsize=8.5)
    axs[0].legend(frameon=False, fontsize=7); axs[1].set_xlabel("Shell height (mm, 5 mm bins)")
    f.suptitle("Length frequency scaled to the corrected total (surveyed images only)", x=0.01, ha="left", fontsize=9)
    f.tight_layout(); f.savefig(fig / "fig4_length_frequency.png", dpi=250); plt.close(f)

    # 5 survey totals: uncorrected vs corrected density per region
    f, ax = plt.subplots(figsize=(5, 3))
    br = by_region[by_region["region"].isin(["GB", "MAB"])].set_index("region")
    xpos = np.arange(len(br)); w = 0.25
    for k, (c, lab, col) in enumerate([("f1_density_m2", "Uncorrected (F1 count)", F1_YOLO),
                                       ("stage1_sum", "Stage 1 (sum of p)", STAGE1_YOLO),
                                       ("corrected_density_m2", "Two-stage corrected", TWO_STAGE)]):
        v = br[c] / br["area_m2"] if c == "stage1_sum" else br[c]
        ax.bar(xpos + (k - 1) * w, v, w, color=col, label=lab)
    ax.set_xticks(xpos, [REG_NAME[r] for r in br.index]); ax.set_ylabel("Scallops per m²")
    ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3)
    ax.set_title("Survey-wide density by workflow", loc="left", fontsize=9)
    f.tight_layout(); f.savefig(fig / "fig5_density_by_workflow.png", dpi=250); plt.close(f)

    # 6 meat weight at shell height
    f, axs = plt.subplots(2, 1, figsize=(6, 4.6), sharex=True)
    for ax, r in zip(axs, ["GB", "MAB"]):
        x = lf[(lf["region"] == r) & (lf["edge_set"] == "all detections")]
        ax.step(x["bin_mm"] + LF_BIN / 2, x["meat_weight_kg_corrected"], where="mid", color=TWO_STAGE, lw=1.1)
        ax.set_ylabel("Meat weight (kg)")
        ax.set_title(f"{REG_NAME[r]}: {reg_bio[r] / 1000:,.0f} kg in {by_region.set_index('region').loc[r, 'area_m2']:,.0f} m² imaged",
                     loc="left", fontsize=8.5)
    axs[1].set_xlabel("Shell height (mm, 5 mm bins)")
    f.suptitle("Meat weight at shell height (corrected; Hennen & Hart 2012 shell height-meat weight)", x=0.01,
               ha="left", fontsize=9)
    f.tight_layout(); f.savefig(fig / "fig6_meat_weight_at_size.png", dpi=250); plt.close(f)

    # ------------------------------------------------------------------ image accounting
    acc = []
    pa = S / "survey_prep_accounting.csv"
    if pa.exists():
        pr = pd.read_csv(pa)
        keep = pr["scope"].isin(["all", "all May images"]) | pr["step"].isin(
            ["images in the sample", "no readable copy", "preferred copy unreadable, other drive's copy used"])
        acc += pr[keep].to_dict("records")
    sc = "every-5th-frame sample"
    acc.append({"step": "images with a readable copy", "scope": sc, "images": n_survey_total})
    order = ["image quality: dark", "image quality: saturated", "unusable GPS position", "no vehicle metadata",
             "outside GB/MAB", "above annotated altitude range", "implausible GPS position"]
    exn = exc["exclude"].value_counts()
    for k in order + [k for k in exn.index if k not in order]:
        if k in exn:
            acc.append({"step": f"left out: {k}", "scope": sc, "images": int(exn[k])})
    acc.append({"step": "GPS longitude sign reversed (image kept)", "scope": sc, "images": int(im["position_corrected"].sum())})
    acc.append({"step": "images with corrected estimates", "scope": sc, "images": len(im)})
    if Path(a.pos_fix).exists():
        fx = pd.read_csv(a.pos_fix, usecols=["action"])
        acc += [{"step": "GPS longitude sign reversed", "scope": "all camera frames with metadata",
                 "images": int(fx["action"].eq("flip_longitude_sign").sum())},
                {"step": "unusable GPS position", "scope": "all camera frames with metadata",
                 "images": int(fx["action"].eq("exclude").sum())}]
    acc = pd.DataFrame(acc)[["scope", "step", "images"]]
    acc.to_csv(out / "image_accounting_2026.csv", index=False)

    # ------------------------------------------------------------------ README
    write_readme(out, arm, arms, im, exc, by_region, perf, by_scale, size_summary, by_tow, n_long, a.tow_gap_s,
                 acc, reg_bio, swm)
    print(f"Wrote {out} in {time.time() - t0:.0f} s")


def weighted_quantile(x, w, q):
    o = np.argsort(x); x, w = x[o], w[o]
    c = np.cumsum(w) / w.sum()
    return float(np.interp(q, c, x))


def write_readme(out, arm, arms, im, exc, by_region, perf, by_scale, size_summary, by_tow, n_long, tow_gap,
                 acc, reg_bio, swm):
    R = by_region.set_index("region")
    def p(r, m, c):
        x = perf[(perf["region"] == r) & (perf["method"] == m)]
        return x[c].iloc[0] if len(x) and c in x else np.nan
    ex = exc["exclude"].value_counts()
    sz = size_summary.set_index(["region", "edge_set"])
    sc = by_scale.set_index(["scale", "region"])
    def scl(s, r, c):
        try:
            return sc.loc[(s, r), c]
        except KeyError:
            return np.nan
    L = []
    w = L.append
    w("# 2026 HabCam survey — automatic scallop estimates (bias-corrected counts, shell heights, meat weight)\n")
    w("Automatic estimates for comparison with other abundance estimates (e.g. spatial models) at survey, region, "
      "day/tow and image scale. One row per survey image with a bias-corrected scallop count and meat weight, one "
      "row per detection with a shell height, length frequencies, summaries at several scales, an image accounting, "
      "and the calibration's accuracy measured on held-out annotated images.\n")
    w("## In one paragraph\n")
    w(f"The YOLOv12n detector trained on 2022–2024 HabCam annotations only (it never saw 2026) was run on every image; "
      f"this package uses every 5th camera frame (≈2.6 m apart, no overlap) of the May 2026 primary HabCam survey: "
      f"**{fmt(len(im))} images** ({fmt(R.loc['GB','images'])} Georges Bank, {fmt(R.loc['MAB','images'])} Mid-Atlantic Bight), "
      f"**{fmt(R.loc['All','area_m2'])} m²** imaged. Raw detections were converted into corrected counts with the "
      f"two-stage calibration fitted on all 2026 annotations. Corrected total: **{fmt(R.loc['All','corrected_count'])} scallops** "
      f"in the imaged area (GB {fmt(R.loc['GB','corrected_count'])}, {R.loc['GB','corrected_density_m2']:.4f} per m²; "
      f"MAB {fmt(R.loc['MAB','corrected_count'])}, {R.loc['MAB','corrected_density_m2']:.4f} per m²). "
      f"On annotated images held out by 10-fold cross-validation the corrected totals are within "
      f"{p('GB','Two-stage','pct_bias_total'):+.1f}% (GB) and {p('MAB','Two-stage','pct_bias_total'):+.1f}% (MAB) of the manual counts.\n")
    w("## How the counts were made\n")
    w("1. **Images.** Each HabCam PNG is a stereo pair; only the left camera frame (1936 × 1216 px) was used, as in "
      "training. Every 5th camera frame was kept (camera ≈ 6 Hz, tow ≈ 3.1 m/s, footprint ≈ 1.1 × 0.7 m), so images do not overlap. "
      "Where an image exists on both server drives, the V copy was used (W otherwise); `other_copy_differs` flags images "
      "whose two copies were processed differently (brighter/bluer W copy).")
    w("2. **Detector.** YOLOv12n, 2022–2024 weights, confidence ≥ 0.1, NMS IoU 0.65. These raw detections over-count "
      "(many low-confidence boxes are not live scallops) and miss some animals.")
    w(f"3. **Stage 1 (detection level).** A GAM gives each detection a probability of being a true scallop from its "
      f"confidence and image conditions (GB: confidence × altitude, footprint, box size, depth, position; MAB: confidence). "
      f"Summing these probabilities gives `stage1_sum`. Forms: GB {arms.loc['GB','s1_form']}, MAB {arms.loc['MAB','s1_form']}.")
    w(f"4. **Stage 2 (image level).** A Tweedie GAM maps the stage-1 sum (and image structure: share of low-confidence "
      f"detections, box overlap, spacing, box size) to the expected number of scallops in the image, which also "
      f"accounts for animals the detector missed. This is `corrected_count`. Forms: GB {arms.loc['GB','s2_form']}, "
      f"MAB {arms.loc['MAB','s2_form']}. Fitted on {fmt(arms['fit_images'].sum())} annotated 2026 images "
      f"({fmt(arms['fit_scallop_images'].sum())} with scallops, {fmt(arms['fit_scallops'].sum())} scallops).")
    w(f"5. **Shell height** = mean of box width and height × mm per pixel (from altitude, pitch and roll, with the "
      f"2026 roll-sensor offset of 46.12° removed). Length frequencies weight each detection by its stage-1 probability "
      f"and are scaled to the corrected total of the region.\n")
    w("## Survey sample\n")
    w(f"Every-5th-frame images of the primary HabCam survey, 11–28 May 2026. Left out ({fmt(len(exc))} images, listed "
      f"in `excluded_images_2026.csv`): " + "; ".join(f"{k} {fmt(v)}" for k, v in ex.items()) +
      ". GPS glitches: a longitude whose sign was clearly flipped (e.g. +73° instead of −73°, and the corrected "
      "position agrees with the track within 200 m) was reversed and the image kept (`position_corrected`); any other "
      "impossible or missing position makes the image unusable, annotated or not. The altitude limit is the highest "
      "altitude among the annotated 2026 images (2.99 m), so no image is corrected outside the conditions the "
      "calibration was fitted on. October AUV images (no vehicle metadata) are not included.\n")
    w("### Image accounting\n")
    w("| Scope | Step | Images |"); w("|---|---|---|")
    for _, r_ in acc.iterrows():
        w(f"| {r_['scope']} | {r_['step']} | {fmt(r_['images'])} |")
    w("")
    w(f"Tows: consecutive images on a day form a tow segment (`tow_id`) until a gap of more than {tow_gap/60:.0f} minutes; "
      f"{fmt(len(by_tow))} segments. Region: GB if longitude ≥ −71°, otherwise MAB.\n")
    w("## Accuracy of the corrected counts (annotated images, 10-fold rotating holdout)\n")
    w("Every annotated 2026 image was predicted by a calibration fitted without its fold (folds are whole 20-image "
      "transect blocks). Totals are over all annotated images of the region.\n")
    w("| Region | Workflow | Total bias | 95% CI | Fold SD | RMSE per image | 1:1 R² |")
    w("|---|---|---|---|---|---|---|")
    for r in ("GB", "MAB"):
        for m, lab in (("YOLO F1-threshold count", "Uncorrected (F1 count)"), ("Stage 1 (detection GAM sum)", "Stage 1"),
                       ("Two-stage", "**Two-stage corrected**")):
            w(f"| {r} | {lab} | {p(r,m,'pct_bias_total'):+.1f}% | {p(r,m,'bias_lo'):+.1f} to {p(r,m,'bias_hi'):+.1f}% | "
              f"{p(r,m,'fold_sd_bias'):.1f}% | {p(r,m,'rmse'):.3f} | {p(r,m,'r2_1to1'):.2f} |")
    w("")
    w("Agreement improves with aggregation (corrected vs manual, held-out predictions; `calibration_by_scale_cv.csv`):\n")
    w("| Scale | GB units | GB 1:1 R² | MAB units | MAB 1:1 R² |")
    w("|---|---|---|---|---|")
    for s in ("image", "transect block (20 annotated images)", "day"):
        w(f"| {s} | {fmt(scl(s,'GB','units'))} | {scl(s,'GB','r2_1to1'):.2f} | {fmt(scl(s,'MAB','units'))} | {scl(s,'MAB','r2_1to1'):.2f} |")
    w("")
    w("## Results\n")
    w("| Region | Images | Area (m²) | Raw detections | Uncorrected (F1) | Corrected | Corrected per m² | Meat weight (kg) | g per m² |")
    w("|---|---|---|---|---|---|---|---|---|")
    for r in ("GB", "MAB", "All"):
        w(f"| {r} | {fmt(R.loc[r,'images'])} | {fmt(R.loc[r,'area_m2'])} | {fmt(R.loc[r,'n_detections'])} | "
          f"{fmt(R.loc[r,'f1_count'])} | {fmt(R.loc[r,'corrected_count'])} | {R.loc[r,'corrected_density_m2']:.4f} | "
          f"{fmt(R.loc[r,'meat_weight_kg'], 1)} | {R.loc[r,'meat_weight_g_m2']:.2f} |")
    w("")
    w("Shell height (corrected, ≤ 180 mm):\n")
    w("| Region | Detections used | Mean (mm) | Median (mm) | < 40 mm | 40–80 | 80–120 | 120–180 |")
    w("|---|---|---|---|---|---|---|---|")
    for r in ("GB", "MAB"):
        for es in ("all detections", EDGE_SET):
            x = sz.loc[(r, es)]
            w(f"| {r} ({es}) | {fmt(x['weighted_n'])} | {x['mean_mm']:.1f} | {x['median_mm']:.1f} | {100*x['share_0_40mm']:.1f}% | "
              f"{100*x['share_40_80mm']:.1f}% | {100*x['share_80_120mm']:.1f}% | {100*x['share_120_180mm']:.1f}% |")
    w(f"\n{fmt(n_long)} detections measured over 180 mm are left out of the length frequency and meat weight.\n")
    w("### Meat weight (provisional)\n")
    w(f"Meat weight per scallop W (g) = exp(a + b ln SH), SH = shell height in mm, with the region-level "
      f"shell-height-only models of Hennen & Hart (2012, J. Shellfish Res. 31:1133–1144, Table 4): GB a = {swm['GB'][0]}, "
      f"b = {swm['GB'][1]}; MAB a = {swm['MAB'][0]}, b = {swm['MAB'][1]}. An image's meat weight (`meat_weight_g`) is "
      "its corrected count × the probability-weighted mean meat weight of its measured detections (the regional mean "
      "when it has none); sum it over images like the counts. Totals are for the imaged area only. Caveats: these "
      "relationships were fitted on scallops ≥ 70 mm (smaller sizes are extrapolated), ignore depth, subarea and "
      "season (meat weight varies by up to ~30% among months and areas), and shell heights come from bounding boxes "
      "(mean of width and height). The assessment's own shell height–meat weight conversion should replace these "
      "parameters for any formal comparison (`--swm_gb`, `--swm_mab`).\n")
    w("## Interpreting and comparing\n")
    w("- **Treat `corrected_count` as the estimated number of live scallops in the image.** It is fractional (a "
      "calibrated estimate, not an integer tally). Sum it over images for any area, tow, day or region; divide by the "
      "summed `image_area_m2` for density.")
    w("- **Image-level values are noisier than totals.** Per-image error (RMSE above) is large relative to the mean "
      "count because most images hold 0–1 scallops; agreement with manual counts tightens as images are aggregated. "
      "Very dense images (≥ 10 scallops) tend to be under-estimated, and the GB total over held-out folds varies by "
      "about ±7% because a few dense images carry much of the GB total.")
    w("- **Annotated images are not a self-weighting sample in GB.** More annotation effort went to the denser GB days "
      "(24 and 26–28 May) than to the sparse 20–22 May tows, so the mean manual density of the annotated GB images "
      f"({R.loc['GB','manual_density_per_m2']:.4f} per m²) is higher than the survey's. Adjusting for this with the "
      f"detector's own counts (manual × survey/annotated F1 density) gives {R.loc['GB','ratio_expected_density_per_m2']:.4f} "
      f"per m², within {R.loc['GB','pct_diff_two_stage_vs_ratio']:+.1f}% of the corrected density "
      f"(MAB {R.loc['MAB','pct_diff_two_stage_vs_ratio']:+.1f}%). Any comparison with estimates built from the annotated "
      "images should weight for this.")
    w("- **Annotated images in this table** carry `manual_count` and `corrected_count_cv` (the held-out prediction). "
      "Use `corrected_count_cv` for image-level comparisons with manual counts; `corrected_count` on those images was "
      "fitted with them.")
    w("- **Edge correction of sizes.** About 10% of detections touch a frame edge (4% the stereo split, 6% the other "
      "borders). Their boxes may be cut, so their shell heights are too short, and large scallops touch an edge more "
      "often than small ones (a 100 mm scallop about 22% of the time, a 40 mm one about 9%). The `edge-corrected` "
      "length frequency uses only boxes fully inside the frame, each weighted by 1 / the probability that a box of its "
      "size fits inside the 1936 × 1216 px frame, (1936 − w − 2)(1216 − h − 2) / (1936 × 1216) (minus sampling, "
      "Miles–Lantuéjoul). This removes both biases; it is the recommended length frequency. `all detections` is kept "
      "for reference. Both are scaled to the same corrected total, so only the shape differs. Counts and meat weight "
      "per image use all detections (edge boxes are real scallops; only their sizes are biased).")
    w("- **Image versions.** Some images exist in two processing versions; on images whose versions differ, the "
      "brighter W version produced ~16% more raw detections. W-only images are used where no V copy exists "
      "(mostly 23–28 May); `image_copy` and `other_copy_differs` let you check sensitivity.\n")
    w("## Files\n")
    files = [
        ("images_2026_corrected.csv.gz", "One row per survey image (included images only)."),
        ("detections_2026_measured.csv.gz", "One row per detection (confidence ≥ 0.1) on those images."),
        ("length_frequency_2026.csv", "5 mm shell-height bins by region: edge-corrected (recommended) and all detections."),
        ("size_summary_2026.csv", "Mean / median shell height and size-class shares by region."),
        ("summary_by_region_2026.csv, summary_by_day_2026.csv, summary_by_tow_2026.csv", "Totals and densities at each scale."),
        ("calibration_performance_cv.csv", "Held-out accuracy of each workflow (10-fold rotating holdout)."),
        ("calibration_by_scale_cv.csv", "Held-out corrected vs manual totals at image, block, day and region scale."),
        ("excluded_images_2026.csv", "Survey images left out, with the reason."),
        ("image_accounting_2026.csv", "Image counts at each step, from all inference files to the images with estimates."),
        ("figures/", "fig1 map of corrected density; fig2 daily density; fig3 corrected vs manual by scale; "
                     "fig4 length frequency; fig5 density by workflow; fig6 meat weight at shell height."),
    ]
    w("| File | Contents |"); w("|---|---|")
    for f_, c in files:
        w(f"| `{f_}` | {c} |")
    w("\n## Data dictionary\n")
    dic = [
        ("images", "image_id", "Image name without extension: cruise.date(YYYYMMDD).time(HHMMSSmmm).frame"),
        ("images", "date, datetime", "Survey day and image time, from the image name (camera clock)"),
        ("images", "tow_id", f"Tow segment: date + running number; new segment after a gap > {tow_gap/60:.0f} min"),
        ("images", "frame", "Camera frame counter (resets between recording sessions)"),
        ("images", "latitude, longitude", "Vehicle position (decimal degrees)"),
        ("images", "region", "GB (longitude ≥ −71) or MAB"),
        ("images", "altitude_m, bottom_depth_m, temperature_c", "Vehicle altitude above bottom, bottom depth, CTD temperature"),
        ("images", "image_area_m2", "Seabed area of the left frame (from altitude, pitch, roll; roll offset removed)"),
        ("images", "mm_per_pixel", "Ground resolution used for shell heights"),
        ("images", "n_detections", "Raw detector boxes with confidence ≥ 0.1"),
        ("images", "f1_count", "Uncorrected count: detections above the region's F1-optimal confidence threshold"),
        ("images", "stage1_sum", "Sum of the detections' stage-1 probabilities of being a true scallop"),
        ("images", "corrected_count", "Two-stage bias-corrected scallop count (the estimate to use)"),
        ("images", "corrected_density_m2", "corrected_count / image_area_m2"),
        ("images", "meat_weight_g, meat_weight_density_g_m2", "corrected_count × mean meat weight of the image's detections (g), and per m² (provisional; see Meat weight)"),
        ("images", "position_corrected", "TRUE if the GPS longitude sign was reversed (clear sign mistake)"),
        ("images", "annotated, manual_count", "Image was manually annotated; its manual count of live scallops"),
        ("images", "corrected_count_cv", "Annotated images only: corrected count from a calibration fitted without this image's fold"),
        ("images", "image_copy, other_copy_differs", "Server copy used (V or W); TRUE if the other copy's pixels differ"),
        ("images", "covariates_imputed", "A sensor value was missing and replaced by the cruise × region median"),
        ("detections", "det_id, image_id, region", "Detection id; image it belongs to"),
        ("detections", "confidence", "Detector confidence"),
        ("detections", "p_true_scallop", "Stage-1 probability that the detection is a live scallop (weight for lengths)"),
        ("detections", "above_f1_threshold", "Counted in f1_count"),
        ("detections", "shell_height_mm", "Mean of box width and height × mm_per_pixel"),
        ("detections", "meat_weight_g", "Meat weight from shell height (Hennen & Hart 2012 regional model); empty if > 180 mm"),
        ("detections", "box_*_px, x1_px…y2_px", "Box size and corners in the 1936 × 1216 left frame"),
        ("detections", "edge, edge_split, edge_border", "Box within 1 px of a frame edge; split = stereo split (right side), border = left/top/bottom"),
        ("length frequency", "edge_set", "`edge-corrected`: interior boxes weighted by 1 / P(box fits in the frame) (recommended); `all detections`: every box, cut ones included"),
        ("length frequency", "n_weighted, share", "Probability-weighted (and, edge-corrected, inclusion-weighted) detections and share per bin"),
        ("length frequency", "abundance_corrected", "share × the region's corrected total"),
        ("length frequency", "meat_weight_kg_corrected", "Meat weight in the bin, scaled to the region's total meat weight"),
        ("length frequency", "n_f1, share_f1", "Same for detections above the F1 threshold, unweighted"),
        ("summaries", "manual_count_annotated, corrected_count_cv_annotated", "Sums over the annotated images in that unit (for direct comparison)"),
    ]
    w("| Table | Column | Meaning |"); w("|---|---|---|")
    for t, c, m in dic:
        w(f"| {t} | `{c}` | {m} |")
    w(f"\n## Provenance\n")
    w(f"Calibration arm `{arm}` of `s/tierb/tierb_survey.R` (PEMAD-ESB-ScalPred); detector run with "
      f"`train_arc/config/infer_2026_full.py` (PEMAD-ESB-ScalTrain), weights `yolov12n_2022-2024_tierB.pt`; package built "
      f"by `s/tierb/automatic_estimates_2026.py` ({time.strftime('%Y-%m-%d')}).")
    (out / "README.md").write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
