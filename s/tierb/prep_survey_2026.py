#!/usr/bin/env python3
"""
prep_survey_2026.py - survey frames and detections for the Tier B full-survey step.

Takes the full 2026 inference run (pred/scallop2026_tierb: images_2026_all.csv.gz,
detections_2026_all.csv.gz, from ScalTrain train_arc/config/infer_2026_full.py) and
writes the survey sample that tierb_survey.R calibrates:

  * primary HabCam (May 2026) frames in the every-5th-camera-frame subset (frame_keep);
  * ONE copy per image: the preferred (V) copy, or the other drive's copy when the
    preferred one could not be read; W-only frames use W;
  * quality flags: dark (gray mean < --dark_gray) and saturated (share of pixels
    >= 250 above --sat_frac) frames are marked in qc_exclude (tierb_survey.R drops them);
  * detections of the chosen copies, with box length in pixels and edge flags.

Metadata (position, altitude, FOV, mm per pixel), region and the altitude cutoff are
added in tierb_survey.R, with the same code as tierb_common.R.

Run from s/ (paths are relative to s/ by default):
    python3 tierb/prep_survey_2026.py
Outputs (../data/processed/tierb2026/survey/):
    survey_frames_2026.csv.gz      one row per survey image
    survey_detections_2026.csv.gz  one row per detection on those images (conf >= 0.1)
    survey_prep_summary.txt, survey_prep_accounting.csv (image counts at each step; all May images and the sample)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

IMG_COLS = ["image_uid", "Imagename", "drive", "group", "status", "n_det", "max_conf", "mean_b", "mean_g",
            "mean_r", "gray_mean", "gray_std", "sat_frac", "date", "time", "frame", "is_duplicate",
            "is_preferred_copy", "annotated_2026", "frame_keep", "pass_id"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run_dir", default="../pred/scallop2026_tierb")
    ap.add_argument("--out_dir", default="../data/processed/tierb2026/survey")
    ap.add_argument("--subset", choices=["frame_keep", "all"], default="frame_keep",
                    help="frame_keep = every-5th-camera-frame subset (default); all = every primary image")
    ap.add_argument("--dark_gray", type=float, default=15.0, help="Frames with mean gray below this are 'dark'")
    ap.add_argument("--sat_frac", type=float, default=0.30, help="Frames with a larger share of pixels >= 250 are 'saturated'")
    ap.add_argument("--edge_px", type=float, default=1.0,
                    help="A box within this many pixels of a frame edge is an edge box (left frame is 1936 x 1216)")
    ap.add_argument("--frame_w", type=int, default=1936)
    ap.add_argument("--frame_h", type=int, default=1216)
    a = ap.parse_args()

    run, out = Path(a.run_dir), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    log = []
    def say(*x):
        s = " ".join(str(v) for v in x); print(s); log.append(s)

    im = pd.read_csv(run / "images_2026_all.csv.gz", usecols=IMG_COLS, low_memory=False,
                     dtype={"date": str, "time": str})
    for c in ("is_duplicate", "is_preferred_copy", "annotated_2026", "frame_keep"):
        if im[c].dtype == object:
            im[c] = im[c].astype(str).str.lower().eq("true")
    say(f"Inference run: {len(im):,} files, {im['Imagename'].nunique():,} unique images")

    acc = [("all inference files (V + W copies, all groups)", "all", len(im)),
           ("unique images, all groups", "all", im["Imagename"].nunique())]
    may = im[im["group"].eq("habcam_primary")]
    acc.append(("May primary HabCam images", "all May images", may["Imagename"].nunique()))
    # quality flags on ALL May images (one copy per image, same rule as below) for the record
    am = may.assign(_ok=may["status"].eq("ok"), _rank=np.where(may["is_preferred_copy"], 0, 1)) \
            .sort_values(["Imagename", "_ok", "_rank"], ascending=[True, False, True]).drop_duplicates("Imagename")
    acc += [("no readable copy", "all May images", int((~am["_ok"]).sum())),
            ("dark (gray < %g)" % a.dark_gray, "all May images", int((am["_ok"] & (am["gray_mean"] < a.dark_gray)).sum())),
            ("saturated (> %d%% pixels >= 250)" % round(100 * a.sat_frac), "all May images",
             int((am["_ok"] & (am["gray_mean"] >= a.dark_gray) & (am["sat_frac"] > a.sat_frac)).sum()))]
    p = may
    if a.subset == "frame_keep":
        p = p[p["frame_keep"]]
    say(f"Primary HabCam, subset '{a.subset}': {len(p):,} files, {p['Imagename'].nunique():,} images")

    # --- one copy per image: preferred copy if readable, else any readable copy
    p = p.assign(_ok=p["status"].eq("ok"), _rank=np.where(p["is_preferred_copy"], 0, 1))
    p = p.sort_values(["Imagename", "_ok", "_rank"], ascending=[True, False, True])
    chosen = p.drop_duplicates("Imagename").copy()
    unreadable = chosen[~chosen["_ok"]]
    swapped = chosen[chosen["_ok"] & ~chosen["is_preferred_copy"] & chosen["is_duplicate"]]
    say(f"Chosen copies: {len(chosen):,}  (V {int(chosen['drive'].eq('V').sum()):,}, W {int(chosen['drive'].eq('W').sum()):,}); "
        f"other-drive copy used because the preferred copy was unreadable: {len(swapped)}; no readable copy: {len(unreadable)}")
    chosen = chosen[chosen["_ok"]]
    sc = "every-5th-frame sample" if a.subset == "frame_keep" else "all May images (analysed)"
    acc += [("images in the sample", sc, len(chosen) + len(unreadable)),
            ("no readable copy", sc, len(unreadable)),
            ("preferred copy unreadable, other drive's copy used", sc, len(swapped))]

    # --- does the chosen V copy differ from its W copy? (processing-version flag)
    stats = ["mean_r", "mean_g", "mean_b", "gray_std"]
    other = p[p["_ok"] & p["is_duplicate"]].merge(chosen[["Imagename", "image_uid"]], on="Imagename",
                                                   suffixes=("", "_chosen"))
    other = other[other["image_uid"] != other["image_uid_chosen"]].drop_duplicates("Imagename")
    cmp = chosen[["Imagename"] + stats].merge(other[["Imagename"] + stats], on="Imagename", suffixes=("", "_o"))
    cmp["other_copy_differs"] = ~np.all([np.isclose(cmp[s], cmp[s + "_o"]) for s in stats], axis=0)
    chosen = chosen.merge(cmp[["Imagename", "other_copy_differs"]], on="Imagename", how="left")
    say(f"Images with a copy on the other drive scored too: {len(cmp):,}; of these the copies differ: "
        f"{int(cmp['other_copy_differs'].sum()):,}")

    # --- quality flags
    dark = chosen["gray_mean"] < a.dark_gray
    sat = chosen["sat_frac"] > a.sat_frac
    chosen["qc_exclude"] = np.select([dark, sat], ["dark", "saturated"], default="")
    say(f"Quality: dark (gray < {a.dark_gray:g}) {int(dark.sum()):,}; saturated (> {a.sat_frac:.0%} pixels >= 250) "
        f"{int((sat & ~dark).sum()):,}; kept {int(chosen['qc_exclude'].eq('').sum()):,}")
    say("Dark frames by date:", chosen[dark].groupby("date").size().to_dict())
    acc += [("dark (gray < %g)" % a.dark_gray, sc, int(dark.sum())),
            ("saturated (> %d%% pixels >= 250)" % round(100 * a.sat_frac), sc, int((sat & ~dark).sum())),
            ("kept after the image-quality checks", sc, int(chosen["qc_exclude"].eq("").sum()))]
    pd.DataFrame(acc, columns=["step", "scope", "images"]).to_csv(out / "survey_prep_accounting.csv", index=False)

    chosen["image_id"] = chosen["Imagename"].str.replace(r"\.[A-Za-z0-9]+$", "", regex=True)
    frames = chosen.rename(columns={"Imagename": "imagename", "annotated_2026": "is_annotated"})[
        ["image_id", "imagename", "image_uid", "drive", "date", "time", "frame", "pass_id", "is_annotated",
         "is_duplicate", "other_copy_differs", "n_det", "max_conf", "gray_mean", "gray_std", "sat_frac",
         "mean_r", "mean_g", "mean_b", "qc_exclude"]].sort_values(["date", "time"])
    frames["n_det"] = frames["n_det"].fillna(0).astype(int)
    frames.to_csv(out / "survey_frames_2026.csv.gz", index=False, compression="gzip")

    # --- detections of the chosen copies
    de = pd.read_csv(run / "detections_2026_all.csv.gz", low_memory=False)
    de = de[de["image_uid"].isin(set(frames["image_uid"]))].copy()
    de = de.merge(frames[["image_uid", "image_id"]], on="image_uid")
    e = a.edge_px
    de["edge_split"] = de["BRx"] >= a.frame_w - e                         # cut by the stereo split (right side)
    de["edge_border"] = (de["TLx"] <= e) | (de["TLy"] <= e) | (de["BRy"] >= a.frame_h - e)
    de["edge"] = de["edge_split"] | de["edge_border"]
    de["length_px"] = (de["bw"].abs() + de["bh"].abs()) / 2                # as length/size_revision.R
    de = de.sort_values(["image_id", "Detectid"]).reset_index(drop=True)
    de["det_id"] = np.arange(1, len(de) + 1)
    dets = de.rename(columns={"TLx": "t_lx", "TLy": "t_ly", "BRx": "b_rx", "BRy": "b_ry", "Conf": "conf"})[
        ["det_id", "image_id", "image_uid", "t_lx", "t_ly", "b_rx", "b_ry", "conf", "bw", "bh", "boxsize",
         "length_px", "edge", "edge_split", "edge_border"]]
    dets.to_csv(out / "survey_detections_2026.csv.gz", index=False, compression="gzip")
    n_chk = dets.groupby("image_id").size().reindex(frames["image_id"], fill_value=0)
    if not np.array_equal(n_chk.to_numpy(), frames["n_det"].to_numpy()):
        say("!! detection counts do not match n_det for",
            int((n_chk.to_numpy() != frames["n_det"].to_numpy()).sum()), "images")
    say(f"Detections: {len(dets):,} (edge boxes {dets['edge'].mean():.1%}: stereo split {dets['edge_split'].mean():.1%}, "
        f"other borders {dets['edge_border'].mean():.1%})")
    say(f"Wrote {out/'survey_frames_2026.csv.gz'} and {out/'survey_detections_2026.csv.gz'}")
    (out / "survey_prep_summary.txt").write_text("\n".join(log) + "\n")


if __name__ == "__main__":
    sys.exit(main())
