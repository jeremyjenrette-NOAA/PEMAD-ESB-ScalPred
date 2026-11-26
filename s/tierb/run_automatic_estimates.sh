#!/bin/bash
# Automatic estimates for the 2026 HabCam survey, end to end (after full-survey inference).
# Run from anywhere:  bash s/tierb/run_automatic_estimates.sh
#   CORES=4      parallel workers for the R fits (default 4)
#   FULL_CV=1    also re-run the whole annotation-effort CV (all rates, ~160 fits) in effort_cv/,
#                e.g. to refresh the Tier B effort results after the GPS fix. Default 0: only the
#                all-annotations rate (10 fits) in effort_cv_gpsfix/, which is all the package needs.
set -eo pipefail
cd "$(dirname "$0")/.." || exit 1          # -> s/
CORES=${CORES:-4}; FULL_CV=${FULL_CV:-0}
mkdir -p logs; STAMP=$(date +%Y%m%d_%H%M%S)
caffeinate -w $$ 2>/dev/null &

# 1. GPS fixes (sign-flipped longitudes reversed, unusable positions listed)
[[ -f ../data/raw/allimg_2026_position_fixes.csv ]] || python3 tierb/fix_positions_2026.py | tee "logs/${STAMP}_fix_positions.log"

# 2. Survey frames and detections (every 5th frame, one copy, image-quality flags, accounting)
python3 tierb/prep_survey_2026.py | tee "logs/${STAMP}_prep_survey.log"

# 3. Held-out (10-fold) predictions for the annotated images, with the GPS fix
if [[ "$FULL_CV" == "1" ]]; then CV_DIR=../data/processed/tierb2026/effort_cv; else CV_DIR=../data/processed/tierb2026/effort_cv_gpsfix; fi
# fits cached before the GPS fix must not be reused: set them aside once (a .gpsfix marker keeps resumes working)
if [[ -d "$CV_DIR/cache" && ! -f "$CV_DIR/cache/.gpsfix" ]]; then mv "$CV_DIR/cache" "$CV_DIR/cache_pre_gpsfix_${STAMP}"; fi
mkdir -p "$CV_DIR/cache"; touch "$CV_DIR/cache/.gpsfix"
if [[ "$FULL_CV" == "1" ]]; then
  EFFORT_CV_CORES=$CORES Rscript tierb/tierb_effort_cv.R 2>&1 | tee "logs/${STAMP}_effort_cv.log"
else
  EFFORT_CV_RATES=none EFFORT_CV_DIR=$CV_DIR EFFORT_CV_CORES=$CORES \
    Rscript tierb/tierb_effort_cv.R 2>&1 | tee "logs/${STAMP}_effort_cv_gpsfix.log"
fi

# 4. Survey calibration: only the all-annotations two-stage calibration (cached fits refit automatically
#    when the annotated pool changes)
SURVEY_RATES=none SURVEY_CORES=$CORES Rscript tierb/tierb_survey.R 2>&1 | tee "logs/${STAMP}_tierb_survey.log"

# 5. Package
python3 tierb/automatic_estimates_2026.py --cv_dir "$CV_DIR" | tee "logs/${STAMP}_automatic_estimates.log"
echo "Done: ../data/processed/tierb2026/automatic_estimates2026/"
