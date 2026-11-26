# ======================================================================
# tierb_survey.R - Tier B calibration applied to the full 2026 HabCam survey
#
# Mock-trial steps E-F (claude/2026-mock-trial-plan.md): the 2022-2024 YOLOv12n
# detections on every 5th camera frame of the 2026 primary HabCam survey are
# corrected with two-stage calibrations fitted on 2026 annotations thinned to
# each annotation budget ("arm"), exactly as in tierb_effort_cv.R, but
#   * every annotated 2026 primary image is available for fitting (no holdout:
#     this is the operational 2027 workflow), thinned systematically along each
#     transect to 1 annotated frame per N survey frames (N = 1667, 833, 333, 167,
#     83, and 50 = all annotations), N_REPS random starts per thinned rate;
#   * each arm is then applied to every survey image (stage 1: detection-GAM
#     p(true detection) per detection, summed per image; stage 2: image GAM).
#
# Survey sample (from tierb/prep_survey_2026.py): every-5th-frame subset, one copy
# per image, dark/saturated frames dropped. Here also dropped: images without
# vehicle metadata, outside GB/MAB, or above the altitude range of the annotated
# 2026 images (SURVEY_ALT_MAX, default = that maximum).
# Covariates use the same code as tierb_common.R (46.12 deg roll offset removed;
# sentinel values imputed by cruise x region median).
#
# Lengths: shell height = mean box side x mm per pixel (as length/size_revision.R),
# <= 180 mm, 5 mm bins, each detection weighted by its stage-1 p. Two versions:
# all detections, and edge boxes removed (boxes within 1 px of a frame edge,
# including the stereo split). Proportions are also scaled to the two-stage total.
#
# Run from s/:
#   python3 tierb/prep_survey_2026.py                    # once (survey frames + detections)
#   SURVEY_TEST_N=20000 Rscript tierb/tierb_survey.R     # quick end-to-end test (2 arms, 20k images)
#   SURVEY_CORES=4 Rscript tierb/tierb_survey.R          # all arms
# Options (environment variables):
#   SURVEY_CORES=1        parallel workers (forked; macOS/Linux)
#   SURVEY_REPS=3         random starts per thinned rate
#   SURVEY_RATES=1667,833,333,167,83   survey frames per annotated frame (plus 50 = all); "none" = only 50
#   SURVEY_VARIANT=full   "full" (transferred forms) or "simple"
#   SURVEY_ALT_MAX=annotated   or a number in metres
#   SURVEY_TEST_N=0       > 0: random subset of survey images, 2 arms, outputs in survey/test/
# Fits are cached in survey/cache/ (one .rds per arm), so an interrupted run resumes;
# delete the cache after changing the annotations, the forms or the thinning.
#
# Needs: tierb_common.R inputs, plus ../data/processed/tierb2026/survey/
#        survey_frames_2026.csv.gz and survey_detections_2026.csv.gz
# Writes ../data/processed/tierb2026/survey/ (or survey/test/):
#   survey_images_2026.csv.gz          every survey image: covariates, flags, exclusion reason
#   survey_image_estimates_2026.csv.gz one row per included image; per arm:
#                                      f1_count_<arm>, stage1_<arm>, two_stage_<arm>
#   survey_detections_p_2026.csv.gz    one row per detection: length, edge flags, p_<arm>
#   survey_arms.csv                    arm id, rate, draw, training sizes, forms, F1 thresholds
#   survey_totals.csv                  per arm x region: images, area, totals, density; manual density
#                                      of the annotated images, and a ratio-adjusted comparison that
#                                      separates sample composition from calibration error
#   survey_length_frequency.csv        per arm x region x edge set x 5 mm bin
#   survey_data_dictionary.csv, tierb_survey_log.txt (in ../data/processed/tierb2026/)
# and ../figures/tierb2026/tierb2026_survey_lf.png, tierb2026_survey_density.png
# ======================================================================
LOG_NAME <- "tierb_survey_log.txt"
source("./tierb/tierb_common.R")
suppressPackageStartupMessages(library(parallel))

N_CORES <- as.integer(Sys.getenv("SURVEY_CORES", "1"))
N_REPS  <- as.integer(Sys.getenv("SURVEY_REPS", "3"))
RATES_ENV <- Sys.getenv("SURVEY_RATES", "1667,833,333,167,83")   # "none" = only the all-annotations calibration
RATES   <- if (RATES_ENV %in% c("", "none")) numeric(0) else as.numeric(strsplit(RATES_ENV, ",")[[1]])
VARIANT <- Sys.getenv("SURVEY_VARIANT", "full")
ALT_MAX_SPEC <- Sys.getenv("SURVEY_ALT_MAX", "annotated")
TEST_N  <- as.integer(Sys.getenv("SURVEY_TEST_N", "0"))
SURVEY_STEP <- 50                       # survey frames per annotated 2026 frame (all annotations)
MAX_SH_MM <- 180; LF_BIN <- 5           # as length/size_revision.R
regions <- c("GB", "MAB")

IN_DIR   <- file.path(OUT_DIR, "survey")
SURV_DIR <- if (TEST_N > 0) file.path(IN_DIR, "test") else IN_DIR
CACHE    <- file.path(SURV_DIR, "cache")
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()

S1_SIMPLE <- truedetect ~ s(conf, k = 5)
VARIANTS <- list(
  full   = list(s1 = S1_FORMS, s1_id = S1_IDS, s2 = S2_TRANSFER),
  simple = list(s1 = list(GB = S1_SIMPLE, MAB = S1_SIMPLE), s1_id = c(GB = "M01_ConfOnly", MAB = "M01_ConfOnly"),
                s2 = c(GB = "M04_YoloLog", MAB = "M04_YoloLog")))
stopifnot(VARIANT %in% names(VARIANTS)); V <- VARIANTS[[VARIANT]]
fit_tw <- function(form, d) tryCatch(gam(form, family = tw(link = "log"), data = d, method = "REML"),
                                     error = function(e) NULL)

# ----------------------------------------------------------------------
# 1. Survey images: covariates (same code as tierb_common.R), exclusions
# ----------------------------------------------------------------------
fr <- read.csv(file.path(IN_DIR, "survey_frames_2026.csv.gz"), stringsAsFactors = FALSE,
               colClasses = c(image_id = "character", imagename = "character", date = "character",
                              time = "character", qc_exclude = "character"))
fr$qc_exclude[is.na(fr$qc_exclude)] <- ""
say("Survey frames (every 5th camera frame, one copy per image): ", nrow(fr))

load(META_RDA)   # the full allimg again (tierb_common.R kept only the annotated images)
cov <- allimg %>%
  mutate(imagename = sub("\\.tif$", ".png", imagename),
         image_id = str_remove(imagename, "\\.[A-Za-z0-9]+$")) %>%
  filter(image_id %in% fr$image_id) %>%
  distinct(image_id, .keep_all = TRUE) %>%
  rename(any_of(c(latitude = "Latitude", longitude = "Longitude",
                  vehicle_pitch_angle = "Pitch", vehicle_roll_angle = "Roll",
                  altitude = "Altitude", ctd_vehicle_depth_meter = "V_Depth",
                  ctd_temperature_celsius = "t", fluorometer_backscatter_ntu = "backscatter",
                  bottom_depth = "Bottom_Depth"))) %>%
  mutate(field_of_view_sq_meter = mapply(FOV, altitude, vehicle_roll_angle - ROLL_OFFSET_2026_DEG,
                                         vehicle_pitch_angle),
         millimeter_per_pixel = sqrt(field_of_view_sq_meter / (1936 * 1216)) * 1000) %>%
  select(image_id, latitude, longitude, altitude, bottom_depth, field_of_view_sq_meter,
         millimeter_per_pixel, ctd_temperature_celsius, fluorometer_backscatter_ntu,
         vehicle_roll_angle, vehicle_pitch_angle) %>%
  apply_position_fixes()          # tierb_common.R: reverse clear longitude sign mistakes, drop unusable positions
rm(allimg); invisible(gc())
say("Survey GPS fixes: ", sum(cov$position_fix %in% "flip_longitude_sign"), " longitude signs reversed; ",
    sum(cov$position_fix %in% "exclude"), " unusable positions")
say("Survey images with vehicle metadata rows: ", nrow(cov))

surv <- fr %>%
  left_join(cov, by = "image_id") %>%
  mutate(name_cruise_token = str_extract(image_id, "^[0-9]+"),
         # finite AND plausible: some GPS glitches are finite (e.g. longitude +73 instead of -73)
         has_meta = is.finite(latitude) & is.finite(longitude) &
           between(latitude, 35, 45) & between(longitude, -77, -65),
         region = case_when(!has_meta ~ NA_character_, longitude >= -71 ~ "GB", TRUE ~ "MAB")) %>%
  mutate(cov_imputed = has_meta & if_any(all_of(SENTINEL_VARS), ~ is.na(.x) | .x <= -90),
         across(all_of(SENTINEL_VARS), ~ if_else(!is.na(.x) & .x <= -90, NA_real_, as.numeric(.x)))) %>%
  group_by(name_cruise_token, region) %>%
  mutate(across(all_of(SENTINEL_VARS), ~ if_else(has_meta, coalesce(.x, median(.x, na.rm = TRUE)), .x))) %>%
  ungroup() %>%
  # FOV may have been imputed: keep mm per pixel consistent with it
  mutate(millimeter_per_pixel = if_else(is.finite(millimeter_per_pixel) & !cov_imputed, millimeter_per_pixel,
                                        sqrt(field_of_view_sq_meter / (1936 * 1216)) * 1000))
rm(cov)

# Calibration pool: every annotated 2026 primary image with metadata (tierb_common.R `meta`)
pm_all <- meta %>% filter(platform == "primary", has_meta, region %in% regions)
ALT_MAX <- if (ALT_MAX_SPEC == "annotated") max(pm_all$altitude, na.rm = TRUE) else as.numeric(ALT_MAX_SPEC)
say(sprintf("Altitude cutoff: %.2f m (%s)", ALT_MAX,
            if (ALT_MAX_SPEC == "annotated") "maximum altitude of the annotated 2026 primary images" else "SURVEY_ALT_MAX"))

surv <- surv %>%
  mutate(exclude = case_when(qc_exclude != "" ~ paste0("image quality: ", qc_exclude),
                             position_fix %in% "exclude" ~ "unusable GPS position",
                             !has_meta ~ "no vehicle metadata",
                             !region %in% regions ~ "outside GB/MAB",
                             is.na(altitude) | altitude > ALT_MAX ~ "above annotated altitude range",
                             TRUE ~ ""))
ex_tab <- surv %>% count(exclude, name = "images") %>% mutate(exclude = if_else(exclude == "", "(included)", exclude))
say("Survey images by exclusion reason:"); print(ex_tab)
write.csv(ex_tab, file.path(SURV_DIR, "survey_exclusions.csv"), row.names = FALSE)

surv_use <- surv %>% filter(exclude == "")
if (TEST_N > 0) {
  set.seed(SEED)
  surv_use <- surv_use %>% slice_sample(n = min(TEST_N, nrow(surv_use))) %>% arrange(date, time)
  say("TEST MODE: ", nrow(surv_use), " random survey images; outputs in ", SURV_DIR)
}
say("Survey images used: ", nrow(surv_use), " | ",
    paste(names(table(surv_use$region)), table(surv_use$region), collapse = ", "))

# Detections on the used images, with the covariates stage 1 needs
COV_COLS <- c("region", "latitude", "longitude", "altitude", "bottom_depth", "field_of_view_sq_meter",
              "millimeter_per_pixel", "ctd_temperature_celsius", "fluorometer_backscatter_ntu",
              "name_cruise_token")
sdet <- read.csv(file.path(IN_DIR, "survey_detections_2026.csv.gz"), stringsAsFactors = FALSE,
                 colClasses = c(image_id = "character")) %>%
  mutate(across(c(edge, edge_split, edge_border), ~ as.logical(.x))) %>%
  inner_join(surv_use %>% select(image_id, all_of(COV_COLS)), by = "image_id") %>%
  mutate(length_mm = length_px * millimeter_per_pixel)
say("Survey detections (conf >= 0.1): ", nrow(sdet), " on ", n_distinct(sdet$image_id), " images; edge boxes ",
    sprintf("%.1f%%", 100 * mean(sdet$edge)))

# Image structure features that do not depend on the arm (lowconf_frac does: per arm below)
t1 <- Sys.time()
feat_base <- image_detection_features(sdet %>% mutate(regional_f1_thresh = 0)) %>% select(-lowconf_frac)
say(sprintf("Structure features for %d images (%.1f min)", nrow(feat_base),
            as.numeric(difftime(Sys.time(), t1, units = "mins"))))

# ----------------------------------------------------------------------
# 2. One arm: thin the annotated images, fit both stages (as tierb_effort_cv.R)
# ----------------------------------------------------------------------
thin_fit <- function(pm, f, seed) {   # systematic along each transect, random start (as tierb_effort.R)
  if (f >= 1) return(pm)
  set.seed(seed)
  pm %>% group_by(transect_group) %>% arrange(transect_position, .by_group = TRUE) %>%
    mutate(fit_rank = cumsum(dataset == "test_GAM_train") - 1, start_u = runif(1),
           keep_row = dataset != "test_GAM_train" |
             (floor((fit_rank + 1) * f + start_u) - floor(fit_rank * f + start_u)) == 1) %>%
    ungroup() %>% filter(keep_row) %>% select(-fit_rank, -start_u, -keep_row)
}

fit_arm <- function(f, rep) {
  seed <- SEED + round(1000 * f) + rep
  d <- pm_all %>% mutate(dataset = "test_GAM_train")
  d <- suppressMessages(assign_folds(d, K = N_FOLDS, seed = seed, block_col = "transect_block_id"))
  d <- thin_fit(d, f, seed)
  tb <- build_tables(d); det <- add_re_factors(tb$det)
  f1 <- c(GB = NA_real_, MAB = NA_real_)
  for (r in regions) f1[r] <- f1_threshold(det %>% filter(region == r), tb$img %>% filter(region == r))$conf
  det$regional_f1_thresh <- unname(f1[det$region])

  # Stage 1: final fit per region + out-of-fold predictions for the stage-2 training inputs
  det$pred_p_oof <- NA_real_; s1 <- list(); used1 <- character(0)
  for (r in regions) {
    form <- V$s1[[r]]; id <- V$s1_id[[r]]
    tr <- det_fit_rows(det %>% filter(region == r))
    fit <- try_fit_det_gam(form, tr, engine = DET_ENGINE, label = paste(r, id))
    if (!fit_ok(fit)) { form <- S1_SIMPLE; id <- "M01_ConfOnly (fallback)"
      fit <- try_fit_det_gam(form, tr, engine = DET_ENGINE, label = paste(r, id)) }
    if (is.null(fit)) stop("stage-1 fit failed for ", r)
    s1[[r]] <- fit; used1[r] <- id
    for (j in seq_len(N_FOLDS)) {
      in_set <- det$region == r & !is.na(det$fold)
      fi <- which(in_set & det$fold != j); ho <- which(in_set & det$fold == j)
      if (!length(ho) || !length(fi)) next
      fj <- try_fit_det_gam(form, det_fit_rows(det[fi, ]), engine = DET_ENGINE, label = sprintf("%s fold %d", r, j))
      if (!fit_ok(fj)) fj <- try_fit_det_gam(S1_SIMPLE, det_fit_rows(det[fi, ]), engine = DET_ENGINE)
      if (!is.null(fj)) det$pred_p_oof[ho] <- predict_det_p(fj, det[ho, ])
    }
  }

  # Stage 2 on out-of-fold stage-1 sums + structure features (as tierb_effort_cv.R)
  img2 <- tb$img %>%
    left_join(det %>% group_by(image_id) %>% summarise(predicted_number = sum(pred_p_oof, na.rm = TRUE),
                                                       .groups = "drop"), by = "image_id") %>%
    mutate(predicted_number = replace_na(predicted_number, 0),
           pred_yolo = predicted_number, log_yolo_pred = log1p(pred_yolo))
  img2 <- add_crowding_features(img2, image_detection_features(det))
  s2 <- list(); used2 <- character(0)
  for (r in regions) {
    id <- V$s2[[r]]; g <- fit_tw(S2_CANDIDATES[[id]], img2[img2$region == r, ])
    if (is.null(g)) { id <- "M04_YoloLog (fallback)"; g <- fit_tw(S2_CANDIDATES$M04_YoloLog, img2[img2$region == r, ]) }
    if (is.null(g)) stop("stage-2 fit failed for ", r)
    s2[[r]] <- g; used2[r] <- id
  }
  info <- d %>% group_by(region) %>%
    summarise(fit_images = n(), fit_scallop_images = sum(n_annotations > 0), fit_scallops = sum(n_annotations),
              fit_area_m2 = sum(field_of_view_sq_meter, na.rm = TRUE), .groups = "drop") %>%
    mutate(s1_form = unname(used1[region]), s2_form = unname(used2[region]), f1_threshold = unname(f1[region]))
  list(s1 = s1, s2 = s2, f1 = f1, info = info)
}

# ----------------------------------------------------------------------
# 3. Apply one arm to the survey
# ----------------------------------------------------------------------
apply_arm <- function(fit) {
  p <- rep(NA_real_, nrow(sdet))
  for (r in regions) {
    idx <- which(sdet$region == r)
    if (length(idx)) p[idx] <- predict_det_p(fit$s1[[r]], sdet[idx, ])
  }
  thr <- unname(fit$f1[sdet$region])
  agg <- tibble(image_id = sdet$image_id, p = p, above = sdet$conf >= thr, low = sdet$conf < thr) %>%
    group_by(image_id) %>%
    summarise(stage1 = sum(p, na.rm = TRUE), f1_count = sum(above), lowconf_frac = mean(low), .groups = "drop")
  feats <- feat_base %>% left_join(agg %>% select(image_id, lowconf_frac), by = "image_id")
  img <- surv_use %>% select(image_id, region) %>%
    left_join(agg %>% select(image_id, stage1, f1_count), by = "image_id") %>%
    mutate(stage1 = replace_na(stage1, 0), f1_count = replace_na(f1_count, 0L),
           pred_yolo = stage1, log_yolo_pred = log1p(pred_yolo))
  img <- add_crowding_features(img, feats)
  img$two_stage <- NA_real_
  for (r in regions) {
    idx <- which(img$region == r)
    if (length(idx)) img$two_stage[idx] <- as.numeric(predict(fit$s2[[r]], as.data.frame(img[idx, ]), type = "response"))
  }
  o <- match(surv_use$image_id, img$image_id)
  list(det_p = p, n_survey = nrow(surv_use), n_det = nrow(sdet),
       f1_count = img$f1_count[o], stage1 = img$stage1[o], two_stage = img$two_stage[o])
}

# ----------------------------------------------------------------------
# 4. Arms (cached; resumable; optional parallel)
# ----------------------------------------------------------------------
FRACS <- unique(c(pmin(1, SURVEY_STEP / RATES), 1))
grid <- tidyr::expand_grid(fraction = FRACS, rep = seq_len(N_REPS)) %>%
  filter(fraction < 1 | rep == 1) %>%
  mutate(rate = SURVEY_STEP / fraction, arm = sprintf("r%04d_d%d", round(rate), rep)) %>%
  arrange(desc(rate), rep)
if (TEST_N > 0) grid <- grid %>% filter(rep == 1, fraction %in% c(1, FRACS[min(3, length(FRACS))]))
say("Arms: ", nrow(grid), " (", paste(grid$arm, collapse = ", "), "); variant ", VARIANT, "; ", N_CORES, " core(s)")

t0 <- Sys.time()
# A cached fit is reused only if the calibration pool is unchanged (e.g. after GPS fixes it is refitted)
PM_SIG <- paste(names(table(pm_all$region)), table(pm_all$region), sum(pm_all$n_annotations),
                sep = ":", collapse = ",")
run_task <- function(i) {
  g <- grid[i, ]; f_cache <- file.path(CACHE, sprintf("%s_%s.rds", VARIANT, g$arm))
  res <- if (file.exists(f_cache)) readRDS(f_cache) else NULL
  if (!is.null(res) && !identical(res$pm_sig, PM_SIG)) res <- NULL          # stale fit: refit
  if (!is.null(res) && identical(res$n_survey, nrow(surv_use)) && identical(res$n_det, nrow(sdet))) return(f_cache)
  out <- tryCatch({
    fit <- if (!is.null(res)) res[c("s1", "s2", "f1", "info")] else fit_arm(g$fraction, g$rep)
    c(fit, apply_arm(fit), list(pm_sig = PM_SIG))
  }, error = function(e) { say("  !! ", g$arm, " failed: ", conditionMessage(e)); NULL })
  if (!is.null(out)) saveRDS(out, f_cache)
  say(sprintf("  [%d/%d] %s %s (%.1f min elapsed)", i, nrow(grid), g$arm, if (is.null(out)) "FAILED" else "done",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (is.null(out)) NA_character_ else f_cache
}
done <- if (N_CORES > 1) unlist(mclapply(seq_len(nrow(grid)), run_task, mc.cores = N_CORES, mc.preschedule = FALSE)) else
  vapply(seq_len(nrow(grid)), run_task, character(1))
grid$ok <- !is.na(done)
if (any(!grid$ok)) say("!! ", sum(!grid$ok), " arms missing; rerun the script to retry them (finished arms are kept).")
grid <- grid %>% filter(ok)
res <- setNames(lapply(grid$arm, function(a) readRDS(file.path(CACHE, sprintf("%s_%s.rds", VARIANT, a)))), grid$arm)

# ----------------------------------------------------------------------
# 5. Outputs
# ----------------------------------------------------------------------
arms <- bind_rows(lapply(grid$arm, function(a) res[[a]]$info %>% mutate(arm = a, .before = 1))) %>%
  left_join(grid %>% select(arm, fraction, rate, rep), by = "arm") %>%
  rename(survey_frames_per_annotated = rate, draw = rep) %>%
  relocate(arm, survey_frames_per_annotated, draw, fraction)
write.csv(arms, file.path(SURV_DIR, "survey_arms.csv"), row.names = FALSE)

est <- surv_use %>% select(image_id)
for (a in grid$arm) {
  est[[paste0("f1_count_", a)]]  <- res[[a]]$f1_count
  est[[paste0("stage1_", a)]]    <- res[[a]]$stage1
  est[[paste0("two_stage_", a)]] <- res[[a]]$two_stage
}
write.csv(est, gzfile(file.path(SURV_DIR, "survey_image_estimates_2026.csv.gz")), row.names = FALSE)
write.csv(surv %>% mutate(included = image_id %in% surv_use$image_id),
          gzfile(file.path(SURV_DIR, "survey_images_2026.csv.gz")), row.names = FALSE)

det_out <- sdet %>% select(det_id, image_id, region, conf, boxsize, length_px, millimeter_per_pixel, length_mm,
                           edge, edge_split, edge_border)
for (a in grid$arm) det_out[[paste0("p_", a)]] <- res[[a]]$det_p
write.csv(det_out, gzfile(file.path(SURV_DIR, "survey_detections_p_2026.csv.gz")), row.names = FALSE)

# Totals and density per arm x region, with the annotated images' manual density for reference
manual <- pm_all %>% filter(!is.na(field_of_view_sq_meter)) %>% group_by(region) %>%
  summarise(manual_annotated_images = n(),
            manual_density_per_m2 = sum(n_annotations) / sum(field_of_view_sq_meter), .groups = "drop")
# The annotated images' own YOLO F1 count (same thresholds per arm). The survey / annotated ratio
# of F1 densities measures how dense the annotated images are relative to the survey, so
# manual density x that ratio is what the survey density would be if the calibration were exact
# (ratio estimator). The raw survey-vs-manual difference mixes this sample composition with
# calibration error; the ratio-adjusted difference isolates the calibration.
ann_ids  <- pm_all$image_id[!is.na(pm_all$field_of_view_sq_meter)]
ann_det  <- det_all %>% filter(image_id %in% ann_ids) %>%
  inner_join(pm_all %>% select(image_id, region), by = "image_id")
ann_area <- pm_all %>% filter(image_id %in% ann_ids) %>% group_by(region) %>%
  summarise(ann_area_m2 = sum(field_of_view_sq_meter), .groups = "drop")
ann_f1 <- bind_rows(lapply(grid$arm, function(a) {
  thr <- res[[a]]$f1
  ann_det %>% group_by(region) %>% summarise(ann_f1 = sum(conf >= unname(thr[region])), .groups = "drop") %>%
    mutate(arm = a)
})) %>%
  left_join(ann_area, by = "region") %>%
  transmute(arm, region, annotated_f1_density_per_m2 = ann_f1 / ann_area_m2)

base <- surv_use %>% select(region, field_of_view_sq_meter)
totals <- bind_rows(lapply(grid$arm, function(a) {
  base %>% mutate(f1 = res[[a]]$f1_count, s1 = res[[a]]$stage1, ts = res[[a]]$two_stage) %>%
    group_by(region) %>%
    summarise(images = n(), area_m2 = sum(field_of_view_sq_meter), total_f1_count = sum(f1),
              total_stage1 = sum(s1), total_two_stage = sum(ts), .groups = "drop") %>%
    mutate(arm = a, .before = 1)
})) %>%
  left_join(arms %>% select(arm, region, survey_frames_per_annotated, draw, fit_scallop_images), by = c("arm", "region")) %>%
  mutate(density_f1_per_m2 = total_f1_count / area_m2, density_stage1_per_m2 = total_stage1 / area_m2,
         density_two_stage_per_m2 = total_two_stage / area_m2) %>%
  left_join(manual, by = "region") %>%
  left_join(ann_f1, by = c("arm", "region")) %>%
  mutate(pct_diff_two_stage_vs_annotated_manual = 100 * (density_two_stage_per_m2 / manual_density_per_m2 - 1),
         survey_vs_annotated_f1_pct = 100 * (density_f1_per_m2 / annotated_f1_density_per_m2 - 1),
         ratio_expected_density_per_m2 = manual_density_per_m2 * density_f1_per_m2 / annotated_f1_density_per_m2,
         pct_diff_two_stage_vs_ratio = 100 * (density_two_stage_per_m2 / ratio_expected_density_per_m2 - 1))
write.csv(totals, file.path(SURV_DIR, "survey_totals.csv"), row.names = FALSE)
say("\nSurvey density (scallops per m2) by annotation budget (median and range over draws):")
print(totals %>% group_by(region, survey_frames_per_annotated) %>%
        summarise(draws = n(), fit_scallop_images = median(fit_scallop_images),
                  two_stage = sprintf("%.4f [%.4f-%.4f]", median(density_two_stage_per_m2),
                                      min(density_two_stage_per_m2), max(density_two_stage_per_m2)),
                  stage1 = sprintf("%.4f", median(density_stage1_per_m2)),
                  f1_count = sprintf("%.4f", median(density_f1_per_m2)),
                  manual_annotated = sprintf("%.4f", first(manual_density_per_m2)),
                  survey_vs_annotated_f1 = sprintf("%+.1f%%", median(survey_vs_annotated_f1_pct)),
                  ratio_expected = sprintf("%.4f", median(ratio_expected_density_per_m2)),
                  two_stage_vs_ratio = sprintf("%+.1f%%", median(pct_diff_two_stage_vs_ratio)), .groups = "drop") %>%
        arrange(region, desc(survey_frames_per_annotated)), n = Inf, width = Inf)

# Length frequency: stage-1 p-weighted (and F1-threshold) detections, with / without edge boxes
bins <- seq(0, MAX_SH_MM - LF_BIN, by = LF_BIN)
lf <- bind_rows(lapply(grid$arm, function(a) {
  thr <- res[[a]]$f1
  d <- det_out %>% transmute(region, length_mm, edge, p = .data[[paste0("p_", a)]],
                             f1 = conf >= unname(thr[region])) %>%
    filter(!is.na(length_mm), length_mm > 0, length_mm <= MAX_SH_MM) %>%
    mutate(bin_mm = pmin(floor(length_mm / LF_BIN) * LF_BIN, MAX_SH_MM - LF_BIN))
  one <- function(x, set) x %>% group_by(region, bin_mm) %>%
    summarise(n_p = sum(p, na.rm = TRUE), n_f1 = sum(f1), .groups = "drop") %>% mutate(edge_set = set)
  tot <- totals %>% filter(arm == a) %>% select(region, total_two_stage)
  bind_rows(one(d, "all detections"), one(d %>% filter(!edge), "edge boxes removed")) %>%
    complete(region, edge_set, bin_mm = bins, fill = list(n_p = 0, n_f1 = 0)) %>%
    group_by(region, edge_set) %>%
    mutate(prop_p = n_p / sum(n_p), prop_f1 = n_f1 / sum(n_f1)) %>% ungroup() %>%
    left_join(tot, by = "region") %>%
    mutate(abundance_two_stage = prop_p * total_two_stage, arm = a, .before = 1)
}))
write.csv(lf, file.path(SURV_DIR, "survey_length_frequency.csv"), row.names = FALSE)

lf_stats <- bind_rows(lapply(grid$arm, function(a) {
  det_out %>% transmute(region, length_mm, edge, p = .data[[paste0("p_", a)]]) %>%
    filter(!is.na(length_mm), length_mm > 0, length_mm <= MAX_SH_MM, !is.na(p)) %>%
    { bind_rows(mutate(., edge_set = "all detections"), filter(., !edge) %>% mutate(edge_set = "edge boxes removed")) } %>%
    group_by(region, edge_set) %>%
    summarise(weighted_n = sum(p), mean_mm = weighted.mean(length_mm, p),
              share_lt40mm = sum(p[length_mm < 40]) / sum(p), .groups = "drop") %>%
    mutate(arm = a, .before = 1)
}))
write.csv(lf_stats, file.path(SURV_DIR, "survey_length_summary.csv"), row.names = FALSE)
main_arm <- grid$arm[which.min(grid$rate)]          # all annotations
say("\nShell height, arm ", main_arm, " (p-weighted): with vs without edge boxes")
print(lf_stats %>% filter(arm == main_arm) %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
say(sprintf("Detections longer than %d mm (left out of the length frequency): %d", MAX_SH_MM,
            sum(det_out$length_mm > MAX_SH_MM, na.rm = TRUE)))

# Figures
p_lf <- lf %>% filter(arm == main_arm) %>%
  mutate(region = recode(region, GB = "Georges Bank", MAB = "Mid-Atlantic Bight")) %>%
  ggplot(aes(bin_mm + LF_BIN / 2, prop_p, colour = edge_set)) +
  geom_step(direction = "mid", linewidth = 0.6) +
  facet_wrap(~ region, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("all detections" = "#2a78d6", "edge boxes removed" = "#e07b39")) +
  labs(x = "Shell height (mm, 5 mm bins)", y = "Share of p-weighted detections", colour = NULL,
       title = sprintf("2026 survey length frequency (calibration %s)", main_arm)) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(FIG_DIR, if (TEST_N > 0) "tierb2026_survey_lf_test.png" else "tierb2026_survey_lf.png"),
       p_lf, width = 6, height = 5, dpi = 300, bg = "white")
rate_lab <- function(x) sprintf("1 in %s", formatC(round(x), format = "d", big.mark = ","))
p_den <- totals %>% mutate(region = recode(region, GB = "Georges Bank", MAB = "Mid-Atlantic Bight"),
                           rate = factor(rate_lab(survey_frames_per_annotated),
                                         levels = rate_lab(sort(unique(round(survey_frames_per_annotated)), decreasing = TRUE)))) %>%
  ggplot(aes(rate, density_two_stage_per_m2)) +
  geom_hline(aes(yintercept = manual_density_per_m2), linetype = 2, colour = "grey60") +
  geom_point(aes(y = ratio_expected_density_per_m2), shape = 4, colour = "grey20") +
  geom_point(colour = "#2a78d6", alpha = 0.7) +
  facet_wrap(~ region, scales = "free_y") +
  labs(x = "Annotation budget (annotated frames per survey frames)", y = "Survey density, two-stage (scallops per m2)",
       caption = paste("Blue: two-stage survey density. x: ratio-expected density (manual x survey/annotated F1 ratio).",
                       "Dashed: raw manual density of the annotated images (a denser sample in GB)")) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid.minor = element_blank())
ggsave(file.path(FIG_DIR, if (TEST_N > 0) "tierb2026_survey_density_test.png" else "tierb2026_survey_density.png"),
       p_den, width = 7, height = 3.5, dpi = 300, bg = "white")

# Data dictionary
dict <- tribble(
  ~file, ~column, ~description,
  "survey_images_2026", "image_id", "Image name without extension (cruise.date.time.frame); key to the other files",
  "survey_images_2026", "drive / image_uid", "Copy that was scored: V (preferred) or W (only copy, or V unreadable)",
  "survey_images_2026", "other_copy_differs", "TRUE if the other drive's copy has different pixels (W brighter/bluer); NA if no other copy",
  "survey_images_2026", "is_annotated", "Image is in the 2026 annotation set",
  "survey_images_2026", "gray_mean, gray_std, sat_frac, mean_r/g/b", "Left-frame colour statistics from inference (sat_frac = share of pixels >= 250)",
  "survey_images_2026", "latitude ... vehicle_pitch_angle", "Vehicle metadata (allimg_2026.RData); FOV with the 46.12 deg roll offset removed; sentinels imputed (cov_imputed)",
  "survey_images_2026", "region", "GB if longitude >= -71, else MAB",
  "survey_images_2026", "exclude / included", "Why an image is left out (image quality, metadata, region, altitude above the annotated range)",
  "survey_image_estimates_2026", "f1_count_<arm>", "YOLO detections with confidence >= the arm's regional F1-optimal threshold",
  "survey_image_estimates_2026", "stage1_<arm>", "Sum of stage-1 detection-GAM p(true detection) over the image's detections",
  "survey_image_estimates_2026", "two_stage_<arm>", "Two-stage calibrated scallop count for the image (recommended estimate); density = count / field_of_view_sq_meter",
  "survey_detections_p_2026", "length_mm", "Shell height = mean of box width and height (px) x mm per pixel",
  "survey_detections_p_2026", "edge, edge_split, edge_border", "Box within 1 px of a frame edge; edge_split = the stereo split (right side), edge_border = left/top/bottom",
  "survey_detections_p_2026", "p_<arm>", "Stage-1 p(true detection) under the arm; the weight for length frequencies",
  "survey_arms", "arm", "r<N>_d<k>: calibration fitted on 1 annotated frame per N survey frames (N = 50: all annotations), draw k (random start of the systematic thinning)",
  "survey_arms", "fit_images, fit_scallop_images, fit_scallops", "Annotated images used to fit the arm, by region",
  "survey_arms", "s1_form, s2_form", "Model forms used (fallback = simpler form after a failed fit)",
  "survey_totals", "density_*_per_m2", "Total count / total imaged area of the included survey images; manual_density_per_m2 = the annotated 2026 images (reference, not independent)",
  "survey_totals", "pct_diff_two_stage_vs_annotated_manual", "Survey two-stage density vs the annotated images' manual density: mixes sample composition (annotated images are not a self-weighting sample of the survey) with calibration error",
  "survey_totals", "survey_vs_annotated_f1_pct", "YOLO F1-count density of the survey vs of the annotated images: how much denser/sparser the annotated sample is (detector-only, no calibration)",
  "survey_totals", "ratio_expected_density_per_m2, pct_diff_two_stage_vs_ratio", "Manual density x survey/annotated F1 ratio (ratio estimator) and the two-stage difference from it: isolates calibration error from sample composition",
  "survey_length_frequency", "n_p, prop_p", "p-weighted detections and share per 5 mm bin (<= 180 mm), by region and edge set",
  "survey_length_frequency", "n_f1, prop_f1", "Same for detections above the F1 threshold (unweighted)",
  "survey_length_frequency", "abundance_two_stage", "prop_p x the region's two-stage total (assumes size does not change detection beyond stage 1)")
write.csv(dict, file.path(SURV_DIR, "survey_data_dictionary.csv"), row.names = FALSE)
say(sprintf("\nDone in %.1f min. Outputs in %s", as.numeric(difftime(Sys.time(), t_start, units = "mins")), SURV_DIR))
