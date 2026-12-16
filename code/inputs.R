# All paths start at the release folder containing code/. Never write into inputs.
tabular_dir <- function() {
  explicit <- Sys.getenv("PKO_TABULAR_DIR")
  candidates <- if (nzchar(explicit)) explicit else c(
    "pko_tabular_data", "data_FigShare/pko_tabular_data", ".",
    "../data_FigShare/pko_tabular_data"
  )
  found <- candidates[file.exists(file.path(candidates, "data", "per_animal_master.csv"))]
  if (!length(found)) stop(
    "Cannot find the Figshare tables. Extract pko_tabular_data/ beside code/ so ",
    "pko_tabular_data/data/per_animal_master.csv exists, or set PKO_TABULAR_DIR ",
    "to the folder containing both data/ and source_data/.\nSearched from ",
    getwd(), " in ", paste(candidates, collapse = ", "), call. = FALSE)
  normalizePath(found[1], mustWork = TRUE)
}

required_inputs <- function(root) {
  files <- c(file.path("data", c(
    "per_animal_master.csv", "mice.txt", "dmv_od_per_animal.csv", "il1b_raw.csv",
    "brainstem_region_counts.csv", "EXPORT_INFO.json", "brainstem_analysis_sections.csv",
    "brainstem_analysis_coverage.csv", "brainstem_analysis_data.csv", "body_weight.csv"
  )), "source_data/Challenging Beam/inputs/beam.txt",
      "source_data/brainstem pathology/inputs/brainstem_region_od.csv")
  absent <- files[!file.exists(file.path(root, files))]
  if (length(absent)) stop(
    "Missing required files in ", root, ":\n  ", paste(absent, collapse = "\n  "),
    "\nExtract the complete pko_tabular_data folder, keeping its subfolders intact.",
    call. = FALSE)
  files
}

check_values <- function(calculated, stored, label, tol = 1e-10) {
  if (length(calculated) != length(stored) || any(!is.finite(calculated)) ||
      any(!is.finite(stored)) || any(abs(calculated - stored) > tol))
    stop("Source measurements disagree with ", label, ". Check the data version.",
         call. = FALSE)
}

# Each mouse contributes the mean of the trial ratios, not the ratio of two means.
beam_means <- function(root, master) {
  x <- read.delim(file.path(root, "source_data/Challenging Beam/inputs/beam.txt"),
                  na.strings = "", quote = "", comment.char = "")
  if (nrow(x) != 370L || !setequal(x$mID, master$mID) ||
      !all(x$Trial %in% 1:5) || !all(x$dpi %in% c(0, 30)) ||
      anyDuplicated(x[c("mID", "dpi", "Trial")]))
    stop("Expected 5 unique beam trials per mouse at each of 0 and 30 dpi.")
  # Exclude the incomplete traversal for every measure. Include governs time only.
  drop <- with(x, mID == "4718-1" & dpi == 30 & Trial == 5)
  stopifnot(sum(drop) == 1L)
  x <- x[!drop, ]
  tallies <- x[paste0("Beam.Error", 1:4)]
  stopifnot(all(vapply(tallies, is.numeric, logical(1))),
            all(as.matrix(tallies) >= 0, na.rm = TRUE),
            all(is.finite(x$Beam.Steps) & x$Beam.Steps > 0),
            is.logical(x$Include), !anyNA(x$Include))
  timed <- x[x$Include, ]
  stopifnot(all(is.finite(timed$Beam.Time) & timed$Beam.Time > 0))
  x$errors <- rowSums(tallies, na.rm = TRUE)  # blank error tallies count as zero
  x$eps <- x$errors / x$Beam.Steps
  x$trials <- 1L
  avg <- aggregate(cbind(eps, errors, Beam.Steps) ~ mID + dpi, x, mean)
  names(avg) <- c("mID", "dpi", "eps", "err", "steps")
  avg <- merge(avg, aggregate(trials ~ mID + dpi, x, sum), by = c("mID", "dpi"))
  # The flag identifies unreliable times without excluding scorable errors or steps.
  timed$time_trials <- 1L
  timed$time <- timed$Beam.Time
  avg <- merge(avg, aggregate(time ~ mID + dpi, timed, mean), by = c("mID", "dpi"))
  avg <- merge(avg, aggregate(time_trials ~ mID + dpi, timed, sum), by = c("mID", "dpi"))
  stopifnot(nrow(avg) == 74L, sum(avg$trials) == 369L,
            all(avg$time_trials <= avg$trials),
            sum(avg$time_trials[avg$dpi == 0]) == 168L,
            sum(avg$time_trials[avg$dpi == 30]) == 169L)
  avg
}

# Check the analysis columns against both archived mouse-level tables.
verify_dmv <- function(root, master) {
  x <- read.csv(file.path(root, "source_data/brainstem pathology/inputs/brainstem_region_od.csv"))
  x <- subset(x, region == "DMV")
  od <- read.csv(file.path(root, "data/dmv_od_per_animal.csv"))
  stopifnot(nrow(od) == 35L, !anyDuplicated(od$mID), nrow(x) == 259L,
            !anyDuplicated(x[c("mouse", "section_id", "obs_id")]),
            all(is.finite(x$area_mm2) & x$area_mm2 > 0),
            setequal(x$mouse, od$mID),
            setequal(od$mID, master$mID[!is.na(master$dmv_od_bg_corr)]))
  groups <- split(x, x$mouse)[od$mID]
  j <- match(od$mID, master$mID)
  counts <- vapply(groups, nrow, integer(1))
  check_values(counts, od$n_outlines, "DMV outline counts")
  check_values(counts, master$dmv_outlines[j], "master DMV outline counts")
  fields <- c(od_bg_corr = "dmv_od_bg_corr", iod_corr_mm2 = "dmv_iod_corr_mm2",
              pos_frac_20 = "dmv_pos_frac_20", od_mean = "dmv_od_mean_raw",
              od_bg_lo_corr = NA_character_)
  for (v in names(fields)) {
    w <- vapply(groups, function(g) weighted.mean(g[[v]], g$area_mm2), numeric(1))
    check_values(w, od[[v]], paste("area-weighted", v))
    if (!is.na(fields[[v]])) check_values(w, master[[fields[[v]]]][j], fields[[v]])
  }
  cat("Verified area-weighted DMV measurements for", nrow(od), "mice and", nrow(x), "outlines.\n")
  # Preserve the exact stored precision after verification, including for ranks.
  od
}

analysis_inputs <- function(root = tabular_dir()) {
  paths <- required_inputs(root)
  m <- read.csv(file.path(root, "data/per_animal_master.csv"))
  stopifnot(nrow(m) == 37L, !anyNA(m$mID), !anyDuplicated(m$mID))
  beam <- beam_means(root, m)
  for (day in c(0, 30)) {
    z <- beam[beam$dpi == day, ]
    z <- z[match(m$mID, z$mID), ]
    fields <- c("eps", "err", "steps", "time")
    cols <- paste0("beam_", fields, "_", day, "dpi")
    check_values(z$eps, m[[cols[1]]], cols[1])
    check_values(z$time, m[[cols[4]]], cols[4])
    changed <- rowSums(abs(m[cols] - z[fields]) > 1e-10) > 0
    cat(sprintf("Beam at %d dpi: %d completed trials, %d eligible times, %d mice. Means updated for %d mice.\n",
                day, sum(z$trials), sum(z$time_trials), nrow(z), sum(changed)))
    m[cols] <- z[fields]
  }
  list(master = m, beam = beam, od = verify_dmv(root, m), files = paths)
}
