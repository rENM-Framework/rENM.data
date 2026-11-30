# data-fixed_effort.R
# Fixed-effort selection of presences (rENM v0.3.0).
#
# As eBird birding grows, a place visited more often gives a scarce bird more
# chances to be recorded, so marginal places tend to appear as presences only
# in later periods. Fixed-effort selection holds the number of checklists at
# each place constant across periods: every 0.01-degree square (about 1 km)
# with checklists in the first period and at least as many in every later
# period keeps its first-period number of checklists, drawn at random once per
# project. A species is present in a square and period if any drawn checklist
# reported it.


# Internal helpers --------------------------------------------------------------

# Normalized column lookup: "SAMPLING EVENT IDENTIFIER", "SAMPLING.EVENT.IDENTIFIER"
# and "sampling_event_identifier" all match.
#' @noRd
.fe_col <- function(nms, want) {
  norm <- function(x) gsub("[^A-Z0-9]", "", toupper(x))
  i <- match(norm(want), norm(nms))
  if (is.na(i)) NA_character_ else nms[i]
}

# One key per checklist: the group identifier when the checklist was shared,
# else its own sampling event identifier.
#' @noRd
.fe_key <- function(sampling, group) {
  # A blank group identifier can arrive as NA or, from a CSV written by
  # utils::write.csv(), as the text "NA". Both mean "not shared".
  group[is.na(group) | group == "NA"] <- ""
  ifelse(nzchar(group), group, sampling)
}

# Start year of the 5-year period holding each year, NA outside the periods.
#' @noRd
.fe_period <- function(year, periods) {
  p <- periods[1L] + 5L * ((year - periods[1L]) %/% 5L)
  p[is.na(year) | year < min(periods) | year > max(periods) + 4L] <- NA_integer_
  as.integer(p)
}

# Square identifier for a cell size in degrees. 1 / cell is used as a
# multiplier so that cell = 0.01 gives round(lon * 100), as in the bench work.
#' @noRd
.fe_square <- function(lon, lat, cell) {
  m <- 1 / cell
  sprintf("%d_%d", as.integer(round(lon * m)), as.integer(round(lat * m)))
}

# Read selected columns of a tab- or comma-separated file, plain or gzipped.
#' @noRd
.fe_read <- function(path, want, sep = "auto") {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required for fixed-effort selection.", call. = FALSE)
  }
  is_gz <- grepl("\\.gz$", path, ignore.case = TRUE)
  hdr <- if (is_gz) {
    con <- gzfile(path, "r"); on.exit(close(con), add = TRUE); readLines(con, n = 1L)
  } else readLines(path, n = 1L)
  hsep <- if (sep == "auto") (if (grepl("\t", hdr, fixed = TRUE)) "\t" else ",") else sep
  nms <- gsub('^"|"$', "", strsplit(hdr, hsep, fixed = TRUE)[[1L]])
  cols <- vapply(want, function(w) .fe_col(nms, w), character(1))
  if (anyNA(cols)) {
    stop("Column(s) not found in ", path, ": ", paste(want[is.na(cols)], collapse = ", "), call. = FALSE)
  }
  args <- list(select = unname(cols), sep = hsep, colClasses = "character",
               showProgress = FALSE, na.strings = "")
  if (hsep == "\t") args$quote <- ""
  dt <- if (is_gz) {
    do.call(data.table::fread, c(list(cmd = sprintf("gzip -dc %s", shQuote(path))), args))
  } else {
    do.call(data.table::fread, c(list(file = path), args))
  }
  data.table::setnames(dt, unname(cols), names(want))
  dt
}

#' @noRd
.fe_parse_extent <- function(extent_fp) {
  .parse_pair <- function(s) {
    m <- regexec("\\(([-0-9.]+)\\s*,\\s*([-0-9.]+)\\)", s, perl = TRUE)
    v <- regmatches(s, m)
    if (length(v) == 1L && length(v[[1L]]) == 3L) as.numeric(v[[1L]][2:3]) else c(NA_real_, NA_real_)
  }
  txt <- readLines(extent_fp, warn = FALSE)
  ul  <- .parse_pair(grep("Upper-left",  txt, ignore.case = TRUE, value = TRUE)[1L])
  lr  <- .parse_pair(grep("Lower-right", txt, ignore.case = TRUE, value = TRUE)[1L])
  if (any(is.na(c(ul, lr)))) stop("Failed to parse coordinates from extent.txt.", call. = FALSE)
  c(xmin = min(ul[1L], lr[1L]), xmax = max(ul[1L], lr[1L]),
    ymin = min(ul[2L], lr[2L]), ymax = max(ul[2L], lr[2L]))
}

#' @noRd
.fe_survey_path <- function(s, project_root) {
  p <- s$effort_survey
  if (!grepl("^(/|~|[A-Za-z]:)", p)) p <- file.path(project_root, p)
  .expand(p)
}


# Exported functions ------------------------------------------------------------

#' Pool eBird checklists for a fixed-effort survey
#'
#' Writes one row per checklist from one or more eBird files: the eBird
#' Sampling Event Data file (all checklists; recommended) or species files from
#' the eBird Basic Dataset. A shared (group) checklist appears once, under its
#' group identifier. The pool is the population from which
#' \code{\link{build_fixed_effort_survey}()} draws.
#'
#' @param sources Character vector of file paths (tab-separated, plain or
#'   \code{.gz}). Each must have the columns SAMPLING EVENT IDENTIFIER, GROUP
#'   IDENTIFIER, LATITUDE, LONGITUDE, OBSERVATION DATE, and ALL SPECIES
#'   REPORTED.
#' @param out_file Path of the pool file to write (tab-separated).
#' @param extent Optional numeric \code{c(xmin, xmax, ymin, ymax)} in degrees;
#'   checklists outside are dropped.
#' @param complete_only Logical. Keep only complete checklists (all species
#'   reported). Default \code{FALSE}.
#' @param project_dir Project directory, used for the periods; checklists
#'   outside the project's periods are dropped.
#'
#' @return Invisibly, a list with the counts read and written.
#' @export
pool_checklists <- function(sources, out_file, extent = NULL, complete_only = FALSE,
                            project_dir = NULL) {
  if (!is.character(sources) || !length(sources) || !all(file.exists(sources))) {
    stop("'sources' must name existing files.", call. = FALSE)
  }
  periods <- rENM.core::rENM_periods(project_dir)
  want <- c(sampling = "SAMPLING EVENT IDENTIFIER", group = "GROUP IDENTIFIER",
            latitude = "LATITUDE", longitude = "LONGITUDE",
            date = "OBSERVATION DATE", complete = "ALL SPECIES REPORTED")
  parts <- list(); n_read <- 0
  for (f in sources) {
    .catln("pool_checklists: reading ", f)
    d <- .fe_read(f, want)
    n_read <- n_read + nrow(d)
    d[, `:=`(longitude = suppressWarnings(as.numeric(longitude)),
             latitude  = suppressWarnings(as.numeric(latitude)),
             period    = .fe_period(suppressWarnings(as.integer(substr(date, 1L, 4L))), periods))]
    keep <- !is.na(d$period) & !is.na(d$longitude) & !is.na(d$latitude)
    if (!is.null(extent)) {
      keep <- keep & d$longitude >= extent[1L] & d$longitude <= extent[2L] &
        d$latitude >= extent[3L] & d$latitude <= extent[4L]
    }
    if (isTRUE(complete_only)) keep <- keep & d$complete %in% "1"
    d <- d[keep]
    d[, key := .fe_key(sampling, group)]
    parts[[length(parts) + 1L]] <- d[, .(key, longitude, latitude, date, complete, period)]
    .catln("  kept ", nrow(d), " rows")
  }
  pool <- data.table::rbindlist(parts)
  pool <- pool[!duplicated(pool$key)]
  .mkdir(dirname(out_file))
  data.table::fwrite(pool, out_file, sep = "\t")
  .catln("pool_checklists: ", nrow(pool), " checklists written to ", out_file)
  invisible(list(out_file = out_file, rows_read = n_read, checklists = nrow(pool),
                 periods = periods, complete_only = complete_only))
}

#' Build the project's fixed-effort survey
#'
#' Draws, once per project, the checklists every species is read from. The
#' grid is every square of \code{cell} degrees with checklists in the first
#' period and at least as many in every later period. Its first-period count is
#' its fixed effort. In each period, exactly that many of the square's
#' checklists are drawn at random. The grid and the draw depend on birding
#' alone, never on a species.
#'
#' Writes the survey (\code{period}, \code{key}, \code{square}) to the
#' \code{effort_survey} path in the project settings, a grid file
#' (\code{-grid.csv}: square, effort, and checklists per period) and a log
#' (\code{.log}) beside it.
#'
#' @param pool_file Pool written by \code{\link{pool_checklists}()}.
#' @param project_dir Project directory (periods and survey path from its
#'   settings).
#' @param seed Whole number. Seed for the draw. Default 20261124.
#' @param cell Square size in degrees. Default 0.01 (about 1 km).
#'
#' @return Invisibly, a list with the grid size and checklists per period.
#' @export
build_fixed_effort_survey <- function(pool_file, project_dir = NULL, seed = 20261124,
                                      cell = 0.01) {
  root <- rENM.core::rENM_project_dir(project_dir)
  s <- rENM.core::rENM_settings(root)
  periods <- rENM.core::rENM_periods(root)
  out <- .fe_survey_path(s, root)
  .mkdir(dirname(out))

  pool <- .fe_read(pool_file, c(key = "key", longitude = "longitude", latitude = "latitude", date = "date"))
  pool[, `:=`(longitude = as.numeric(longitude), latitude = as.numeric(latitude),
              period = .fe_period(as.integer(substr(date, 1L, 4L)), periods))]
  pool <- pool[!is.na(period) & !is.na(longitude) & !is.na(latitude)]
  if (anyDuplicated(pool$key)) stop("The pool repeats a checklist key: ", pool_file, call. = FALSE)
  pool[, square := .fe_square(longitude, latitude, cell)]

  # Checklists per square and period; the grid rule.
  n <- pool[, .N, keyby = .(square, period)]
  wide <- data.table::dcast(n, square ~ period, value.var = "N", fill = 0L)
  pc <- as.character(periods)
  for (p in setdiff(pc, names(wide))) wide[, (p) := 0L]
  first <- wide[[pc[1L]]]
  ok <- first > 0L
  for (p in pc[-1L]) ok <- ok & wide[[p]] >= first
  grid <- wide[ok, c("square", pc), with = FALSE]
  grid[, effort := get(pc[1L])]
  data.table::setcolorder(grid, c("square", "effort", pc))
  if (!nrow(grid)) stop("No square has checklists in every period at the first period's level.", call. = FALSE)

  # The draw: sorted first, so the result does not depend on the pool's order.
  sel <- pool[square %in% grid$square]
  sel <- merge(sel, grid[, .(square, effort)], by = "square")
  data.table::setorder(sel, square, period, key)
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(seed)
  drawn <- sel[, .SD[sample.int(.N, effort[1L])], by = .(square, period), .SDcols = c("key", "effort")]
  survey <- drawn[, .(period, key, square)]
  data.table::setorder(survey, period, square, key)

  data.table::fwrite(survey, out)
  grid_fp <- sub("\\.csv$", "-grid.csv", out)
  data.table::fwrite(grid, grid_fp)
  per <- survey[, .N, keyby = period]
  log_fp <- sub("\\.csv$", ".log", out)
  writeLines(c(
    "Fixed-effort survey (rENM.data::build_fixed_effort_survey)",
    paste0("Written:        ", .now()),
    paste0("Pool:           ", normalizePath(pool_file)),
    paste0("Pool MD5:       ", unname(tools::md5sum(pool_file))),
    paste0("Pool checklists in the periods: ", nrow(pool)),
    paste0("Periods:        ", paste(periods, collapse = ", ")),
    paste0("Cell (degrees): ", cell),
    paste0("Seed:           ", seed),
    paste0("Grid squares:   ", nrow(grid)),
    paste0("Checklists per period (fixed): ", sum(grid$effort)),
    paste0("Drawn by period: ", paste(sprintf("%d=%d", per$period, per$N), collapse = ", ")),
    paste0("Survey file:    ", out, " (MD5 ", unname(tools::md5sum(out)), ")"),
    paste0("Grid file:      ", grid_fp)
  ), log_fp)
  .catln("build_fixed_effort_survey: ", nrow(grid), " squares, ", sum(grid$effort),
         " checklists per period; written to ", out)
  invisible(list(survey = out, grid = grid_fp, log = log_fp, squares = nrow(grid),
                 per_period = sum(grid$effort), periods = periods))
}

#' Select presences from the fixed-effort survey
#'
#' The v0.3.0 occurrence step, in place of \code{\link{thin_occurrences2}()}.
#' Reads the species' full eBird copy written by
#' \code{\link{get_ebird_occurrences}()}, keys each record to its checklist
#' (group first), and keeps a record only if its checklist was drawn in the
#' project's fixed-effort survey for that period. Records outside the run
#' extent are dropped. A square counts once per period: one presence, at the
#' location of one detecting drawn checklist chosen at random with a fixed
#' seed, so every run of a species starts from the same presences. The
#' per-period files \code{_occs/tmp/of-YYYY.csv} are rewritten in the v0.2.0
#' form (species, longitude, latitude). The cap per period is applied after,
#' by \code{\link{limit_record_count}()}.
#'
#' @param alpha_code Four-letter species code.
#' @param project_dir Project directory.
#' @param seed Whole number. Seed for choosing each square's presence location.
#'   Default 20261124. The caller's random stream is restored afterward.
#'
#' @return Invisibly, a data frame of presences per period.
#' @export
select_fixed_effort_occurrences <- function(alpha_code, project_dir = NULL, seed = 20261124) {
  if (!is.character(alpha_code) || length(alpha_code) != 1L || !nzchar(alpha_code)) {
    stop("`alpha_code` must be a non-empty character scalar.", call. = FALSE)
  }
  alpha_code <- toupper(trimws(alpha_code))
  root <- rENM.core::rENM_project_dir(project_dir)
  s <- rENM.core::rENM_settings(root)
  periods <- rENM.core::rENM_periods(root)
  run_dir <- file.path(root, "runs", alpha_code)
  tmp_dir <- file.path(run_dir, "_occs", "tmp")
  log_fp  <- file.path(run_dir, "_log.txt")
  survey_fp <- .fe_survey_path(s, root)
  if (!file.exists(survey_fp)) {
    stop("Fixed-effort survey not found: ", survey_fp,
         "\nBuild it once per project with build_fixed_effort_survey().", call. = FALSE)
  }
  info <- rENM.core::get_species_info(alpha_code, project_dir = root)
  dataset <- trimws(as.character(info$EBD.RECORDS[[1L]]))
  full_csv <- file.path(run_dir, "_occs", paste0(dataset, ".csv"))
  if (!file.exists(full_csv)) stop("Full eBird copy not found: ", full_csv, "\nRun get_ebird_occurrences() first.", call. = FALSE)
  extent_fp <- file.path(run_dir, "_occs", "extent.txt")
  if (!file.exists(extent_fp)) stop("extent.txt not found: ", extent_fp, call. = FALSE)
  ext <- .fe_parse_extent(extent_fp)

  survey <- .fe_read(survey_fp, c(period = "period", key = "key", square = "square"))
  survey[, period := as.integer(period)]
  rec <- .fe_read(full_csv, c(sampling = "SAMPLING EVENT IDENTIFIER", group = "GROUP IDENTIFIER",
                              latitude = "LATITUDE", longitude = "LONGITUDE", date = "OBSERVATION DATE"))
  n_records <- nrow(rec)
  rec[, `:=`(longitude = suppressWarnings(as.numeric(longitude)),
             latitude  = suppressWarnings(as.numeric(latitude)),
             period    = .fe_period(suppressWarnings(as.integer(substr(date, 1L, 4L))), periods),
             key       = .fe_key(sampling, group))]
  rec <- rec[!is.na(period) & !is.na(longitude) & !is.na(latitude)]
  n_in_periods <- nrow(rec)
  rec <- merge(rec, survey, by = c("period", "key"))
  n_drawn <- nrow(rec)
  rec <- rec[longitude >= ext[["xmin"]] & longitude <= ext[["xmax"]] &
             latitude >= ext[["ymin"]] & latitude <= ext[["ymax"]]]
  n_inside <- nrow(rec)

  # One presence per square and period, chosen with a fixed seed.
  data.table::setorder(rec, period, square, key, longitude, latitude)
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(seed)
  # `date` is carried through the draw so that the observation date of each
  # selected record survives. It is written to a sidecar, never to of-<p>.csv:
  # create_ensemble_model() reads that file and calls sdmData(species ~ .),
  # which would take any extra column as a predictor and fit the models on the
  # date. Reviewer comment 5 on PONE-D-26-41021 asked for the seasonal
  # composition of the retained records, and no run made before this change can
  # answer it: of-<p>.csv holds coordinates only, and one coordinate can carry
  # hundreds of dates in a bin, so the date cannot be recovered afterwards.
  pres <- if (nrow(rec)) {
    rec[, .SD[sample.int(.N, 1L)], by = .(period, square),
        .SDcols = c("longitude", "latitude", "date")]
  } else {
    data.table::data.table(period = integer(0), square = character(0), longitude = numeric(0),
                           latitude = numeric(0), date = character(0))
  }

  .mkdir(tmp_dir)
  old_files <- list.files(tmp_dir, pattern = "^of-\\d+\\.csv$", full.names = TRUE)
  unlink(old_files)
  counts <- integer(0)
  for (p in periods) {
    d <- pres[period == p]
    if (!nrow(d)) stop(sprintf("No presences for %s in period %d after fixed-effort selection.", alpha_code, p), call. = FALSE)
    utils::write.csv(data.frame(species = alpha_code, longitude = d$longitude, latitude = d$latitude,
                                stringsAsFactors = FALSE),
                     file.path(tmp_dir, sprintf("of-%d.csv", p)), row.names = FALSE, quote = TRUE)
    # Sidecar. Named so that it does not match the "^of-\\d+[.]csv$" pattern
    # clip_occurrences() and limit_record_count() act on, and so is neither
    # clipped nor subsampled. tidy_occurrences() copies every CSV out of tmp/,
    # so it lands in _occs/ beside of-<p>.csv. It lists every record selected
    # here, before the record cap, so a retained record's date is recovered by
    # joining of-<p>.csv back to it on coordinates.
    utils::write.csv(data.frame(longitude = d$longitude, latitude = d$latitude,
                                date = d$date, stringsAsFactors = FALSE),
                     file.path(tmp_dir, sprintf("of-%d-dates.csv", p)),
                     row.names = FALSE, quote = TRUE)
    counts <- c(counts, nrow(d))
  }
  names(counts) <- periods
  low <- names(counts)[counts < s$low_record_flag]
  if (length(low)) {
    warning(sprintf("Fewer than %d presences after fixed-effort selection in period(s) %s.",
                    s$low_record_flag, paste(low, collapse = ", ")), call. = FALSE)
  }

  .append_log(log_fp, "Processing summary (select_fixed_effort_occurrences)", c(
    sprintf("Alpha code:          %s", alpha_code),
    sprintf("Survey:              %s (MD5 %s)", survey_fp, unname(tools::md5sum(survey_fp))),
    sprintf("Periods:             %s", paste(periods, collapse = ", ")),
    sprintf("Records read:        %d", n_records),
    sprintf("In the periods:      %d", n_in_periods),
    sprintf("On drawn checklists: %d", n_drawn),
    sprintf("Inside the extent:   %d", n_inside),
    sprintf("Location seed:       %s", seed),
    "Presences (one per square) by period:",
    sprintf("  - of-%s.csv: %d%s", names(counts), counts,
            ifelse(counts < s$low_record_flag, sprintf("  (below %d, flagged)", s$low_record_flag), "")),
    sprintf("Removed earlier per-period files: %d", length(old_files))
  ))
  invisible(data.frame(period = periods, presences = unname(counts)))
}
