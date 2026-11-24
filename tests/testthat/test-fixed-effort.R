# Made-up checklists in a small project: periods 2000-2020 (v0.3.0 defaults).
# Squares are 0.01 degrees. Square A (lon -100.000) has 2 checklists in 2000-04 and 3 in each later period;
# square B (-100.050) has 1 in 2000-04 but 0 in 2010-14 (not in the grid); square C (-100.100) has none in 2000-04.

make_pool <- function() {
  rows <- list()
  add <- function(sq_lon, year, n, prefix) {
    for (i in seq_len(n)) rows[[length(rows) + 1L]] <<- data.frame(
      key = sprintf("%s%d_%d", prefix, year, i), longitude = sq_lon + 0.001 * i, latitude = 35.000,
      date = sprintf("%d-05-%02d", year, i), complete = "1", period = year)
  }
  for (y in c(2000, 2005, 2010, 2015, 2020)) add(-100.000, y, if (y == 2000) 2 else 3, "A")
  for (y in c(2000, 2005, 2015, 2020)) add(-100.050, y, 2, "B")
  for (y in c(2005, 2010, 2015, 2020)) add(-100.100, y, 2, "C")
  do.call(rbind, rows)
}

make_project <- function(seed_survey = 20261124) {
  d <- tempfile("proj_"); dir.create(file.path(d, "data"), recursive = TRUE)
  write.csv(data.frame(COMMON.NAME = "Test bird", SCIENTIFIC.NAME = "Testus", ALPHA.CODE = "TEST",
                       EBD.RECORDS = "ebd_TEST", GAP.RANGE = "none", COMMENT = ""),
            file.path(d, "data", "_species.csv"), row.names = FALSE)
  pool_fp <- file.path(d, "pool.tsv")
  data.table::fwrite(make_pool(), pool_fp, sep = "\t")
  build_fixed_effort_survey(pool_fp, project_dir = d, seed = seed_survey)
  d
}

survey_of <- function(d) data.table::fread(file.path(d, "data", "effort", "fixed-effort-survey.csv"),
                                           colClasses = "character")

test_that("the grid keeps only squares with first-period checklists and at least as many later", {
  d <- make_project()
  g <- data.table::fread(file.path(d, "data", "effort", "fixed-effort-survey-grid.csv"), colClasses = "character")
  expect_equal(nrow(g), 1L)
  expect_equal(g$square, "-10000_3500")
  expect_equal(as.integer(g$effort), 2L)
})

test_that("each period draws exactly the first-period count, reproducibly, and differently for other seeds", {
  d1 <- make_project(); s1 <- survey_of(d1)
  expect_equal(as.integer(table(s1$period)), rep(2L, 5))
  expect_true(all(startsWith(s1$key, "A")))
  d2 <- make_project(); s2 <- survey_of(d2)
  expect_identical(s1$key, s2$key)
  keys_by_seed <- vapply(1:20, function(k) paste(survey_of(make_project(k))$key, collapse = ","), "")
  expect_gt(length(unique(keys_by_seed)), 1L)
})

test_that("a record counts only if its own checklist was drawn; one presence per square; v0.2.0 columns", {
  d <- make_project(); s <- survey_of(d)
  run <- file.path(d, "runs", "TEST", "_occs"); dir.create(file.path(run, "tmp"), recursive = TRUE)
  writeLines(c("# extent.txt", "Upper-left:  (-101.000000, 36.000000)", "Lower-right: (-99.000000, 34.000000)"),
             file.path(run, "extent.txt"))
  pool <- make_pool()
  drawn <- s$key
  # The species was reported on every checklist in 2005 (drawn or not), on one undrawn checklist in 2010,
  # and on both drawn 2015 checklists; in 2020 on one drawn checklist shared by a group of two observers.
  undrawn10 <- setdiff(pool$key[pool$period == 2010 & startsWith(pool$key, "A")], drawn)[1]
  drawn20 <- drawn[s$period == "2020"][1]
  recs <- rbind(
    data.frame(key = pool$key[pool$period == 2005], group = ""),
    data.frame(key = c("A2000_1", "A2000_2"), group = ""),
    data.frame(key = c(drawn[s$period == "2010"][1], undrawn10), group = ""),
    data.frame(key = drawn[s$period == "2015"], group = ""),
    data.frame(key = c("S1", "S2"), group = drawn20))
  m <- match(ifelse(nzchar(recs$group), recs$group, recs$key), pool$key)
  full <- data.frame(`SAMPLING EVENT IDENTIFIER` = recs$key, `GROUP IDENTIFIER` = recs$group,
                     LATITUDE = pool$latitude[m], LONGITUDE = pool$longitude[m], `OBSERVATION DATE` = pool$date[m],
                     check.names = FALSE)
  write.csv(full, file.path(run, "ebd_TEST.csv"), row.names = FALSE)
  writeLines("old", file.path(run, "tmp", "of-1980.csv"))
  expect_warning(res <- select_fixed_effort_occurrences("TEST", project_dir = d), "Fewer than 150")
  expect_equal(res$presences, c(1L, 1L, 1L, 1L, 1L))   # square A once per period; B and C are not in the grid
  expect_false(file.exists(file.path(run, "tmp", "of-1980.csv")))
  o <- read.csv(file.path(run, "tmp", "of-2010.csv"))
  expect_equal(names(o), c("species", "longitude", "latitude"))
  kept10 <- pool[pool$key == drawn[s$period == "2010"][1], ]
  expect_equal(o$longitude, kept10$longitude)            # the drawn checklist, not the undrawn one
  # Records outside the extent are dropped
  writeLines(c("Upper-left:  (-99.500000, 36.000000)", "Lower-right: (-99.000000, 34.000000)"), file.path(run, "extent.txt"))
  expect_error(select_fixed_effort_occurrences("TEST", project_dir = d), "No presences")
})

test_that("a blank group identifier written by write.csv as NA still keys on the checklist's own ID", {
  # get_ebird_occurrences() writes the full copy with utils::write.csv(), which writes a missing group ID as NA.
  expect_equal(rENM.data:::.fe_key(c("S1", "S2", "S3", "S4"), c(NA, "NA", "", "G9")), c("S1", "S2", "S3", "G9"))
  d <- make_project(); s <- survey_of(d)
  run <- file.path(d, "runs", "TEST", "_occs"); dir.create(file.path(run, "tmp"), recursive = TRUE)
  writeLines(c("Upper-left:  (-101.000000, 36.000000)", "Lower-right: (-99.000000, 34.000000)"), file.path(run, "extent.txt"))
  pool <- make_pool(); k <- s$key; m <- match(k, pool$key)
  full <- data.frame(`SAMPLING EVENT IDENTIFIER` = k, `GROUP IDENTIFIER` = NA_character_,
                     LATITUDE = pool$latitude[m], LONGITUDE = pool$longitude[m], `OBSERVATION DATE` = pool$date[m],
                     check.names = FALSE)
  write.csv(full, file.path(run, "ebd_TEST.csv"), row.names = FALSE)
  expect_true(any(grepl(",NA,", readLines(file.path(run, "ebd_TEST.csv")), fixed = TRUE)))
  expect_warning(res <- select_fixed_effort_occurrences("TEST", project_dir = d), "Fewer than 150")
  expect_equal(res$presences, c(1L, 1L, 1L, 1L, 1L))
})

test_that("selection leaves the caller's random stream unchanged", {
  d <- make_project()
  set.seed(5); a <- runif(1); set.seed(5)
  suppressMessages(build_fixed_effort_survey(file.path(d, "pool.tsv"), project_dir = d))
  expect_equal(runif(1), a)
})
