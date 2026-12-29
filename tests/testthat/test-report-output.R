test_that("the default report leaves the working directory untouched", {
  path <- withr::local_tempdir()
  withr::local_dir(path)
  x <- rbind(diag(3), -diag(3))
  model <- whiten_model(x, method = "ZCA", lambda = 0)
  report <- withVisible(report_whitening(model, data = x))
  expect_true(report$visible)
  expect_type(report$value, "character")
  expect_length(report$value, 1L)
  expect_match(report$value, "^# Whitening Report")
  expect_match(report$value, "diag_mean: 1")
  expect_length(list.files(all.files = TRUE, no.. = TRUE), 0L)

  # A previous report in the old default location must survive both calls.
  old_path <- "whitening-report.md"
  writeLines("keep this report", old_path)
  expect_match(report_whitening(model), "Diagnostics unavailable")
  tuned <- auto_tune_whitening(x, methods = "ZCA", lambda_grid = 0.5,
                               fold_id = rep(1:3, 2))
  expect_match(report_whitening(tuned), "## Tuning Summary")
  expect_identical(readLines(old_path), "keep this report")
  expect_identical(list.files(), old_path)
})

test_that("an explicit path writes the report and returns the path invisibly", {
  path <- file.path(withr::local_tempdir(), "subdir", "report.md")
  x <- rbind(diag(3), -diag(3))
  model <- whiten_model(x, method = "ZCA", lambda = 0)
  report <- withVisible(report_whitening(model, file = path))
  expect_false(report$visible)
  expect_identical(report$value, path)
  expect_identical(readLines(path)[1], "# Whitening Report")
  expect_true(any(grepl("Diagnostics unavailable", readLines(path))))
  report_whitening(model, data = x, file = path)
  expect_true(any(grepl("diag_mean: 1", readLines(path))))
  expect_false(any(grepl("Diagnostics unavailable", readLines(path))))
})

test_that("invalid output paths fail before creating files", {
  path <- withr::local_tempdir()
  model <- whiten_model(rbind(diag(2), -diag(2)), lambda = 0)
  for (bad in list("", "   ", NA_character_, FALSE, character(), path,
                   file.path(path, c("a.md", "b.md")))) {
    expect_error(report_whitening(model, file = bad), "file path")
  }
  expect_length(list.files(path, all.files = TRUE, no.. = TRUE), 0L)
})
