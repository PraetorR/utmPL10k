test_that("utm_from_csv preserves columns, order, reports issues, and exports CSV", {
  tmp_in <- tempfile(fileext = ".csv")
  tmp_out <- tempfile(fileext = ".csv")
  on.exit(unlink(c(tmp_in, tmp_out)), add = TRUE)

  df_in <- data.frame(
    species = c("Syntrichia ruralis", "Bryum capillare", "Bad record"),
    longitude = c(19.46, 18.61, NA),
    latitude = c(51.76, 54.35, 51.0),
    locality = c("Stanowisko A", "Stanowisko B", "Brak danych"),
    stringsAsFactors = FALSE
  )
  readr::write_csv(df_in, tmp_in)

  res <- utm_from_csv(tmp_in, lon = "longitude", lat = "latitude", output = tmp_out)

  expect_true(file.exists(tmp_out))
  expect_equal(nrow(res$data), 3L)
  expect_equal(res$data$species, df_in$species)
  expect_equal(res$data$locality, df_in$locality)
  expect_equal(res$report$total_rows, 3L)
  expect_equal(res$report$valid_rows, 2L)
  expect_equal(res$report$invalid_rows, 1L)
  expect_equal(res$data$utm_issue[3], "missing_value")

  # Prevent overwriting input file
  expect_error(utm_from_csv(tmp_in, output = tmp_in), "cannot be the same file")
})

test_that("utm_centroids_csv decodes IDs, preserves order, and reports invalid IDs", {
  tmp_in <- tempfile(fileext = ".csv")
  tmp_out <- tempfile(fileext = ".csv")
  on.exit(unlink(c(tmp_in, tmp_out)), add = TRUE)

  df_in <- data.frame(
    id = 1:3,
    cell_id = c("34UBA99", "34_BA99", "INVALID"),
    stringsAsFactors = FALSE
  )
  readr::write_csv(df_in, tmp_in)

  res <- utm_centroids_csv(tmp_in, cell_id = "cell_id", output = tmp_out)

  expect_true(file.exists(tmp_out))
  expect_equal(res$data$id, 1:3)
  expect_equal(res$report$valid_rows, 2L)
  expect_equal(res$report$invalid_rows, 1L)
  expect_equal(res$data$utm_valid, c(TRUE, TRUE, FALSE))
})

test_that("utm_batch processes multiple files and survives single-file errors", {
  in_dir <- tempfile("batch_in_")
  out_dir <- tempfile("batch_out_")
  dir.create(in_dir)
  on.exit(unlink(c(in_dir, out_dir), recursive = TRUE), add = TRUE)

  readr::write_csv(
    data.frame(species = "Sp A", longitude = 19.46, latitude = 51.76),
    file.path(in_dir, "good.csv")
  )
  readr::write_csv(
    data.frame(species = "Sp B", wrong_col = 19.46),
    file.path(in_dir, "broken.csv")
  )

  log_df <- utm_batch(in_dir, out_dir, mode = "coords")

  expect_equal(nrow(log_df), 2L)
  expect_equal(log_df$status[log_df$file == "good.csv"], "ok")
  expect_equal(log_df$status[log_df$file == "broken.csv"], "error")
  expect_true(file.exists(file.path(out_dir, "good_utm.csv")))
  expect_true(file.exists(file.path(out_dir, "utm_batch_log.csv")))
})
