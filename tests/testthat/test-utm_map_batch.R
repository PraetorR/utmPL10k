test_that("utm_map_species and utm_map_batch generate maps, reports, and survive errors", {
  skip_if_not_installed("terra")
  skip_if_not_installed("ggplot2")

  tmp_tif <- tempfile(fileext = ".tif")
  tmp_csv <- tempfile(fileext = ".csv")
  out_sp_dir <- tempfile("sp_maps_")
  in_batch_dir <- tempfile("map_in_")
  out_batch_dir <- tempfile("map_out_")
  dir.create(in_batch_dir)
  on.exit(unlink(c(tmp_tif, tmp_csv, out_sp_dir, in_batch_dir, out_batch_dir), recursive = TRUE), add = TRUE)

  r <- terra::rast(
    nrows = 15, ncols = 15,
    xmin = 450000, xmax = 550000,
    ymin = 450000, ymax = 550000,
    crs = "EPSG:2180"
  )
  terra::values(r) <- seq_len(terra::ncell(r)) * 10
  terra::writeRaster(r, tmp_tif, overwrite = TRUE)

  df <- data.frame(
    species = c("Syntrichia ruralis", "Syntrichia ruralis", "Bryum capillare", "MissingCoordsSp"),
    longitude = c(19.46, 19.48, 19.52, NA),
    latitude = c(51.76, 51.77, 51.80, 51.70),
    stringsAsFactors = FALSE
  )
  readr::write_csv(df, tmp_csv)

  res_sp <- utm_map_species(
    file = tmp_csv,
    species_col = "species",
    background = tmp_tif,
    extent_mode = "common",
    scale_bar = FALSE,
    output_dir = out_sp_dir,
    width_cm = 10,
    height_cm = 10,
    dpi = 120
  )

  expect_equal(nrow(res_sp$summary), 3L)
  expect_equal(res_sp$summary$status, c("ok", "ok", "error"))
  expect_true(file.exists(file.path(out_sp_dir, "Syntrichia_ruralis.png")))
  expect_true(file.exists(file.path(out_sp_dir, "utm_map_species_report.csv")))

  # Batch mapping across multiple CSV files (one valid, one missing lon/lat)
  readr::write_csv(df[1:3, ], file.path(in_batch_dir, "mosses_a.csv"))
  readr::write_csv(data.frame(species = "Broken", x_bad = 1), file.path(in_batch_dir, "broken_b.csv"))

  batch_log <- utm_map_batch(
    input_dir = in_batch_dir,
    output_dir = out_batch_dir,
    background = tmp_tif,
    by_species = FALSE,
    scale_bar = FALSE,
    width_cm = 10,
    height_cm = 10,
    dpi = 120
  )

  expect_equal(nrow(batch_log), 2L)
  expect_equal(batch_log$status[batch_log$file == "mosses_a.csv"], "ok")
  expect_equal(batch_log$status[batch_log$file == "broken_b.csv"], "error")
  expect_true(file.exists(file.path(out_batch_dir, "mosses_a.png")))
  expect_true(file.exists(file.path(out_batch_dir, "utm_map_batch_log.csv")))
})
