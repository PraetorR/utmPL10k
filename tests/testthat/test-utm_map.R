test_that("utm_prepare_background and utm_map_csv validate inputs and render maps", {
  skip_if_not_installed("terra")
  skip_if_not_installed("ggplot2")

  # Missing files produce clear errors
  expect_error(utm_prepare_background("nonexistent_raster.tif"), "not found")
  expect_error(utm_map_csv("nonexistent_points.csv"), "not found")

  # Create a small synthetic single-band elevation GeoTIFF in EPSG:2180
  tmp_tif <- tempfile(fileext = ".tif")
  tmp_csv <- tempfile(fileext = ".csv")
  tmp_png <- tempfile(fileext = ".png")
  on.exit(unlink(c(tmp_tif, tmp_csv, tmp_png)), add = TRUE)

  r <- terra::rast(
    nrows = 20, ncols = 20,
    xmin = 450000, xmax = 550000,
    ymin = 450000, ymax = 550000,
    crs = "EPSG:2180"
  )
  terra::values(r) <- seq_len(terra::ncell(r)) * 5
  terra::writeRaster(r, tmp_tif, overwrite = TRUE)
  orig_mtime <- file.mtime(tmp_tif)

  bg <- utm_prepare_background(tmp_tif, target_crs = 2180)
  expect_s3_class(bg, "utm_background")
  expect_equal(bg$mode, "elevation")
  expect_equal(file.mtime(tmp_tif), orig_mtime)

  # CRS mismatch check
  expect_error(utm_prepare_background(tmp_tif, target_crs = 4326), "does not match target CRS")

  # CSV with valid and invalid rows
  readr::write_csv(
    data.frame(
      species = c("Syntrichia ruralis", "Bryum capillare", "Invalid"),
      longitude = c(19.46, 19.52, NA),
      latitude = c(51.76, 51.80, 51.70),
      stringsAsFactors = FALSE
    ),
    tmp_csv
  )

  # Map without raster background
  m_no_bg <- utm_map_csv(tmp_csv, background = NULL, scale_bar = FALSE)
  expect_s3_class(m_no_bg$plot, "ggplot")
  expect_equal(m_no_bg$report$plotted_rows, 2L)

  # Map with elevation background + PNG export
  m_with_bg <- utm_map_csv(
    file = tmp_csv,
    background = bg,
    type = "points",
    scale_bar = FALSE,
    output = tmp_png,
    width_cm = 12,
    height_cm = 12,
    dpi = 150
  )
  expect_s3_class(m_with_bg$plot, "ggplot")
  expect_true(file.exists(tmp_png))
  expect_gt(file.info(tmp_png)$size, 0)
})
