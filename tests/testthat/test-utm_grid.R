test_that("utm_grid builds full and clipped cells across zone boundary 18E and exports GeoPackage", {
  # Synthetic polygon straddling the 18E meridian (zones 33N and 34N)
  poly_wgs <- sf::st_sfc(
    sf::st_polygon(list(rbind(
      c(17.7, 51.4),
      c(18.3, 51.4),
      c(18.3, 51.8),
      c(17.7, 51.8),
      c(17.7, 51.4)
    ))),
    crs = 4326
  )

  g_full <- utm_grid(poly_wgs, clip = FALSE, target_crs = 2180)
  g_clip <- utm_grid(poly_wgs, clip = TRUE, target_crs = 2180)

  expect_s3_class(g_full, "sf")
  expect_equal(sf::st_crs(g_full)$epsg, 2180L)
  expect_true(all(c(33L, 34L) %in% g_full$utm_zone))
  expect_false(any(g_full$clipped))
  expect_true(all(g_clip$clipped))

  # Full-cell centroids must remain identical after visual clipping
  common_ids <- intersect(g_full$cell_id, g_clip$cell_id)
  expect_gt(length(common_ids), 0L)
  idx_f <- match(common_ids, g_full$cell_id)
  idx_c <- match(common_ids, g_clip$cell_id)
  expect_equal(g_full$centroid_e[idx_f], g_clip$centroid_e[idx_c])
  expect_equal(g_full$centroid_n[idx_f], g_clip$centroid_n[idx_c])

  # GeoPackage export test
  tmp_gpkg <- tempfile(fileext = ".gpkg")
  on.exit(unlink(tmp_gpkg), add = TRUE)
  utm_grid(poly_wgs, output = tmp_gpkg)
  expect_true(file.exists(tmp_gpkg))
  reloaded <- sf::st_read(tmp_gpkg, quiet = TRUE)
  expect_equal(nrow(reloaded), nrow(g_full))
})
