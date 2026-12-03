test_that("Known reference points in Poland map to exact MGRS 10x10 km cells", {
  gsa <- utm_cell(18.1596, 50.4552)
  expect_equal(gsa$utm_zone, 34L)
  expect_equal(gsa$cell_id, "34UBA99")
  expect_equal(gsa$mgrs_4, "BA99")

  gsa_u <- utm_cell(18.1596, 50.4552, format = "underscore")
  expect_equal(gsa_u$cell_id, "34_BA99")

  pts <- utm_cell(
    lon = c(14.5528, 19.4600, 24.1450),
    lat = c(53.4285, 51.7600, 50.8680)
  )
  expect_equal(pts$utm_zone, c(33L, 34L, 35L))
  expect_false(anyNA(pts$cell_id))
})

test_that("Round-trip point -> cell -> centroid -> cell is invariant and point lies inside cell", {
  lons <- c(14.5528, 18.1596, 19.4600, 21.0122, 24.1450)
  lats <- c(53.4285, 50.4552, 51.7600, 52.2297, 50.8680)

  cells <- utm_cell(lons, lats, return_sf = TRUE, target_crs = 2180)
  ctrs <- utm_centroid(cells$cell_id)
  reassigned <- utm_cell(ctrs$centroid_lon, ctrs$centroid_lat)

  expect_equal(reassigned$cell_id, cells$cell_id)

  pts_2180 <- sf::st_as_sf(
    data.frame(lon = lons, lat = lats),
    coords = c("lon", "lat"),
    crs = 4326
  )
  pts_2180 <- sf::st_transform(pts_2180, 2180)
  inside <- mapply(
    function(i) length(sf::st_intersects(pts_2180[i, ], cells[i, ])[[1]]) > 0L,
    seq_along(lons)
  )
  expect_true(all(inside))
})

test_that("UTM zone boundaries (18E and 24E) are deterministic", {
  res <- utm_cell(lon = c(17.9999, 18.0, 23.9999, 24.0), lat = rep(51.5, 4))
  expect_equal(res$utm_zone, c(33L, 34L, 34L, 35L))
})

test_that("Exact 10 km grid line points assign consistently to [min, max) cell", {
  pt_utm <- sf::st_sfc(sf::st_point(c(400000, 5730000)), crs = 32634)
  xy_wgs <- sf::st_coordinates(sf::st_transform(pt_utm, 4326))

  res <- utm_cell(xy_wgs[1, 1], xy_wgs[1, 2])
  expect_equal(res$centroid_e, 405000)
  expect_equal(res$centroid_n, 5735000)
})

test_that("utm_centroid accepts both MGRS and underscore/space formats", {
  res <- utm_centroid(c("34UBA99", "34_BA99", "34 BA99", "34uba99"))
  expect_true(all(res$valid))
  expect_equal(res$normalized_id, rep("34UBA99", 4))
  expect_equal(res$centroid_e, rep(295000, 4))
  expect_equal(res$centroid_n, rep(5595000, 4))
})

test_that("Invalid coordinates and malformed cell IDs are handled safely without crashing", {
  bad_pts <- utm_cell(
    lon = c(19.46, NA, NaN, Inf, 200, 10.0),
    lat = c(51.76, 51.0, 51.0, 51.0, 51.0, 40.0)
  )
  expect_equal(nrow(bad_pts), 6L)
  expect_false(is.na(bad_pts$cell_id[1]))
  expect_true(all(is.na(bad_pts$cell_id[2:6])))
  expect_equal(
    bad_pts$issue,
    c(NA, "missing_value", "missing_value", "non_finite_value",
      "longitude_out_of_range", "outside_poland_mgrs_domain")
  )

  bad_ids <- utm_centroid(c("34UBA99", "99UBA99", "34UZZ99", "34UBM99", "BAD", NA))
  expect_equal(bad_ids$valid, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(
    bad_ids$issue,
    c(NA, "unsupported_utm_zone", "invalid_column_letter_for_zone",
      "row_letter_outside_band_u", "invalid_syntax", "missing_id")
  )
})
