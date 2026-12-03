# ---- Internal grid helpers ---------------------------------------------------

# Create a WGS84 meridian strip polygon for a given UTM zone (48N - 56N)
.zone_strip_wgs84 <- function(zone) {
  lon_min <- (zone - 1L) * 6 - 180
  lon_max <- lon_min + 6
  lats <- seq(48, 56, by = 0.25)
  coords <- rbind(
    cbind(lon_min, lats),
    cbind(lon_max, rev(lats)),
    c(lon_min, 48)
  )
  sf::st_sfc(sf::st_polygon(list(coords)), crs = 4326)
}

# ---- Public Grid API ---------------------------------------------------------

#' Generate a 10 x 10 km UTM/MGRS grid covering a given boundary in Poland
#'
#' Builds regular 10 x 10 km cells in their native UTM zones (`33N`, `34N`,
#' `35N`), assigns MGRS identifiers and full-cell centroids, transforms
#' geometries to `target_crs` (default `EPSG:2180`), and optionally exports the
#' result to a GeoPackage file.
#'
#' Cell identifiers (`cell_id`, `mgrs_4`, `grid_100k`) and centroid coordinates
#' (`centroid_e`, `centroid_n`, `centroid_lon`, `centroid_lat`) are always
#' computed from the **full, unclipped** 10 x 10 km cell. Setting `clip = TRUE`
#' clips only the output polygon geometry to the zone meridians (18E / 24E) and
#' `boundary` for clean cartographic visualization.
#'
#' @param boundary An `sf`/`sfc` polygon (e.g., Poland or a region) or a path to
#'   a local vector file (`.gpkg`, `.shp`, `.geojson`). No internet download is
#'   performed.
#' @param format Cell ID format: `"mgrs"` (default, e.g., `"34UBA99"`) or
#'   `"underscore"` (e.g., `"34_BA99"`).
#' @param clip Logical. If `FALSE` (default), returns full 10 x 10 km squares
#'   intersecting `boundary`. If `TRUE`, clips polygon geometries to `boundary`
#'   and UTM zone meridians (18E, 24E) while preserving full-cell IDs and
#'   centroids.
#' @param target_crs EPSG code or `crs` object for the output `sf` layer.
#'   Defaults to `2180` (ETRS89 / Poland CS92).
#' @param output Optional file path to export the grid (e.g., `"grid.gpkg"`).
#' @param overwrite Logical. Allow overwriting an existing `output` file?
#'   Default is `FALSE`.
#'
#' @return An `sf` object with columns: `cell_id`, `mgrs_4`, `grid_100k`,
#'   `utm_zone`, `centroid_e`, `centroid_n`, `centroid_lon`, `centroid_lat`,
#'   `clipped`, and `geometry`.
#' @export
utm_grid <- function(boundary,
                     format = c("mgrs", "underscore"),
                     clip = FALSE,
                     target_crs = 2180,
                     output = NULL,
                     overwrite = FALSE) {
  format <- match.arg(format)

  if (missing(boundary) || is.null(boundary)) {
    stop("`boundary` must be provided as an `sf`/`sfc` object or local file path.", call. = FALSE)
  }

  if (!is.null(output)) {
    if (file.exists(output) && !isTRUE(overwrite)) {
      stop("Output file already exists: ", output, ". Set `overwrite = TRUE` to replace it.", call. = FALSE)
    }
    out_dir <- dirname(output)
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
  }

  bnd_2180 <- .resolve_boundary(boundary)
  bnd_wgs <- sf::st_make_valid(sf::st_transform(sf::st_union(bnd_2180), 4326))

  # Disable s2 temporarily for planar meridian strip intersections
  old_s2 <- sf::sf_use_s2()
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  suppressMessages(sf::sf_use_s2(FALSE))

  zone_layers <- list()

  for (z in c(33L, 34L, 35L)) {
    epsg <- 32600L + z
    strip <- .zone_strip_wgs84(z)

    part_wgs <- suppressWarnings(sf::st_intersection(bnd_wgs, strip))
    if (length(part_wgs) == 0L || all(sf::st_is_empty(part_wgs))) next

    part_utm <- sf::st_union(sf::st_transform(part_wgs, epsg))
    bb <- as.numeric(sf::st_bbox(part_utm))
    xmin <- floor(bb[1] / 1e4) * 1e4
    ymin <- floor(bb[2] / 1e4) * 1e4
    xmax <- ceiling(bb[3] / 1e4) * 1e4
    ymax <- ceiling(bb[4] / 1e4) * 1e4

    grid_sfc <- sf::st_make_grid(
      sf::st_as_sfc(
        sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax), crs = sf::st_crs(epsg))
      ),
      cellsize = 1e4
    )

    # Keep only cells that actually intersect the boundary inside this zone
    hit <- lengths(sf::st_intersects(grid_sfc, part_utm)) > 0L
    grid_sfc <- grid_sfc[hit]
    if (length(grid_sfc) == 0L) next

    # Compute exact full-cell centroids and MGRS codes BEFORE any clipping
    ctrs_xy <- sf::st_coordinates(suppressWarnings(sf::st_centroid(grid_sfc)))
    e_min <- floor(ctrs_xy[, 1] / 1e4) * 1e4
    n_min <- floor(ctrs_xy[, 2] / 1e4) * 1e4
    enc <- .mgrs_encode_10k(e_min, n_min, zone = z)

    ce <- e_min + 5000
    cn <- n_min + 5000
    ctr_wgs <- sf::st_coordinates(
      sf::st_transform(
        sf::st_as_sf(data.frame(x = ce, y = cn), coords = c("x", "y"), crs = epsg),
        4326
      )
    )

    cell_id <- if (format == "mgrs") {
      paste0(z, "U", enc$code4)
    } else {
      paste0(z, "_", enc$code4)
    }

    grid_sf <- sf::st_sf(
      cell_id = cell_id,
      mgrs_4 = enc$code4,
      grid_100k = paste0(z, "U", substr(enc$code4, 1L, 2L)),
      utm_zone = rep(z, length(grid_sfc)),
      centroid_e = ce,
      centroid_n = cn,
      centroid_lon = ctr_wgs[, 1],
      centroid_lat = ctr_wgs[, 2],
      clipped = rep(isTRUE(clip), length(grid_sfc)),
      geometry = grid_sfc
    )

    if (isTRUE(clip)) {
      grid_sf <- suppressWarnings(sf::st_intersection(grid_sf, part_utm))
      valid_types <- sf::st_geometry_type(grid_sf) %in%
        c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION")
      grid_sf <- grid_sf[valid_types, ]
      if (nrow(grid_sf) == 0L) next
      grid_sf <- suppressWarnings(sf::st_collection_extract(grid_sf, "POLYGON"))
      grid_sf <- sf::st_cast(grid_sf, "MULTIPOLYGON", warn = FALSE)
    }

    zone_layers[[length(zone_layers) + 1L]] <- sf::st_transform(grid_sf, target_crs)
  }

  if (length(zone_layers) == 0L) {
    stop("`boundary` does not intersect Polish UTM zones (33N, 34N, 35N; 48N-56N).", call. = FALSE)
  }

  out_sf <- do.call(rbind, zone_layers)
  rownames(out_sf) <- NULL

  if (!is.null(output)) {
    sf::st_write(out_sf, output, delete_dsn = isTRUE(overwrite), quiet = TRUE)
  }

  out_sf
}

#' Generate a 100x100 km UTM grid aggregated from 10x10 km cells
#'
#' @param grid_10k Optional `sf` object returned by [utm_grid()]. If `NULL`, it is
#'   generated automatically from `boundary`.
#' @param boundary Boundary `sf` polygon used when `grid_10k` is `NULL` or `clip = TRUE`.
#'   Defaults to [utm_read_boundary()].
#' @param clip Logical; whether to clip the 100x100 km grid to `boundary`.
#' @param target_crs Target coordinate reference system (default `2180`).
#'
#' @return An `sf` object with dissolved 100x100 km UTM squares.
#' @export
utm_grid_100k <- function(grid_10k = NULL,
                          boundary = utm_read_boundary(target_crs = target_crs),
                          clip = TRUE,
                          target_crs = 2180) {
  if (is.null(grid_10k)) {
    grid_10k <- utm_grid(boundary = boundary, clip = clip, target_crs = target_crs)
  } else if (!is.null(target_crs)) {
    grid_10k <- sf::st_transform(grid_10k, target_crs)
  }

  grp <- if ("utm_zone" %in% names(grid_10k)) {
    paste0(grid_10k$utm_zone, "_", grid_10k$grid_100k)
  } else {
    as.character(grid_10k$grid_100k)
  }

  parts <- split(sf::st_geometry(grid_10k), grp)
  geoms <- do.call(
    c,
    lapply(parts, function(g) sf::st_make_valid(sf::st_union(g)))
  )

  first_idx <- match(names(parts), grp)
  out <- sf::st_sf(
    grid_100k = grid_10k$grid_100k[first_idx],
    utm_zone  = if ("utm_zone" %in% names(grid_10k)) grid_10k$utm_zone[first_idx] else NA_character_,
    geometry  = geoms
  )

  if (isTRUE(clip) && !is.null(boundary)) {
    bnd_u <- sf::st_union(sf::st_make_valid(sf::st_transform(boundary, sf::st_crs(out))))
    out <- suppressWarnings(sf::st_intersection(out, bnd_u))
  }

  out
}
