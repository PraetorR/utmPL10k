# ---- Internal MGRS / UTM helpers ---------------------------------------------

.mgrs_col_sets <- c("ABCDEFGH", "JKLMNPQR", "STUVWXYZ")
.mgrs_row_letters <- "ABCDEFGHJKLMNPQRSTUV"

# Compute UTM zone number from longitude (standard 6-degree zones; 18 -> 34, 24 -> 35)
.utm_zone_from_lon <- function(lon) {
  z <- as.integer(floor((lon + 180) / 6) + 1L)
  z[lon == 180] <- 60L
  z
}

# Encode metric UTM (E, N) in a given zone to 4-char MGRS 10 km code (e.g. "BA99")
# Uses 1e-6 m tolerance to prevent floating-point drift on exact 10 km boundaries.
.mgrs_encode_10k <- function(e, n, zone) {
  eps <- 1e-6
  e_10km <- as.integer(floor((e + eps) / 1e4))
  n_10km <- as.integer(floor((n + eps) / 1e4))

  e_100k <- e_10km %/% 10L
  e_dig <- e_10km %% 10L
  n_100k <- n_10km %/% 10L
  n_dig <- n_10km %% 10L

  col_chars <- strsplit(.mgrs_col_sets[(zone - 1L) %% 3L + 1L], "", fixed = TRUE)[[1]]
  row_chars <- strsplit(.mgrs_row_letters, "", fixed = TRUE)[[1]]
  row_offset <- if (zone %% 2L == 0L) 5L else 0L

  col_letter <- ifelse(e_100k >= 1L & e_100k <= 8L, col_chars[e_100k], NA_character_)
  row_idx <- ((n_100k + row_offset) %% 20L) + 1L
  row_letter <- row_chars[row_idx]

  code4 <- ifelse(
    is.na(col_letter) | is.na(row_letter),
    NA_character_,
    paste0(col_letter, row_letter, e_dig, n_dig)
  )

  list(
    code4 = code4,
    e_min = e_10km * 1e4,
    n_min = n_10km * 1e4
  )
}

# Parse and validate Polish MGRS 10 km cell IDs (accepts "34UBA99", "34_BA99", "34 BA99")
.parse_cell_id <- function(cell_id) {
  n <- length(cell_id)
  zone <- rep(NA_integer_, n)
  col_letter <- rep(NA_character_, n)
  row_letter <- rep(NA_character_, n)
  e_dig <- rep(NA_integer_, n)
  n_dig <- rep(NA_integer_, n)
  e_min <- rep(NA_real_, n)
  n_min <- rep(NA_real_, n)
  code4 <- rep(NA_character_, n)
  normalized_id <- rep(NA_character_, n)
  valid <- rep(FALSE, n)
  issue <- rep(NA_character_, n)

  cleaned <- toupper(trimws(as.character(cell_id)))
  is_na <- is.na(cleaned) | !nzchar(cleaned)
  issue[is_na] <- "missing_id"

  pattern <- "^([0-9]{2})(?:U|_|\\s)?([A-Z])([A-Z])([0-9])([0-9])$"
  matches <- regexec(pattern, cleaned)
  parts <- regmatches(cleaned, matches)

  row_chars <- strsplit(.mgrs_row_letters, "", fixed = TRUE)[[1]]

  for (i in seq_len(n)) {
    if (is_na[i]) next
    p <- parts[[i]]
    if (length(p) != 6L) {
      issue[i] <- "invalid_syntax"
      next
    }

    z <- as.integer(p[2])
    cl <- p[3]
    rl <- p[4]
    ed <- as.integer(p[5])
    nd <- as.integer(p[6])

    if (!z %in% c(33L, 34L, 35L)) {
      issue[i] <- "unsupported_utm_zone"
      next
    }

    col_chars <- strsplit(.mgrs_col_sets[(z - 1L) %% 3L + 1L], "", fixed = TRUE)[[1]]
    col_pos <- match(cl, col_chars)
    if (is.na(col_pos)) {
      issue[i] <- "invalid_column_letter_for_zone"
      next
    }

    row_pos <- match(rl, row_chars)
    if (is.na(row_pos)) {
      issue[i] <- "invalid_row_letter"
      next
    }

    # Invert 20-letter row cycle within latitude band U (48N - 56N -> N in 5300..6290 km)
    row_offset <- if (z %% 2L == 0L) 5L else 0L
    cycle_pos <- ((row_pos - 1L) - row_offset) %% 20L

    if (!cycle_pos %in% c(0L:2L, 13L:19L)) {
      issue[i] <- "row_letter_outside_band_u"
      next
    }

    n_100k <- if (cycle_pos >= 13L) 40L + cycle_pos else 60L + cycle_pos

    zone[i] <- z
    col_letter[i] <- cl
    row_letter[i] <- rl
    e_dig[i] <- ed
    n_dig[i] <- nd
    e_min[i] <- col_pos * 1e5 + ed * 1e4
    n_min[i] <- n_100k * 1e5 + nd * 1e4
    code4[i] <- paste0(cl, rl, ed, nd)
    normalized_id[i] <- paste0(z, "U", code4[i])
    valid[i] <- TRUE
  }

  list(
    zone = zone,
    code4 = code4,
    normalized_id = normalized_id,
    e_min = e_min,
    n_min = n_min,
    valid = valid,
    issue = issue
  )
}

# Build a 10 x 10 km square polygon from SW corner (e_min, n_min)
.make_square_polygon <- function(e_min, n_min) {
  coords <- matrix(
    c(
      e_min,         n_min,
      e_min + 1e4,   n_min,
      e_min + 1e4,   n_min + 1e4,
      e_min,         n_min + 1e4,
      e_min,         n_min
    ),
    ncol = 2,
    byrow = TRUE
  )
  sf::st_polygon(list(coords))
}

# Load optional Poland boundary from sf object or local vector file
.resolve_boundary <- function(boundary) {
  if (is.null(boundary)) return(NULL)
  if (is.character(boundary) && length(boundary) == 1L) {
    if (!file.exists(boundary)) {
      stop("Boundary file not found: ", boundary, call. = FALSE)
    }
    boundary <- sf::st_read(boundary, quiet = TRUE)
  }
  if (!inherits(boundary, c("sf", "sfc"))) {
    stop("`boundary` must be an `sf`/`sfc` object or a path to a local vector file.", call. = FALSE)
  }
  sf::st_transform(sf::st_geometry(boundary), 2180)
}

# ---- Public API --------------------------------------------------------------

#' Assign WGS84 coordinates to Polish 10 x 10 km UTM/MGRS grid cells
#'
#' Transforms geographic coordinates from WGS84 (`EPSG:4326`) to the appropriate
#' UTM zone (`EPSG:32633`, `32634`, or `32635`), assigns each point to its exact
#' 10 x 10 km MGRS cell (latitude band U), and computes the metric and WGS84
#' coordinates of the full cell center.
#'
#' @param lon Numeric vector of longitudes in decimal degrees (WGS84, EPSG:4326).
#' @param lat Numeric vector of latitudes in decimal degrees (WGS84, EPSG:4326).
#' @param format Character string controlling `cell_id` formatting:
#'   `"mgrs"` (default, e.g., `"34UBA99"`) or `"underscore"` (e.g., `"34_BA99"`).
#' @param boundary Optional `sf`/`sfc` polygon of Poland (or path to a local
#'   GeoPackage/Shapefile) used to compute exact `in_poland` membership. When
#'   `NULL` (default), `in_poland` is returned as `NA`.
#' @param return_sf Logical. If `TRUE`, returns an `sf` object with full
#'   10 x 10 km cell polygons transformed to `target_crs`. Default is `FALSE`.
#' @param target_crs EPSG code or `crs` object for returned polygons when
#'   `return_sf = TRUE`. Defaults to `2180` (ETRS89 / Poland CS92).
#'
#' @return A `data.frame` (or `sf` object if `return_sf = TRUE`) containing:
#'   `lon`, `lat`, `utm_zone`, `cell_id`, `mgrs_4`, `centroid_e`, `centroid_n`,
#'   `centroid_lon`, `centroid_lat`, `in_poland`, and `issue`.
#' @export
#'
#' @examples
#' utm_cell(lon = 19.46, lat = 51.76)
#' utm_cell(lon = c(18.1596, 19.46), lat = c(50.4552, 51.76), format = "underscore")
utm_cell <- function(lon,
                     lat,
                     format = c("mgrs", "underscore"),
                     boundary = NULL,
                     return_sf = FALSE,
                     target_crs = 2180) {
  format <- match.arg(format)
  val <- utm_validate_coords(lon = lon, lat = lat)
  n <- nrow(val)

  res <- data.frame(
    lon = val$lon,
    lat = val$lat,
    utm_zone = rep(NA_integer_, n),
    cell_id = rep(NA_character_, n),
    mgrs_4 = rep(NA_character_, n),
    centroid_e = rep(NA_real_, n),
    centroid_n = rep(NA_real_, n),
    centroid_lon = rep(NA_real_, n),
    centroid_lat = rep(NA_real_, n),
    in_poland = rep(NA, n),
    issue = val$issue,
    stringsAsFactors = FALSE
  )

  if (n == 0L) {
    if (isTRUE(return_sf)) {
      return(sf::st_sf(res, geometry = sf::st_sfc(crs = target_crs)))
    }
    return(res)
  }

  ok <- val$in_band_u
  e_min_all <- rep(NA_real_, n)
  n_min_all <- rep(NA_real_, n)

  if (any(ok)) {
    zones <- .utm_zone_from_lon(val$lon[ok])
    res$utm_zone[ok] <- zones
    ok_idx <- which(ok)

    for (z in sort(unique(zones))) {
      idx <- ok_idx[zones == z]
      epsg <- 32600L + z

      pts_wgs <- sf::st_as_sf(
        data.frame(lon = val$lon[idx], lat = val$lat[idx]),
        coords = c("lon", "lat"),
        crs = 4326
      )
      xy <- sf::st_coordinates(sf::st_transform(pts_wgs, epsg))
      enc <- .mgrs_encode_10k(xy[, 1], xy[, 2], zone = z)

      e_min_all[idx] <- enc$e_min
      n_min_all[idx] <- enc$n_min
      res$mgrs_4[idx] <- enc$code4
      res$cell_id[idx] <- ifelse(
        is.na(enc$code4),
        NA_character_,
        if (format == "mgrs") paste0(z, "U", enc$code4) else paste0(z, "_", enc$code4)
      )

      ce <- enc$e_min + 5000
      cn <- enc$n_min + 5000
      res$centroid_e[idx] <- ce
      res$centroid_n[idx] <- cn

      ctr_utm <- sf::st_as_sf(
        data.frame(x = ce, y = cn),
        coords = c("x", "y"),
        crs = epsg
      )
      ctr_wgs <- sf::st_coordinates(sf::st_transform(ctr_utm, 4326))
      res$centroid_lon[idx] <- ctr_wgs[, 1]
      res$centroid_lat[idx] <- ctr_wgs[, 2]
    }
  }

  # Optional exact check against Poland boundary polygon
  bnd_2180 <- .resolve_boundary(boundary)
  if (!is.null(bnd_2180) && any(val$valid_coords)) {
    v_idx <- which(val$valid_coords)
    pts_2180 <- sf::st_as_sf(
      data.frame(lon = val$lon[v_idx], lat = val$lat[v_idx]),
      coords = c("lon", "lat"),
      crs = 4326
    )
    pts_2180 <- sf::st_transform(pts_2180, 2180)
    res$in_poland[v_idx] <- lengths(sf::st_intersects(pts_2180, bnd_2180)) > 0L
  }

  if (isTRUE(return_sf)) {
    geoms <- vector("list", n)
    empty_poly <- sf::st_polygon()
    for (i in seq_len(n)) geoms[[i]] <- empty_poly

    valid_cells <- !is.na(res$cell_id)
    if (any(valid_cells)) {
      v_idx <- which(valid_cells)
      for (z in sort(unique(res$utm_zone[v_idx]))) {
        idx <- v_idx[res$utm_zone[v_idx] == z]
        epsg <- 32600L + z
        polys_z <- sf::st_sfc(
          lapply(idx, function(k) .make_square_polygon(e_min_all[k], n_min_all[k])),
          crs = epsg
        )
        polys_t <- sf::st_transform(polys_z, target_crs)
        for (j in seq_along(idx)) {
          geoms[[idx[j]]] <- polys_t[[j]]
        }
      }
    }
    return(sf::st_sf(res, geometry = sf::st_sfc(geoms, crs = target_crs)))
  }

  res
}

#' Compute metric and WGS84 centroids for Polish 10 x 10 km UTM/MGRS cells
#'
#' Parses 10 x 10 km cell identifiers (accepting both `"34UBA99"` and
#' `"34_BA99"`), reconstructs exact cell boundaries in their native UTM zone,
#' computes the geometric cell center in meters, and transforms it to WGS84
#' (`EPSG:4326`).
#'
#' @param cell_id Character vector of 10 x 10 km cell identifiers.
#' @param return_sf Logical. If `TRUE`, returns an `sf` object with full
#'   10 x 10 km cell polygons transformed to `target_crs`. Default is `FALSE`.
#' @param target_crs EPSG code or `crs` object for returned polygons when
#'   `return_sf = TRUE`. Defaults to `2180` (ETRS89 / Poland CS92).
#'
#' @return A `data.frame` (or `sf` object if `return_sf = TRUE`) containing:
#'   `cell_id`, `normalized_id`, `utm_zone`, `e_min`, `e_max`, `n_min`, `n_max`,
#'   `centroid_e`, `centroid_n`, `centroid_lon`, `centroid_lat`, `valid`, and
#'   `issue`.
#' @export
#'
#' @examples
#' utm_centroid(c("34UBA99", "34_CC93"))
utm_centroid <- function(cell_id,
                         return_sf = FALSE,
                         target_crs = 2180) {
  if (!is.character(cell_id)) {
    cell_id <- as.character(cell_id)
  }

  parsed <- .parse_cell_id(cell_id)
  n <- length(cell_id)

  res <- data.frame(
    cell_id = cell_id,
    normalized_id = parsed$normalized_id,
    utm_zone = parsed$zone,
    e_min = parsed$e_min,
    e_max = parsed$e_min + 1e4,
    n_min = parsed$n_min,
    n_max = parsed$n_min + 1e4,
    centroid_e = parsed$e_min + 5000,
    centroid_n = parsed$n_min + 5000,
    centroid_lon = rep(NA_real_, n),
    centroid_lat = rep(NA_real_, n),
    valid = parsed$valid,
    issue = parsed$issue,
    stringsAsFactors = FALSE
  )

  if (n == 0L) {
    if (isTRUE(return_sf)) {
      return(sf::st_sf(res, geometry = sf::st_sfc(crs = target_crs)))
    }
    return(res)
  }

  if (any(parsed$valid)) {
    v_idx <- which(parsed$valid)
    for (z in sort(unique(parsed$zone[v_idx]))) {
      idx <- v_idx[parsed$zone[v_idx] == z]
      epsg <- 32600L + z
      ctr_utm <- sf::st_as_sf(
        data.frame(x = res$centroid_e[idx], y = res$centroid_n[idx]),
        coords = c("x", "y"),
        crs = epsg
      )
      ctr_wgs <- sf::st_coordinates(sf::st_transform(ctr_utm, 4326))
      res$centroid_lon[idx] <- ctr_wgs[, 1]
      res$centroid_lat[idx] <- ctr_wgs[, 2]
    }
  }

  if (isTRUE(return_sf)) {
    geoms <- vector("list", n)
    empty_poly <- sf::st_polygon()
    for (i in seq_len(n)) geoms[[i]] <- empty_poly

    if (any(parsed$valid)) {
      v_idx <- which(parsed$valid)
      for (z in sort(unique(parsed$zone[v_idx]))) {
        idx <- v_idx[parsed$zone[v_idx] == z]
        epsg <- 32600L + z
        polys_z <- sf::st_sfc(
          lapply(idx, function(k) .make_square_polygon(parsed$e_min[k], parsed$n_min[k])),
          crs = epsg
        )
        polys_t <- sf::st_transform(polys_z, target_crs)
        for (j in seq_along(idx)) {
          geoms[[idx[j]]] <- polys_t[[j]]
        }
      }
    }
    return(sf::st_sf(res, geometry = sf::st_sfc(geoms, crs = target_crs)))
  }

  res
}

