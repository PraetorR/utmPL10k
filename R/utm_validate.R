#' Validate WGS84 coordinates for UTM/MGRS conversion
#'
#' Checks numeric vectors of longitude (`lon`) and latitude (`lat`) for missing,
#' non-finite, or out-of-range values, and verifies whether points fall within
#' latitude band U (48 to 56 degrees N) covering Poland.
#'
#' @param lon Numeric vector of longitudes in decimal degrees (WGS84, EPSG:4326).
#' @param lat Numeric vector of latitudes in decimal degrees (WGS84, EPSG:4326).
#'
#' @return A `data.frame` with one row per input point and logical/character
#'   diagnostic columns: `lon`, `lat`, `valid_coords`, `in_band_u`, `issue`.
#' @export
#'
#' @examples
#' utm_validate_coords(lon = c(19.46, NA, 200), lat = c(51.76, 52.0, 51.0))
utm_validate_coords <- function(lon, lat) {
  if (!is.numeric(lon) || !is.numeric(lat)) {
    stop("`lon` and `lat` must be numeric vectors.", call. = FALSE)
  }
  if (length(lon) != length(lat)) {
    stop("`lon` and `lat` must have the same length.", call. = FALSE)
  }

  n <- length(lon)
  if (n == 0L) {
    return(data.frame(
      lon = numeric(0),
      lat = numeric(0),
      valid_coords = logical(0),
      in_band_u = logical(0),
      issue = character(0),
      stringsAsFactors = FALSE
    ))
  }

  is_missing <- is.na(lon) | is.na(lat)
  is_nonfinite <- !is_missing & (!is.finite(lon) | !is.finite(lat))
  bad_lon <- !is_missing & !is_nonfinite & (lon < -180 | lon > 180)
  bad_lat <- !is_missing & !is_nonfinite & (lat < -90 | lat > 90)

  valid_coords <- !is_missing & !is_nonfinite & !bad_lon & !bad_lat
  in_band_u <- valid_coords & (lat >= 48 & lat < 56) & (lon >= 12 & lon < 30)

  issue <- rep(NA_character_, n)
  issue[is_missing] <- "missing_value"
  issue[is_nonfinite] <- "non_finite_value"
  issue[bad_lon & !bad_lat] <- "longitude_out_of_range"
  issue[bad_lat & !bad_lon] <- "latitude_out_of_range"
  issue[bad_lon & bad_lat] <- "lon_and_lat_out_of_range"
  issue[valid_coords & !in_band_u] <- "outside_poland_mgrs_domain"

  data.frame(
    lon = as.numeric(lon),
    lat = as.numeric(lat),
    valid_coords = valid_coords,
    in_band_u = in_band_u,
    issue = issue,
    stringsAsFactors = FALSE
  )
}

#' Validate 10 x 10 km UTM/MGRS cell identifiers for Poland
#'
#' Validates identifiers in standard MGRS format (e.g., `"34UBA99"`) or
#' underscore/space format (e.g., `"34_BA99"`, `"34 BA99"`). Checks syntax,
#' UTM zone (33, 34, 35), column letter compatibility with the zone, and row
#' letter compatibility with latitude band U (48 to 56 degrees N).
#'
#' @param cell_id Character vector of 10 x 10 km cell identifiers.
#'
#' @return A `data.frame` with columns `cell_id`, `normalized_id`, `valid`,
#'   and `issue`.
#' @export
#'
#' @examples
#' utm_validate_cells(c("34UBA99", "34_BA99", "34UZZ99", "INVALID", NA))
utm_validate_cells <- function(cell_id) {
  if (!is.character(cell_id)) {
    cell_id <- as.character(cell_id)
  }

  n <- length(cell_id)
  if (n == 0L) {
    return(data.frame(
      cell_id = character(0),
      normalized_id = character(0),
      valid = logical(0),
      issue = character(0),
      stringsAsFactors = FALSE
    ))
  }

  parsed <- .parse_cell_id(cell_id)

  data.frame(
    cell_id = cell_id,
    normalized_id = parsed$normalized_id,
    valid = parsed$valid,
    issue = parsed$issue,
    stringsAsFactors = FALSE
  )
}

#' Validate coordinates or cell identifiers
#'
#' Convenience wrapper calling [utm_validate_coords()] when `lon` and `lat` are
#' supplied, or [utm_validate_cells()] when `cell_id` is supplied.
#'
#' @param lon Optional numeric vector of longitudes (WGS84).
#' @param lat Optional numeric vector of latitudes (WGS84).
#' @param cell_id Optional character vector of 10 x 10 km cell identifiers.
#'
#' @return A `data.frame` with validation diagnostics.
#' @export
#'
#' @examples
#' utm_validate(lon = 19.46, lat = 51.76)
#' utm_validate(cell_id = c("34UBA99", "34_CC93"))
utm_validate <- function(lon = NULL, lat = NULL, cell_id = NULL) {
  has_coords <- !is.null(lon) || !is.null(lat)
  has_cells <- !is.null(cell_id)

  if (has_coords && has_cells) {
    stop("Provide either (`lon`, `lat`) or `cell_id`, not both.", call. = FALSE)
  }
  if (!has_coords && !has_cells) {
    stop("Provide either (`lon`, `lat`) or `cell_id`.", call. = FALSE)
  }

  if (has_coords) {
    if (is.null(lon) || is.null(lat)) {
      stop("Both `lon` and `lat` must be provided together.", call. = FALSE)
    }
    return(utm_validate_coords(lon = lon, lat = lat))
  }

  utm_validate_cells(cell_id = cell_id)
}
