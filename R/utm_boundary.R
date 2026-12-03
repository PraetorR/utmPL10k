#' Path to the default boundary file bundled with the package
#'
#' @return A character scalar with the path to `granica_polski_2180.gpkg`.
#' @export
utm_default_boundary <- function() {
  pkg_path <- system.file("extdata", "granica_polski_2180.gpkg", package = "utmPL10k")
  if (nzchar(pkg_path) && file.exists(pkg_path)) {
    return(pkg_path)
  }

  local_path <- file.path("inst", "extdata", "granica_polski_2180.gpkg")
  if (file.exists(local_path)) {
    return(normalizePath(local_path, winslash = "/", mustWork = FALSE))
  }

  stop(
    "Boundary file 'granica_polski_2180.gpkg' not found in package or 'inst/extdata/'.",
    call. = FALSE
  )
}

#' Read a boundary polygon into an `sf` object
#'
#' @param path Path to a vector boundary file. Defaults to [utm_default_boundary()].
#' @param target_crs Target coordinate reference system (default `2180`).
#'
#' @return A validated `sf` object.
#' @export
utm_read_boundary <- function(path = utm_default_boundary(), target_crs = 2180) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) {
    stop("Boundary path does not exist: ", as.character(path), call. = FALSE)
  }

  bnd <- sf::st_read(path, quiet = TRUE)
  if (!is.null(target_crs)) {
    bnd <- sf::st_transform(bnd, target_crs)
  }
  sf::st_make_valid(bnd)
}
