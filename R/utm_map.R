# ---- Internal constants -------------------------------------------------------

.utm_grid_cache <- new.env(parent = emptyenv())

.map_style <- list(
  grid_10k   = list(colour = "#1F2937", linewidth = 0.05, alpha = 0.16),
  grid_100k  = list(colour = "#111827", linewidth = 0.28, alpha = 0.70),
  boundary   = list(colour = "#111827", linewidth = 0.30),
  outline    = "#111827",
  cell_fill  = "#2C5F2D",
  point_fill = "#C83228"
)

# ---- Internal generic helpers ------------------------------------------------

.require_mapping_pkgs <- function(need_ggspatial = FALSE) {
  for (pkg in c("terra", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required for mapping functions. Please install it first.", call. = FALSE)
    }
  }
  if (isTRUE(need_ggspatial) && !requireNamespace("ggspatial", quietly = TRUE)) {
    stop("Package 'ggspatial' is required when `scale_bar = TRUE` or `north_arrow = TRUE`.", call. = FALSE)
  }
}

.crs_label <- function(x) {
  crs <- sf::st_crs(x)
  if (!is.na(crs$epsg)) paste0("EPSG:", crs$epsg) else as.character(crs$input)
}

.ensure_dir <- function(dir, create_dir = TRUE) {
  if (dir.exists(dir)) {
    return(invisible(TRUE))
  }
  if (!isTRUE(create_dir)) {
    stop("Output directory does not exist: ", dir, ". Set `create_dir = TRUE` to create it.", call. = FALSE)
  }
  ok <- dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!ok && !dir.exists(dir)) {
    stop("Could not create output directory: ", dir, call. = FALSE)
  }
  invisible(TRUE)
}

# Write a report/log CSV; a failure here must never discard finished maps.
.write_log <- function(x, path, create_dir = TRUE) {
  if (is.null(path)) {
    return(invisible(NULL))
  }
  tryCatch(
    {
      .ensure_dir(dirname(path), create_dir)
      readr::write_csv(x, path)
      invisible(path)
    },
    error = function(e) {
      warning("Could not write log file '", path, "': ", conditionMessage(e), call. = FALSE)
      invisible(NULL)
    }
  )
}

.sanitize_slug <- function(x) {
  s <- gsub("[^A-Za-z0-9]+", "_", trimws(as.character(x)))
  s <- gsub("^_+|_+$", "", s)
  if (!nzchar(s)) "unknown" else s
}

.unique_slugs <- function(x) {
  make.unique(vapply(as.character(x), .sanitize_slug, character(1), USE.NAMES = FALSE), sep = "_")
}

.build_caption <- function(source_note, show_crs_note, target_crs) {
  parts <- character(0)
  if (!is.null(source_note) && nzchar(source_note)) {
    parts <- c(parts, source_note)
  }
  if (isTRUE(show_crs_note)) {
    parts <- c(parts, paste0("CRS: ", .crs_label(target_crs)))
  }
  if (length(parts) > 0L) paste(parts, collapse = " | ") else NULL
}

# ---- Internal data helpers ---------------------------------------------------

# Read a CSV through utm_from_csv() and make sure coordinate columns are numeric.
.read_map_data <- function(file, lon, lat, boundary) {
  res <- utm_from_csv(file = file, lon = lon, lat = lat, boundary = boundary)
  df <- res$data
  df[[lon]] <- suppressWarnings(as.numeric(df[[lon]]))
  df[[lat]] <- suppressWarnings(as.numeric(df[[lat]]))
  list(df = df, report = res$report)
}

.valid_records <- function(df, lon, lat) {
  ok <- !is.na(df$cell_id) & !is.na(df$utm_zone) &
    is.finite(df[[lon]]) & is.finite(df[[lat]])
  df[ok, , drop = FALSE]
}

# Convert the category column to a factor once, so that levels (and therefore
# colours) are consistent between points, cells and centroids.
.prep_category <- function(df, category_col) {
  if (is.null(category_col)) {
    return(df)
  }
  x <- df[[category_col]]
  if (!is.factor(x)) {
    x <- factor(x, levels = sort(unique(x)))
  }
  df[[category_col]] <- x
  df
}

# Point layer (WGS84 -> target_crs) and occupied-cell layer for the valid records.
.prepare_layers <- function(valid_df, lon, lat, category_col, target_crs) {
  pts_sf <- sf::st_as_sf(valid_df, coords = c(lon, lat), crs = 4326, remove = FALSE)
  pts_sf <- sf::st_transform(pts_sf, target_crs)

  cells_sf <- utm_centroid(unique(valid_df$cell_id), return_sf = TRUE, target_crs = target_crs)
  cells_sf <- cells_sf[cells_sf$valid, , drop = FALSE]

  if (!is.null(category_col)) {
    cell_cat <- stats::aggregate(
      valid_df[[category_col]],
      by = list(cell_id = valid_df$cell_id),
      FUN = function(x) names(sort(table(x), decreasing = TRUE))[1]
    )
    names(cell_cat)[2] <- category_col
    cell_cat[[category_col]] <- factor(
      cell_cat[[category_col]],
      levels = levels(valid_df[[category_col]])
    )
    cells_sf <- merge(cells_sf, cell_cat, by = "cell_id", all.x = TRUE)
  }

  list(pts_sf = pts_sf, cells_sf = cells_sf)
}

.resolve_background <- function(background, target_crs) {
  if (is.null(background)) {
    return(NULL)
  }
  if (inherits(background, "utm_background")) {
    if (!isTRUE(sf::st_crs(background$crs) == sf::st_crs(target_crs))) {
      stop(
        "The supplied `utm_background` is in a different CRS than `target_crs` (",
        .crs_label(target_crs), "). Prepare it again with a matching `target_crs`.",
        call. = FALSE
      )
    }
    return(background)
  }
  utm_prepare_background(background, target_crs = target_crs)
}

.resolve_boundary_for_map <- function(boundary, target_crs) {
  bnd <- .resolve_boundary(boundary)
  if (!is.null(bnd)) {
    bnd <- sf::st_transform(bnd, target_crs)
  }
  bnd
}

# A single-band elevation raster uses the `fill` scale, so it cannot be combined
# with a category mapped to `fill` (cells / centroids).
.check_fill_conflict <- function(bg_obj, type, category_col) {
  if (!is.null(bg_obj) &&
      identical(bg_obj$mode, "elevation") &&
      !is.null(category_col) &&
      type %in% c("cells", "centroids")) {
    stop(
      "`category_col` with type = '", type, "' cannot be combined with a single-band ",
      "elevation background (both need the `fill` scale). Use an RGB background ",
      "or type = \"points\".",
      call. = FALSE
    )
  }
}

# 10 km and 100 km grids clipped to the boundary, cached per boundary + CRS.
.get_grids_for_map <- function(bnd_geom, target_crs = 2180) {
  bnd_use <- if (!is.null(bnd_geom)) {
    sf::st_transform(bnd_geom, target_crs)
  } else {
    utm_read_boundary(target_crs = target_crs)
  }
  bnd_use <- sf::st_make_valid(bnd_use)

  cache_key <- paste(
    as.character(sf::st_crs(target_crs)$input),
    length(sf::st_geometry(bnd_use)),
    paste(round(as.numeric(sf::st_bbox(bnd_use)), 1), collapse = "_"),
    round(sum(as.numeric(sf::st_area(bnd_use)))),
    sep = "|"
  )

  if (exists(cache_key, envir = .utm_grid_cache, inherits = FALSE)) {
    return(get(cache_key, envir = .utm_grid_cache, inherits = FALSE))
  }

  g10 <- utm_grid(boundary = bnd_use, clip = TRUE, target_crs = target_crs)
  g100 <- utm_grid_100k(
    grid_10k = g10,
    boundary = bnd_use,
    clip = TRUE,
    target_crs = target_crs
  )

  res <- list(grid_10k = g10, grid_100k = g100)
  assign(cache_key, res, envir = .utm_grid_cache)
  res
}

# ---- Internal plotting helpers -----------------------------------------------

.map_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(
        face = "bold.italic",
        hjust = 0.5,
        size = 14,
        margin = ggplot2::margin(t = 2, b = 14, unit = "pt")
      ),
      plot.caption = ggplot2::element_text(
        size = 8,
        colour = "#4B5563",
        margin = ggplot2::margin(t = 10, b = 2, unit = "pt")
      ),
      plot.margin = ggplot2::margin(t = 12, r = 12, b = 12, l = 12, unit = "mm")
    )
}

.background_layer <- function(bg_obj) {
  if (identical(bg_obj$mode, "rgb")) {
    return(list(ggplot2::annotation_raster(
      bg_obj$raster_rgb,
      xmin = bg_obj$bbox[["xmin"]],
      xmax = bg_obj$bbox[["xmax"]],
      ymin = bg_obj$bbox[["ymin"]],
      ymax = bg_obj$bbox[["ymax"]],
      interpolate = TRUE
    )))
  }
  list(
    ggplot2::geom_raster(
      data = bg_obj$elev_df,
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$elevation)
    ),
    ggplot2::scale_fill_viridis_c(option = "G", name = "Elevation (m)")
  )
}

.data_layers <- function(type, pts_sf, cells_sf, category_col = NULL) {
  st <- .map_style
  has_cat <- !is.null(category_col)

  if (type == "cells") {
    if (has_cat) {
      return(list(
        ggplot2::geom_sf(
          data = cells_sf,
          ggplot2::aes(fill = .data[[category_col]]),
          colour = st$outline, alpha = 0.65, linewidth = 0.35
        ),
        ggplot2::scale_fill_discrete(drop = FALSE)
      ))
    }
    return(list(ggplot2::geom_sf(
      data = cells_sf,
      fill = st$cell_fill, colour = st$outline, alpha = 0.55, linewidth = 0.35
    )))
  }

  if (type == "centroids") {
    cent_sf <- suppressWarnings(sf::st_centroid(cells_sf))
    if (has_cat) {
      return(list(
        ggplot2::geom_sf(
          data = cent_sf,
          ggplot2::aes(fill = .data[[category_col]]),
          colour = st$outline, shape = 21, size = 2.4, stroke = 0.45
        ),
        ggplot2::scale_fill_discrete(drop = FALSE)
      ))
    }
    return(list(ggplot2::geom_sf(
      data = cent_sf,
      colour = st$outline, fill = st$point_fill, shape = 21, size = 2.4, stroke = 0.45
    )))
  }

  # type == "points"
  if (has_cat) {
    return(list(
      ggplot2::geom_sf(
        data = pts_sf,
        ggplot2::aes(colour = .data[[category_col]]),
        size = 2.2, alpha = 0.9
      ),
      ggplot2::scale_colour_discrete(drop = FALSE)
    ))
  }
  list(ggplot2::geom_sf(
    data = pts_sf,
    colour = st$outline, fill = st$point_fill, shape = 21, size = 2.3, stroke = 0.45
  ))
}

# "common": one shared extent (boundary + background + grid + padding), so that
# maps of different species are directly comparable.
# "species": extent fitted to the species' own records + `pad_m`.
.apply_map_extent <- function(p,
                              bg_obj,
                              bnd_geom,
                              grids,
                              pts_sf,
                              cells_sf,
                              target_crs,
                              extent_mode = c("common", "species"),
                              pad_m = 50000,
                              common_pad_m = 15000) {
  extent_mode <- match.arg(extent_mode)
  crs <- sf::st_crs(target_crs)

  if (extent_mode == "common") {
    boxes <- list()
    if (!is.null(bnd_geom)) {
      boxes <- c(boxes, list(as.numeric(sf::st_bbox(bnd_geom))))
    }
    if (!is.null(bg_obj)) {
      boxes <- c(boxes, list(unname(bg_obj$bbox[c("xmin", "ymin", "xmax", "ymax")])))
    }
    if (!is.null(grids) && nrow(grids$grid_10k) > 0L) {
      boxes <- c(boxes, list(as.numeric(sf::st_bbox(grids$grid_10k))))
    }

    if (length(boxes) > 0L) {
      m <- do.call(rbind, boxes)
      bb <- c(min(m[, 1]), min(m[, 2]), max(m[, 3]), max(m[, 4]))
      return(p + ggplot2::coord_sf(
        crs = crs,
        datum = NA,
        expand = FALSE,
        xlim = c(bb[1] - common_pad_m, bb[3] + common_pad_m),
        ylim = c(bb[2] - common_pad_m, bb[4] + common_pad_m)
      ))
    }
  }

  # Species-fitted extent (also the fallback when nothing defines a common one)
  src_obj <- if (nrow(pts_sf) > 0L) pts_sf else cells_sf
  bb <- as.numeric(sf::st_bbox(src_obj))
  if (length(bb) == 4L && all(is.finite(bb))) {
    p + ggplot2::coord_sf(
      crs = crs,
      datum = NA,
      expand = FALSE,
      xlim = c(bb[1] - pad_m, bb[3] + pad_m),
      ylim = c(bb[2] - pad_m, bb[4] + pad_m)
    )
  } else {
    p + ggplot2::coord_sf(crs = crs, datum = NA)
  }
}

# The single place where a distribution map is assembled.
.build_map_plot <- function(bg_obj,
                            grids,
                            bnd_geom,
                            pts_sf,
                            cells_sf,
                            type,
                            category_col,
                            grid_10k,
                            grid_100k,
                            scale_bar,
                            north_arrow,
                            title,
                            caption,
                            target_crs,
                            extent_mode,
                            pad_m,
                            common_pad_m) {
  st <- .map_style
  p <- ggplot2::ggplot()

  if (!is.null(bg_obj)) {
    p <- p + .background_layer(bg_obj)
  }

  if (!is.null(grids)) {
    if (isTRUE(grid_10k) && nrow(grids$grid_10k) > 0L) {
      p <- p + ggplot2::geom_sf(
        data = grids$grid_10k, fill = NA,
        colour = st$grid_10k$colour, linewidth = st$grid_10k$linewidth, alpha = st$grid_10k$alpha
      )
    }
    if (isTRUE(grid_100k) && nrow(grids$grid_100k) > 0L) {
      p <- p + ggplot2::geom_sf(
        data = grids$grid_100k, fill = NA,
        colour = st$grid_100k$colour, linewidth = st$grid_100k$linewidth, alpha = st$grid_100k$alpha
      )
    }
  }

  if (!is.null(bnd_geom)) {
    p <- p + ggplot2::geom_sf(
      data = bnd_geom, fill = NA,
      colour = st$boundary$colour, linewidth = st$boundary$linewidth
    )
  }

  p <- p + .data_layers(type, pts_sf, cells_sf, category_col)

  if (isTRUE(scale_bar)) {
    p <- p + ggspatial::annotation_scale(location = "bl", width_hint = 0.2, text_cex = 0.75)
  }
  if (isTRUE(north_arrow)) {
    p <- p + ggspatial::annotation_north_arrow(
      location = "tr",
      which_north = "true",
      style = ggspatial::north_arrow_fancy_orienteering
    )
  }

  .apply_map_extent(
    p = p,
    bg_obj = bg_obj,
    bnd_geom = bnd_geom,
    grids = grids,
    pts_sf = pts_sf,
    cells_sf = cells_sf,
    target_crs = target_crs,
    extent_mode = extent_mode,
    pad_m = pad_m,
    common_pad_m = common_pad_m
  ) +
    ggplot2::labs(title = title, caption = caption, x = NULL, y = NULL) +
    .map_theme()
}

.save_map_plot <- function(plot_obj,
                           output = NULL,
                           output_dir = NULL,
                           filename = NULL,
                           width_cm = 20,
                           height_cm = NULL,
                           dpi = 300,
                           create_dir = TRUE,
                           overwrite = FALSE) {
  if (is.null(height_cm)) {
    height_cm <- width_cm * 1.05
  }

  target_path <- NULL
  if (!is.null(output) && nzchar(output)) {
    target_path <- output
  } else if (!is.null(filename) && nzchar(filename)) {
    target_path <- if (!is.null(output_dir)) file.path(output_dir, filename) else filename
  }

  if (is.null(target_path)) {
    return(NULL)
  }

  ext <- tolower(tools::file_ext(target_path))
  if (!ext %in% c("png", "pdf")) {
    stop("Unsupported output format '.", ext, "'. Please use '.png' or '.pdf'.", call. = FALSE)
  }
  if (file.exists(target_path) && !isTRUE(overwrite)) {
    stop("Output map file already exists: ", target_path, ". Set `overwrite = TRUE` to replace it.", call. = FALSE)
  }
  .ensure_dir(dirname(target_path), create_dir)

  args <- list(
    filename = target_path,
    plot = plot_obj,
    width = width_cm,
    height = height_cm,
    units = "cm",
    bg = "white"
  )
  if (ext == "png") {
    args$dpi <- dpi
    if (requireNamespace("ragg", quietly = TRUE)) {
      args$device <- ragg::agg_png
    }
  } else {
    args$device <- grDevices::cairo_pdf
  }
  do.call(ggplot2::ggsave, args)

  target_path
}

.resize_raster <- function(r, max_width_px) {
  nr <- max(1L, as.integer(round(terra::nrow(r) * max_width_px / terra::ncol(r))))
  tmpl <- terra::rast(
    terra::ext(r),
    ncols = as.integer(round(max_width_px)),
    nrows = nr,
    crs = terra::crs(r)
  )
  terra::resample(r, tmpl, method = "bilinear")
}

.raster_bbox <- function(r) {
  e <- unname(as.vector(terra::ext(r)))
  c(xmin = e[1], ymin = e[3], xmax = e[2], ymax = e[4])
}

# ---- Public Background & Mapping API -----------------------------------------

#' Prepare a local hypsometric GeoTIFF background for fast repeated mapping
#'
#' Reads a local GeoTIFF file (typically in `EPSG:2180` / PL-1992), validates
#' its CRS, extent, resolution, and cell values without modifying the source
#' file, optionally crops to a target extent, and builds an in-memory working
#' representation suitable for generating many maps without re-reading disk.
#'
#' Supports both multi-band RGB/RGBA rasters (e.g., exported from QGIS) and
#' single-band numeric elevation rasters. For rasters with exactly two bands only
#' the first band is used (with a warning).
#'
#' @param path Path to a local GeoTIFF file (e.g., `"PODKLAD_HIPSO_2180.tif"`).
#' @param target_crs EPSG code or `crs` object for the map background. Defaults
#'   to `2180`. The raster must already be in this CRS.
#' @param bbox Optional numeric vector `c(xmin, ymin, xmax, ymax)` in
#'   `target_crs` used to crop the working copy.
#' @param max_width_px Optional maximum raster width in pixels for the working
#'   copy (improves rendering speed for large rasters). `NULL` keeps native
#'   resolution.
#'
#' @return A list of class `"utm_background"` containing `crs`, `bbox`,
#'   `resolution`, `n_layers`, `mode` (`"rgb"` or `"elevation"`), `raster_rgb`
#'   (when RGB/RGBA), `elev_df` (when single-band elevation), and `source_file`.
#' @export
utm_prepare_background <- function(path,
                                   target_crs = 2180,
                                   bbox = NULL,
                                   max_width_px = NULL) {
  .require_mapping_pkgs(need_ggspatial = FALSE)

  if (!is.character(path) || length(path) != 1L || !nzchar(path)) {
    stop("`path` must be a single non-empty path to a local GeoTIFF file.", call. = FALSE)
  }
  if (!file.exists(path)) {
    stop("Background GeoTIFF file not found: ", path, call. = FALSE)
  }
  if (!is.null(max_width_px) &&
      (!is.numeric(max_width_px) || length(max_width_px) != 1L ||
       !is.finite(max_width_px) || max_width_px <= 0)) {
    stop("`max_width_px` must be NULL or a single positive number.", call. = FALSE)
  }

  r <- terra::rast(path)
  if (terra::ncell(r) == 0L || terra::nlyr(r) < 1L) {
    stop("Background GeoTIFF contains no valid raster cells or layers: ", path, call. = FALSE)
  }

  r_crs <- terra::crs(r, describe = FALSE)
  if (is.na(r_crs) || !nzchar(r_crs)) {
    stop("Background GeoTIFF has a missing/undefined CRS: ", path, call. = FALSE)
  }

  target_wkt <- sf::st_crs(target_crs)$wkt
  if (!isTRUE(terra::same.crs(r, target_wkt))) {
    stop(
      "Background GeoTIFF CRS does not match target CRS (", .crs_label(target_crs), "). ",
      "Reproject the raster first or pass a matching `target_crs`.",
      call. = FALSE
    )
  }

  if (!is.null(bbox)) {
    if (!is.numeric(bbox) || length(bbox) != 4L || any(!is.finite(bbox))) {
      stop("`bbox` must be a finite numeric vector of length 4: c(xmin, ymin, xmax, ymax).", call. = FALSE)
    }
    r <- terra::crop(r, terra::ext(bbox[1], bbox[3], bbox[2], bbox[4]))
  }

  nl <- terra::nlyr(r)
  res_vals <- terra::res(r)
  needs_resize <- function(x) !is.null(max_width_px) && terra::ncol(x) > max_width_px

  # ---- RGB / RGBA raster
  if (nl >= 3L) {
    rgb_r <- if (nl >= 4L) {
      alpha <- terra::clamp(r[[4]] / 255, 0, 1)
      terra::clamp(round(r[[1:3]] * alpha + 255 * (1 - alpha)), 0, 255)
    } else {
      terra::clamp(round(r[[1:3]]), 0, 255)
    }
    rgb_r <- terra::ifel(is.na(rgb_r), 255, rgb_r)

    if (needs_resize(rgb_r)) {
      rgb_r <- .resize_raster(rgb_r, max_width_px)
      rgb_r <- terra::ifel(is.na(rgb_r), 255, terra::clamp(round(rgb_r), 0, 255))
    }

    hex_v <- grDevices::rgb(
      red = terra::values(rgb_r[[1]], mat = FALSE),
      green = terra::values(rgb_r[[2]], mat = FALSE),
      blue = terra::values(rgb_r[[3]], mat = FALSE),
      maxColorValue = 255
    )
    hex_m <- matrix(hex_v, nrow = terra::nrow(rgb_r), ncol = terra::ncol(rgb_r), byrow = TRUE)

    out <- list(
      source_file = path,
      crs = sf::st_crs(target_crs),
      bbox = .raster_bbox(rgb_r),
      resolution = res_vals,
      n_layers = nl,
      mode = "rgb",
      raster_rgb = grDevices::as.raster(hex_m),
      elev_df = NULL
    )
    class(out) <- "utm_background"
    return(out)
  }

  # ---- Single-band hypsometric raster (elevation values)
  if (nl == 2L) {
    warning("Background GeoTIFF has 2 bands; only the first band is used.", call. = FALSE)
  }

  vals <- terra::values(r[[1]], mat = FALSE)
  if (!any(is.finite(vals))) {
    stop("Single-band elevation GeoTIFF contains only NA or non-finite values: ", path, call. = FALSE)
  }

  if (needs_resize(r)) {
    r <- .resize_raster(r, max_width_px)
  }

  df_xy <- terra::as.data.frame(r[[1]], xy = TRUE, na.rm = TRUE)
  names(df_xy) <- c("x", "y", "elevation")

  out <- list(
    source_file = path,
    crs = sf::st_crs(target_crs),
    bbox = .raster_bbox(r),
    resolution = res_vals,
    n_layers = nl,
    mode = "elevation",
    raster_rgb = NULL,
    elev_df = df_xy
  )
  class(out) <- "utm_background"
  out
}

#' Generate a distribution map from a CSV file and optional hypsometric GeoTIFF
#'
#' Reads occurrence records from a CSV file, assigns 10 x 10 km UTM/MGRS cells,
#' transforms geometries to `target_crs` (default `EPSG:2180`), and renders
#' either a point map (`type = "points"`), an occupied 10 x 10 km cell map
#' (`type = "cells"`), or a cell-centroid dot map (`type = "centroids"`) over
#' a local hypsometric GeoTIFF background.
#'
#' The map extent is shared and fixed: it covers the boundary, the background
#' raster and the UTM grid (plus `common_pad_m`). Records outside this extent are
#' not drawn; when `boundary` is supplied their number is reported in
#' `report$outside_poland_rows`.
#'
#' @param file Path to the input CSV file.
#' @param background Optional path to a local GeoTIFF file or an object
#'   created by [utm_prepare_background()]. If `NULL`, no raster background is
#'   drawn.
#' @param lon Name of longitude column (WGS84, decimal degrees).
#' @param lat Name of latitude column (WGS84, decimal degrees).
#' @param species_col Optional column name with species names. Required when
#'   `species` is used.
#' @param category_col Optional column name used to color points/cells by
#'   category (e.g., data source or habitat). With `type = "cells"` or
#'   `"centroids"` a cell takes its most frequent category. Cannot be combined
#'   with a single-band elevation background for those two types.
#' @param species Optional character vector of species names (matched in
#'   `species_col`, ignoring surrounding whitespace) to which the records are
#'   filtered. If a single name is given it is also the default title.
#' @param type Map display type: `"points"` (default, exact coordinates),
#'   `"cells"` (occupied full 10 x 10 km squares), or `"centroids"` (dots
#'   centered in occupied 10 x 10 km squares).
#' @param boundary Optional `sf`/`sfc` polygon or local vector file for Poland
#'   outline. When `NULL`, no outline is drawn and the bundled boundary is used
#'   only to build the grid.
#' @param grid_10k Logical. Draw 10 x 10 km UTM grid lines? Default is `TRUE`.
#' @param grid_100k Logical. Draw bold 100 x 100 km UTM grid lines? Default is
#'   `TRUE`.
#' @param common_pad_m Margin buffer in meters around the boundary/background
#'   extent. Default is `15000`.
#' @param scale_bar Logical. Draw a metric scale bar? Default is `TRUE`.
#' @param north_arrow Logical. Draw a north arrow? Default is `FALSE`.
#' @param title Optional map title.
#' @param source_note Optional source caption text.
#' @param show_crs_note Logical. Include CRS caption (e.g. `EPSG:2180`)? Default
#'   is `TRUE`.
#' @param target_crs EPSG code or `crs` object for the map. Defaults to `2180`.
#' @param output Optional output file path (`.png` or `.pdf`).
#' @param output_dir Optional output directory when `filename` is supplied.
#' @param filename Optional output filename when `output` is `NULL`.
#' @param width_cm Map width in centimeters. Default is `20`.
#' @param height_cm Map height in centimeters. `NULL` (default) uses
#'   `1.05 * width_cm`.
#' @param dpi Resolution in DPI for PNG export. Default is `300`.
#' @param create_dir Logical. Create output directory if missing? Default `TRUE`.
#' @param overwrite Logical. Overwrite existing output map file? Default `FALSE`.
#'
#' @return A list with elements `plot` (`ggplot` object), `data` (processed
#'   `data.frame` with UTM columns; after filtering by `species`), `report`
#'   (validation/mapping summary) and `saved_file` (path or `NULL`).
#' @export
utm_map_csv <- function(file,
                        background = NULL,
                        lon = "longitude",
                        lat = "latitude",
                        species_col = NULL,
                        category_col = NULL,
                        species = NULL,
                        type = c("points", "cells", "centroids"),
                        boundary = NULL,
                        grid_10k = TRUE,
                        grid_100k = TRUE,
                        common_pad_m = 15000,
                        scale_bar = TRUE,
                        north_arrow = FALSE,
                        title = NULL,
                        source_note = NULL,
                        show_crs_note = TRUE,
                        target_crs = 2180,
                        output = NULL,
                        output_dir = NULL,
                        filename = NULL,
                        width_cm = 20,
                        height_cm = NULL,
                        dpi = 300,
                        create_dir = TRUE,
                        overwrite = FALSE) {
  .require_mapping_pkgs(need_ggspatial = isTRUE(scale_bar) || isTRUE(north_arrow))
  type <- match.arg(type)

  if (!is.null(species) && is.null(species_col)) {
    stop("`species` requires `species_col` (the column holding species names).", call. = FALSE)
  }

  dat <- .read_map_data(file, lon, lat, boundary)
  df <- dat$df

  if (!is.null(species_col) && !species_col %in% names(df)) {
    stop("Species column not found in CSV: '", species_col, "'.", call. = FALSE)
  }
  if (!is.null(category_col) && !category_col %in% names(df)) {
    stop("Category column not found in CSV: '", category_col, "'.", call. = FALSE)
  }

  if (!is.null(species)) {
    keep <- trimws(as.character(df[[species_col]])) %in% trimws(as.character(species))
    df <- df[keep, , drop = FALSE]
    if (nrow(df) == 0L) {
      stop("No records found for species: ", paste(species, collapse = ", "), call. = FALSE)
    }
  }

  valid_df <- .valid_records(df, lon, lat)
  if (nrow(valid_df) == 0L) {
    stop("No valid georeferenced records remaining to plot after validation/filtering.", call. = FALSE)
  }
  valid_df <- .prep_category(valid_df, category_col)

  bg_obj <- .resolve_background(background, target_crs)
  .check_fill_conflict(bg_obj, type, category_col)

  layers <- .prepare_layers(valid_df, lon, lat, category_col, target_crs)
  bnd_geom <- .resolve_boundary_for_map(boundary, target_crs)
  grids <- if (isTRUE(grid_10k) || isTRUE(grid_100k)) {
    .get_grids_for_map(bnd_geom = bnd_geom, target_crs = target_crs)
  } else {
    NULL
  }

  map_title <- title
  if (is.null(map_title) && !is.null(species) && length(species) == 1L) {
    map_title <- species
  }

  p <- .build_map_plot(
    bg_obj = bg_obj,
    grids = grids,
    bnd_geom = bnd_geom,
    pts_sf = layers$pts_sf,
    cells_sf = layers$cells_sf,
    type = type,
    category_col = category_col,
    grid_10k = grid_10k,
    grid_100k = grid_100k,
    scale_bar = scale_bar,
    north_arrow = north_arrow,
    title = map_title,
    caption = .build_caption(source_note, show_crs_note, target_crs),
    target_crs = target_crs,
    extent_mode = "common",
    pad_m = 0,
    common_pad_m = common_pad_m
  )

  saved_path <- .save_map_plot(
    plot_obj = p,
    output = output,
    output_dir = output_dir,
    filename = filename,
    width_cm = width_cm,
    height_cm = height_cm,
    dpi = dpi,
    create_dir = create_dir,
    overwrite = overwrite
  )

  map_report <- dat$report
  map_report$plotted_rows <- nrow(valid_df)
  map_report$occupied_cells <- length(unique(valid_df$cell_id))
  map_report$map_type <- type
  map_report$outside_poland_rows <- if (all(is.na(valid_df$in_poland))) {
    NA_integer_
  } else {
    sum(!valid_df$in_poland, na.rm = TRUE)
  }

  list(
    plot = p,
    data = df,
    report = map_report,
    saved_file = saved_path
  )
}

.species_row <- function(species, status, n_total, n_valid, n_cells, output_file, error_message) {
  data.frame(
    species = species,
    status = status,
    total_records = n_total,
    plotted_records = n_valid,
    skipped_records = n_total - n_valid,
    occupied_cells = n_cells,
    output_file = output_file,
    error_message = error_message,
    stringsAsFactors = FALSE
  )
}

#' Generate separate distribution maps for each species in a CSV file
#'
#' Reads a CSV file once, validates coordinates and assigns 10 x 10 km UTM/MGRS
#' cells, prepares the hypsometric GeoTIFF background once (if provided), and
#' generates a map for each species in `species_col`. Continues if an individual
#' species fails (a warning is issued and the failure is listed in the summary)
#' and writes a species report CSV. Colours for `category_col` are consistent
#' across all species maps.
#'
#' @param file Path to the input CSV file.
#' @param species_col Name of the column containing species names.
#' @param background Optional path to a local GeoTIFF file or a `"utm_background"`
#'   object from [utm_prepare_background()].
#' @param lon Name of longitude column (WGS84, decimal degrees).
#' @param lat Name of latitude column (WGS84, decimal degrees).
#' @param category_col Optional column name used for grouping/coloring records.
#' @param species Optional character vector of specific species to map. `NULL`
#'   maps all non-missing species present in `species_col`.
#' @param type Map type: `"points"`, `"cells"`, or `"centroids"`.
#' @param extent_mode `"common"` (default, shared extent across all species) or
#'   `"species"` (zoomed to each species' occurrences + `pad_m`).
#' @param pad_m Padding in meters when `extent_mode = "species"`. Default `50000`.
#' @param common_pad_m Padding in meters around Poland/background when
#'   `extent_mode = "common"`. Default `15000`.
#' @param boundary Optional Poland boundary (`sf`/`sfc` or local vector file).
#' @param grid_10k Logical. Draw 10 x 10 km UTM grid lines? Default `TRUE`.
#' @param grid_100k Logical. Draw bold 100 x 100 km UTM grid lines? Default `TRUE`.
#' @param scale_bar Logical. Draw a metric scale bar? Default `TRUE`.
#' @param north_arrow Logical. Draw a north arrow? Default `FALSE`.
#' @param source_note Optional source caption text.
#' @param show_crs_note Logical. Include CRS caption? Default `TRUE`.
#' @param target_crs EPSG code or `crs` object. Default `2180`.
#' @param output_dir Directory where map files and the report CSV will be saved.
#' @param format Output image format: `"png"` (default) or `"pdf"`.
#' @param width_cm Map width in centimeters. Default `20`.
#' @param height_cm Map height in centimeters. `NULL` (default) uses
#'   `1.05 * width_cm`.
#' @param dpi Resolution in DPI for PNG export. Default `300`.
#' @param create_dir Logical. Create `output_dir` if missing? Default `TRUE`.
#' @param overwrite Logical. Overwrite existing map files? Default `FALSE`.
#' @param report_file Path for the species report CSV. Defaults to
#'   `file.path(output_dir, "utm_map_species_report.csv")` when `output_dir` is
#'   provided.
#'
#' @return A list with elements `plots` (named list of `ggplot` objects; `NULL`
#'   for species whose map failed), `summary` (`data.frame` with one row per
#'   species, including `status` and `error_message`), and `report_file` (path
#'   or `NULL`).
#' @export
utm_map_species <- function(file,
                            species_col = "species",
                            background = NULL,
                            lon = "longitude",
                            lat = "latitude",
                            category_col = NULL,
                            species = NULL,
                            type = c("points", "cells", "centroids"),
                            extent_mode = c("common", "species"),
                            pad_m = 50000,
                            common_pad_m = 15000,
                            boundary = NULL,
                            grid_10k = TRUE,
                            grid_100k = TRUE,
                            scale_bar = TRUE,
                            north_arrow = FALSE,
                            source_note = NULL,
                            show_crs_note = TRUE,
                            target_crs = 2180,
                            output_dir = NULL,
                            format = c("png", "pdf"),
                            width_cm = 20,
                            height_cm = NULL,
                            dpi = 300,
                            create_dir = TRUE,
                            overwrite = FALSE,
                            report_file = if (!is.null(output_dir)) file.path(output_dir, "utm_map_species_report.csv") else NULL) {
  .require_mapping_pkgs(need_ggspatial = isTRUE(scale_bar) || isTRUE(north_arrow))
  type <- match.arg(type)
  extent_mode <- match.arg(extent_mode)
  format <- match.arg(format)

  dat <- .read_map_data(file, lon, lat, boundary)
  df <- dat$df

  if (!species_col %in% names(df)) {
    stop("Species column not found in CSV: '", species_col, "'.", call. = FALSE)
  }
  if (!is.null(category_col) && !category_col %in% names(df)) {
    stop("Category column not found in CSV: '", category_col, "'.", call. = FALSE)
  }
  if (!is.null(output_dir)) {
    .ensure_dir(output_dir, create_dir)
  }

  bg_obj <- .resolve_background(background, target_crs)
  .check_fill_conflict(bg_obj, type, category_col)

  bnd_geom <- .resolve_boundary_for_map(boundary, target_crs)
  grids <- if (isTRUE(grid_10k) || isTRUE(grid_100k)) {
    .get_grids_for_map(bnd_geom = bnd_geom, target_crs = target_crs)
  } else {
    NULL
  }

  # Category levels are fixed on the whole file so colours match across species.
  df <- .prep_category(df, category_col)

  sp_clean <- trimws(as.character(df[[species_col]]))
  sp_clean[is.na(sp_clean) | !nzchar(sp_clean)] <- NA_character_

  target_species <- if (!is.null(species)) {
    unique(trimws(as.character(species)))
  } else {
    unique(stats::na.omit(sp_clean))
  }
  if (length(target_species) == 0L) {
    stop("No species found to generate maps.", call. = FALSE)
  }

  slugs <- .unique_slugs(target_species)
  caption_txt <- .build_caption(source_note, show_crs_note, target_crs)

  plots_list <- vector("list", length(target_species))
  names(plots_list) <- target_species
  summary_rows <- vector("list", length(target_species))

  for (i in seq_along(target_species)) {
    sp_name <- target_species[i]
    sub_all <- df[!is.na(sp_clean) & sp_clean == sp_name, , drop = FALSE]
    sub_valid <- .valid_records(sub_all, lon, lat)
    n_total <- nrow(sub_all)
    n_valid <- nrow(sub_valid)
    n_cells <- length(unique(stats::na.omit(sub_valid$cell_id)))

    out_path <- if (!is.null(output_dir)) {
      file.path(output_dir, paste0(slugs[i], ".", format))
    } else {
      NULL
    }

    res_sp <- tryCatch(
      {
        if (n_valid == 0L) {
          stop("No valid georeferenced records for species '", sp_name, "'.", call. = FALSE)
        }

        layers <- .prepare_layers(sub_valid, lon, lat, category_col, target_crs)

        p <- .build_map_plot(
          bg_obj = bg_obj,
          grids = grids,
          bnd_geom = bnd_geom,
          pts_sf = layers$pts_sf,
          cells_sf = layers$cells_sf,
          type = type,
          category_col = category_col,
          grid_10k = grid_10k,
          grid_100k = grid_100k,
          scale_bar = scale_bar,
          north_arrow = north_arrow,
          title = sp_name,
          caption = caption_txt,
          target_crs = target_crs,
          extent_mode = extent_mode,
          pad_m = pad_m,
          common_pad_m = common_pad_m
        )

        saved_p <- .save_map_plot(
          plot_obj = p,
          output = out_path,
          width_cm = width_cm,
          height_cm = height_cm,
          dpi = dpi,
          create_dir = create_dir,
          overwrite = overwrite
        )

        list(
          plot = p,
          row = .species_row(
            sp_name, "ok", n_total, n_valid, n_cells,
            if (is.null(saved_p)) NA_character_ else saved_p,
            NA_character_
          )
        )
      },
      error = function(e) {
        list(
          plot = NULL,
          row = .species_row(
            sp_name, "error", n_total, n_valid, n_cells,
            if (is.null(out_path)) NA_character_ else out_path,
            conditionMessage(e)
          )
        )
      }
    )

    # `[i] <- list(NULL)` keeps the slot; `[[i]] <- NULL` would delete it.
    plots_list[i] <- list(res_sp$plot)
    summary_rows[[i]] <- res_sp$row
  }

  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL

  n_failed <- sum(summary_df$status == "error")
  if (n_failed > 0L) {
    warning(
      n_failed, " of ", nrow(summary_df),
      " species map(s) failed; see `$summary` (columns `status`, `error_message`).",
      call. = FALSE
    )
  }

  .write_log(summary_df, report_file, create_dir)

  list(
    plots = plots_list,
    summary = summary_df,
    report_file = report_file
  )
}

.batch_map_row <- function(file, status, n_maps, n_failed, output_target, error_message) {
  data.frame(
    file = file,
    status = status,
    n_maps = as.integer(n_maps),
    n_failed = as.integer(n_failed),
    output_target = output_target,
    error_message = error_message,
    stringsAsFactors = FALSE
  )
}

#' Batch-generate maps across all CSV files in a directory
#'
#' Processes every `.csv` file in `input_dir`, either generating one map per
#' file (`by_species = FALSE`) or one map per species (`by_species = TRUE`),
#' sharing a single prepared raster background across files, saving outputs into
#' `output_dir`, and writing a summary log CSV without stopping on errors.
#'
#' @param input_dir Directory containing input `.csv` files.
#' @param output_dir Directory where generated map files and log CSV are saved.
#'   Must differ from `input_dir`.
#' @param background Optional path to a local GeoTIFF file or `"utm_background"`
#'   object.
#' @param by_species Logical. If `FALSE` (default), produces one map per CSV
#'   file. If `TRUE`, calls [utm_map_species()] for each CSV file into a
#'   per-file subfolder.
#' @param lon Name of longitude column (WGS84, decimal degrees).
#' @param lat Name of latitude column (WGS84, decimal degrees).
#' @param species_col Name of species column (used when `by_species = TRUE`).
#' @param category_col Optional category column name.
#' @param type Map display type: `"points"`, `"cells"`, or `"centroids"`.
#' @param extent_mode Extent mode: `"common"` or `"species"` (only used when
#'   `by_species = TRUE`).
#' @param pad_m Padding in meters when `extent_mode = "species"`. Default `50000`.
#' @param common_pad_m Padding in meters around Poland/background when
#'   `extent_mode = "common"`. Default `15000`.
#' @param boundary Optional Poland boundary (`sf`/`sfc` or local vector file).
#' @param grid_10k Logical. Draw 10 x 10 km UTM grid lines? Default `TRUE`.
#' @param grid_100k Logical. Draw bold 100 x 100 km UTM grid lines? Default `TRUE`.
#' @param scale_bar Logical. Draw scale bar? Default `TRUE`.
#' @param north_arrow Logical. Draw north arrow? Default `FALSE`.
#' @param show_crs_note Logical. Include CRS caption? Default `TRUE`.
#' @param target_crs EPSG code or `crs` object. Default `2180`.
#' @param format Output format: `"png"` (default) or `"pdf"`.
#' @param width_cm Map width in centimeters. Default `20`.
#' @param height_cm Map height in centimeters. `NULL` (default) uses
#'   `1.05 * width_cm`.
#' @param dpi Resolution in DPI for PNG export. Default `300`.
#' @param create_dir Logical. Create `output_dir` if missing? Default `TRUE`.
#' @param overwrite Logical. Overwrite existing output files? Default `FALSE`.
#' @param log_file Path to batch log CSV. Defaults to
#'   `file.path(output_dir, "utm_map_batch_log.csv")`.
#'
#' @return A `data.frame` with one row per input CSV: `file`, `status`
#'   (`"ok"`, `"partial"` when only some species maps failed, or `"error"`),
#'   `n_maps`, `n_failed`, `output_target` and `error_message`.
#' @export
utm_map_batch <- function(input_dir,
                          output_dir,
                          background = NULL,
                          by_species = FALSE,
                          lon = "longitude",
                          lat = "latitude",
                          species_col = "species",
                          category_col = NULL,
                          type = c("points", "cells", "centroids"),
                          extent_mode = c("common", "species"),
                          pad_m = 50000,
                          common_pad_m = 15000,
                          boundary = NULL,
                          grid_10k = TRUE,
                          grid_100k = TRUE,
                          scale_bar = TRUE,
                          north_arrow = FALSE,
                          show_crs_note = TRUE,
                          target_crs = 2180,
                          format = c("png", "pdf"),
                          width_cm = 20,
                          height_cm = NULL,
                          dpi = 300,
                          create_dir = TRUE,
                          overwrite = FALSE,
                          log_file = file.path(output_dir, "utm_map_batch_log.csv")) {
  .require_mapping_pkgs(need_ggspatial = isTRUE(scale_bar) || isTRUE(north_arrow))
  type <- match.arg(type)
  extent_mode <- match.arg(extent_mode)
  format <- match.arg(format)

  if (!dir.exists(input_dir)) {
    stop("Input directory not found: ", input_dir, call. = FALSE)
  }
  .ensure_dir(output_dir, create_dir)

  if (identical(
    normalizePath(input_dir, winslash = "/", mustWork = TRUE),
    normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  )) {
    stop("`output_dir` must be different from `input_dir`.", call. = FALSE)
  }

  files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE, ignore.case = TRUE)
  if (length(files) == 0L) {
    warning("No CSV files found in: ", input_dir, call. = FALSE)
    return(.batch_map_row(character(0), character(0), integer(0), integer(0), character(0), character(0)))
  }

  bg_obj <- .resolve_background(background, target_crs)
  .check_fill_conflict(bg_obj, type, category_col)

  stems <- sub("\\.csv$", "", basename(files), ignore.case = TRUE)
  slugs <- .unique_slugs(stems)

  rows <- lapply(seq_along(files), function(k) {
    f <- files[k]
    base <- slugs[k]

    tryCatch(
      {
        if (isTRUE(by_species)) {
          sp_dir <- file.path(output_dir, base)
          res_sp <- utm_map_species(
            file = f,
            species_col = species_col,
            background = bg_obj,
            lon = lon,
            lat = lat,
            category_col = category_col,
            type = type,
            extent_mode = extent_mode,
            pad_m = pad_m,
            common_pad_m = common_pad_m,
            boundary = boundary,
            grid_10k = grid_10k,
            grid_100k = grid_100k,
            scale_bar = scale_bar,
            north_arrow = north_arrow,
            show_crs_note = show_crs_note,
            target_crs = target_crs,
            output_dir = sp_dir,
            format = format,
            width_cm = width_cm,
            height_cm = height_cm,
            dpi = dpi,
            create_dir = create_dir,
            overwrite = overwrite
          )
          n_ok <- sum(res_sp$summary$status == "ok")
          n_fail <- sum(res_sp$summary$status == "error")
          status <- if (n_fail == 0L) "ok" else if (n_ok == 0L) "error" else "partial"
          msg <- if (n_fail > 0L) {
            paste0(n_fail, " species map(s) failed; see the species report in ", sp_dir)
          } else {
            NA_character_
          }
          .batch_map_row(basename(f), status, n_ok, n_fail, sp_dir, msg)
        } else {
          out_map <- file.path(output_dir, paste0(base, ".", format))
          utm_map_csv(
            file = f,
            background = bg_obj,
            lon = lon,
            lat = lat,
            category_col = category_col,
            type = type,
            boundary = boundary,
            grid_10k = grid_10k,
            grid_100k = grid_100k,
            common_pad_m = common_pad_m,
            scale_bar = scale_bar,
            north_arrow = north_arrow,
            title = stems[k],
            show_crs_note = show_crs_note,
            target_crs = target_crs,
            output = out_map,
            width_cm = width_cm,
            height_cm = height_cm,
            dpi = dpi,
            create_dir = create_dir,
            overwrite = overwrite
          )
          .batch_map_row(basename(f), "ok", 1L, 0L, out_map, NA_character_)
        }
      },
      error = function(e) {
        .batch_map_row(basename(f), "error", 0L, 0L, NA_character_, conditionMessage(e))
      }
    )
  })

  out_log <- do.call(rbind, rows)
  rownames(out_log) <- NULL

  .write_log(out_log, log_file, create_dir)

  out_log
}

#' Return path to the bundled hypsometric GeoTIFF background if present
#'
#' Looks for `extdata/podklad_hipso_2180.tif` inside the installed or source
#' `utmPL10k` package. Returns `NULL` if no bundled raster is present (unlike
#' [utm_default_boundary()], which raises an error).
#'
#' @return Character path to the GeoTIFF file or `NULL`.
#' @export
utm_default_background <- function() {
  p <- system.file("extdata", "podklad_hipso_2180.tif", package = "utmPL10k")
  if (nzchar(p) && file.exists(p)) {
    return(p)
  }
  p_dev <- file.path("inst", "extdata", "podklad_hipso_2180.tif")
  if (file.exists(p_dev)) {
    return(normalizePath(p_dev, winslash = "/", mustWork = TRUE))
  }
  NULL
}
