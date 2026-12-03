# ---- Internal mapping helpers ------------------------------------------------

.utm_grid_cache <- new.env(parent = emptyenv())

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

.get_grids_for_map <- function(bnd_geom, target_crs = 2180) {
  bnd_use <- if (!is.null(bnd_geom)) {
    sf::st_transform(bnd_geom, target_crs)
  } else {
    utm_read_boundary(target_crs = target_crs)
  }

  bb_key <- paste(round(as.numeric(sf::st_bbox(bnd_use)), 1), collapse = "_")
  crs_key <- as.character(sf::st_crs(target_crs)$epsg)
  cache_key <- paste0(crs_key, "_", nrow(bnd_use), "_", bb_key)

  if (exists(cache_key, envir = .utm_grid_cache, inherits = FALSE)) {
    return(get(cache_key, envir = .utm_grid_cache, inherits = FALSE))
  }

  g10 <- utm_grid(boundary = bnd_use, clip = TRUE, target_crs = target_crs)
  if (nrow(g10) == 0L) {
    res <- list(grid_10k = g10, grid_100k = g10)
    assign(cache_key, res, envir = .utm_grid_cache)
    return(res)
  }

  grp <- if ("utm_zone" %in% names(g10)) {
    paste0(g10$utm_zone, "_", g10$grid_100k)
  } else {
    as.character(g10$grid_100k)
  }

  parts <- split(sf::st_geometry(g10), grp)
  geoms <- do.call(
    c,
    lapply(parts, function(g) sf::st_make_valid(sf::st_union(g)))
  )

  first_idx <- match(names(parts), grp)
  g100 <- sf::st_sf(
    grid_100k = g10$grid_100k[first_idx],
    utm_zone = if ("utm_zone" %in% names(g10)) g10$utm_zone[first_idx] else NA_character_,
    geometry = geoms
  )

  bnd_u <- sf::st_union(sf::st_make_valid(bnd_use))
  g100 <- suppressWarnings(sf::st_intersection(g100, bnd_u))

  res <- list(grid_10k = g10, grid_100k = g100)
  assign(cache_key, res, envir = .utm_grid_cache)
  res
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

  out_dir <- dirname(target_path)
  if (!dir.exists(out_dir)) {
    if (isTRUE(create_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    } else {
      stop("Output directory does not exist: ", out_dir, ". Set `create_dir = TRUE` to create it.", call. = FALSE)
    }
  }

  if (file.exists(target_path) && !isTRUE(overwrite)) {
    stop("Output map file already exists: ", target_path, ". Set `overwrite = TRUE` to replace it.", call. = FALSE)
  }

  ext <- tolower(tools::file_ext(target_path))
  if (!ext %in% c("png", "pdf")) {
    stop("Unsupported output format '.", ext, "'. Please use '.png' or '.pdf'.", call. = FALSE)
  }

  if (ext == "png") {
    use_ragg <- requireNamespace("ragg", quietly = TRUE)
    if (use_ragg) {
      ggplot2::ggsave(
        filename = target_path,
        plot = plot_obj,
        width = width_cm,
        height = height_cm,
        units = "cm",
        dpi = dpi,
        bg = "white",
        device = ragg::agg_png
      )
    } else {
      ggplot2::ggsave(
        filename = target_path,
        plot = plot_obj,
        width = width_cm,
        height = height_cm,
        units = "cm",
        dpi = dpi,
        bg = "white"
      )
    }
  } else {
    ggplot2::ggsave(
      filename = target_path,
      plot = plot_obj,
      width = width_cm,
      height = height_cm,
      units = "cm",
      bg = "white",
      device = grDevices::cairo_pdf
    )
  }

  target_path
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
#' single-band numeric elevation rasters.
#'
#' @param path Path to a local GeoTIFF file (e.g., `"PODKLAD_HIPSO_2180.tif"`).
#' @param target_crs EPSG code or `crs` object for the map background. Defaults
#'   to `2180`.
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
      "Background GeoTIFF CRS does not match target CRS (EPSG:", target_crs, "). ",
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

  if (nl >= 3L) {
    if (nl >= 4L) {
      alpha <- terra::clamp(r[[4]] / 255, 0, 1)
      rgb_r <- terra::clamp(round(r[[1:3]] * alpha + 255 * (1 - alpha)), 0, 255)
    } else {
      rgb_r <- terra::clamp(round(r[[1:3]]), 0, 255)
    }
    rgb_r <- terra::ifel(is.na(rgb_r), 255, rgb_r)

    if (!is.null(max_width_px) && is.numeric(max_width_px) && max_width_px > 0 && terra::ncol(rgb_r) > max_width_px) {
      scale_f <- max_width_px / terra::ncol(rgb_r)
      tmpl <- terra::rast(
        terra::ext(rgb_r),
        ncols = as.integer(round(max_width_px)),
        nrows = max(1L, as.integer(round(terra::nrow(rgb_r) * scale_f))),
        crs = terra::crs(rgb_r)
      )
      rgb_r <- terra::resample(rgb_r, tmpl, method = "bilinear")
      rgb_r <- terra::ifel(is.na(rgb_r), 255, terra::clamp(round(rgb_r), 0, 255))
    }

    nr <- terra::nrow(rgb_r)
    nc <- terra::ncol(rgb_r)

    r_v <- terra::values(rgb_r[[1]], mat = FALSE)
    g_v <- terra::values(rgb_r[[2]], mat = FALSE)
    b_v <- terra::values(rgb_r[[3]], mat = FALSE)

    hex_v <- grDevices::rgb(
      red = r_v,
      green = g_v,
      blue = b_v,
      maxColorValue = 255
    )
    hex_m <- matrix(hex_v, nrow = nr, ncol = nc, byrow = TRUE)

    ext_vec <- unname(as.vector(terra::ext(rgb_r)))
    rast_img <- grDevices::as.raster(hex_m)

    out <- list(
      source_file = path,
      crs = sf::st_crs(target_crs),
      bbox = c(xmin = ext_vec[1], ymin = ext_vec[3], xmax = ext_vec[2], ymax = ext_vec[4]),
      resolution = res_vals,
      n_layers = nl,
      mode = "rgb",
      raster_rgb = rast_img,
      elev_df = NULL
    )
    class(out) <- "utm_background"
    return(out)
  }

  # Single-band hypsometric raster (elevation values)
  vals <- terra::values(r[[1]], mat = FALSE)
  if (all(is.na(vals) | !is.finite(vals))) {
    stop("Single-band elevation GeoTIFF contains only NA or non-finite values: ", path, call. = FALSE)
  }

  if (!is.null(max_width_px) && is.numeric(max_width_px) && max_width_px > 0 && terra::ncol(r) > max_width_px) {
    scale_f <- max_width_px / terra::ncol(r)
    tmpl <- terra::rast(
      terra::ext(r),
      ncols = as.integer(round(max_width_px)),
      nrows = max(1L, as.integer(round(terra::nrow(r) * scale_f))),
      crs = terra::crs(r)
    )
    r <- terra::resample(r, tmpl, method = "bilinear")
  }

  ext_vec <- unname(as.vector(terra::ext(r)))
  df_xy <- terra::as.data.frame(r[[1]], xy = TRUE, na.rm = TRUE)
  names(df_xy) <- c("x", "y", "elevation")

  out <- list(
    source_file = path,
    crs = sf::st_crs(target_crs),
    bbox = c(xmin = ext_vec[1], ymin = ext_vec[3], xmax = ext_vec[2], ymax = ext_vec[4]),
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
#' @param file Path to the input CSV file.
#' @param background Optional path to a local GeoTIFF file or an object
#'   created by [utm_prepare_background()]. If `NULL`, no raster background is
#'   drawn.
#' @param lon Name of longitude column (WGS84, decimal degrees).
#' @param lat Name of latitude column (WGS84, decimal degrees).
#' @param species_col Optional column name with species names (used for default
#'   title/caption or filtering via `species`).
#' @param category_col Optional column name used to color points/cells by
#'   category (e.g., data source or habitat).
#' @param species Optional character string to filter records to a single species
#'   from `species_col`.
#' @param type Map display type: `"points"` (default, exact coordinates),
#'   `"cells"` (occupied full 10 x 10 km squares), or `"centroids"` (dots
#'   centered in occupied 10 x 10 km squares).
#' @param boundary Optional `sf`/`sfc` polygon or local vector file for Poland
#'   outline.
#' @param grid_10k Logical. Draw 10 x 10 km UTM grid lines? Default is `TRUE`.
#' @param grid_100k Logical. Draw bold 100 x 100 km UTM grid lines? Default is
#'   `TRUE`.
#' @param common_pad_m Margin buffer in meters around the boundary/background
#'   extent. Default is `15000`.
#' @param scale_bar Logical. Draw a metric scale bar? Default is `TRUE`.
#' @param north_arrow Logical. Draw a north arrow? Default is `FALSE`.
#' @param title Optional map title.
#' @param source_note Optional source caption text.
#' @param show_crs_note Logical. Include CRS caption (`EPSG:2180`)? Default is
#'   `TRUE`.
#' @param target_crs EPSG code or `crs` object for the map. Defaults to `2180`.
#' @param output Optional output file path (`.png` or `.pdf`).
#' @param output_dir Optional output directory when `filename` is supplied.
#' @param filename Optional output filename when `output` is `NULL`.
#' @param width_cm Map width in centimeters. Default is `20`.
#' @param height_cm Map height in centimeters (`NULL` computes aspect-matched
#'   height).
#' @param dpi Resolution in DPI for PNG export. Default is `300`.
#' @param create_dir Logical. Create output directory if missing? Default `TRUE`.
#' @param overwrite Logical. Overwrite existing output map file? Default `FALSE`.
#'
#' @return A list with elements `plot` (`ggplot` object), `data` (processed
#'   `data.frame` with UTM columns), `report` (validation/mapping summary), and
#'   `saved_file` (path or `NULL`).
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

  res_csv <- utm_from_csv(file = file, lon = lon, lat = lat, boundary = boundary)
  df <- res_csv$data

  if (!is.null(species_col)) {
    if (!species_col %in% names(df)) {
      stop("Species column not found in CSV: '", species_col, "'.", call. = FALSE)
    }
    if (!is.null(species)) {
      df <- df[!is.na(df[[species_col]]) & df[[species_col]] == species, , drop = FALSE]
    }
  }

  if (!is.null(category_col) && !category_col %in% names(df)) {
    stop("Category column not found in CSV: '", category_col, "'.", call. = FALSE)
  }

  valid_mask <- !is.na(df$cell_id) & !is.na(df$utm_zone) & is.finite(df[[lon]]) & is.finite(df[[lat]])
  valid_df <- df[valid_mask, , drop = FALSE]

  if (nrow(valid_df) == 0L) {
    stop("No valid georeferenced records remaining to plot after validation/filtering.", call. = FALSE)
  }

  bg_obj <- NULL
  if (!is.null(background)) {
    bg_obj <- if (inherits(background, "utm_background")) {
      background
    } else {
      utm_prepare_background(background, target_crs = target_crs)
    }
  }

  pts_sf <- sf::st_as_sf(
    valid_df,
    coords = c(lon, lat),
    crs = 4326,
    remove = FALSE
  )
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
    cells_sf <- merge(cells_sf, cell_cat, by = "cell_id", all.x = TRUE)
  }

  p <- ggplot2::ggplot()

  if (!is.null(bg_obj)) {
    if (identical(bg_obj$mode, "rgb")) {
      p <- p + ggplot2::annotation_raster(
        bg_obj$raster_rgb,
        xmin = bg_obj$bbox["xmin"],
        xmax = bg_obj$bbox["xmax"],
        ymin = bg_obj$bbox["ymin"],
        ymax = bg_obj$bbox["ymax"],
        interpolate = TRUE
      )
    } else {
      p <- p + ggplot2::geom_raster(
        data = bg_obj$elev_df,
        ggplot2::aes(x = .data$x, y = .data$y, fill = .data$elevation)
      ) +
        ggplot2::scale_fill_viridis_c(option = "G", name = "Elevation (m)")
    }
  }

  bnd_geom <- .resolve_boundary(boundary)
  if (!is.null(bnd_geom)) {
    bnd_geom <- sf::st_transform(bnd_geom, target_crs)
  }

  if (isTRUE(grid_10k) || isTRUE(grid_100k)) {
    grids <- .get_grids_for_map(bnd_geom = bnd_geom, target_crs = target_crs)
    if (isTRUE(grid_10k) && nrow(grids$grid_10k) > 0L) {
      p <- p + ggplot2::geom_sf(
        data = grids$grid_10k,
        fill = NA,
        colour = "#1F2937",
        linewidth = 0.05,
        alpha = 0.16
      )
    }
    if (isTRUE(grid_100k) && nrow(grids$grid_100k) > 0L) {
      p <- p + ggplot2::geom_sf(
        data = grids$grid_100k,
        fill = NA,
        colour = "#111827",
        linewidth = 0.28,
        alpha = 0.70
      )
    }
  }

  if (!is.null(bnd_geom)) {
    p <- p + ggplot2::geom_sf(
      data = bnd_geom,
      fill = NA,
      colour = "#111827",
      linewidth = 0.30
    )
  }

  if (type == "cells") {
    if (!is.null(category_col)) {
      p <- p + ggplot2::geom_sf(
        data = cells_sf,
        ggplot2::aes(fill = .data[[category_col]]),
        colour = "#111827",
        alpha = 0.65,
        linewidth = 0.35
      )
    } else {
      p <- p + ggplot2::geom_sf(
        data = cells_sf,
        fill = "#2C5F2D",
        colour = "#111827",
        alpha = 0.55,
        linewidth = 0.35
      )
    }
  } else if (type == "centroids") {
    cent_pts_sf <- suppressWarnings(sf::st_centroid(cells_sf))
    if (!is.null(category_col)) {
      p <- p + ggplot2::geom_sf(
        data = cent_pts_sf,
        ggplot2::aes(fill = .data[[category_col]]),
        colour = "#111827",
        shape = 21,
        size = 2.4,
        stroke = 0.45
      )
    } else {
      p <- p + ggplot2::geom_sf(
        data = cent_pts_sf,
        colour = "#111827",
        fill = "#C83228",
        shape = 21,
        size = 2.4,
        stroke = 0.45
      )
    }
  } else {
    if (!is.null(category_col)) {
      p <- p + ggplot2::geom_sf(
        data = pts_sf,
        ggplot2::aes(colour = .data[[category_col]]),
        size = 2.2,
        alpha = 0.9
      )
    } else {
      p <- p + ggplot2::geom_sf(
        data = pts_sf,
        colour = "#111827",
        fill = "#C83228",
        shape = 21,
        size = 2.3,
        stroke = 0.45
      )
    }
  }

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

  map_title <- title
  if (is.null(map_title) && !is.null(species)) {
    map_title <- species
  }

  caption_parts <- character(0)
  if (!is.null(source_note) && nzchar(source_note)) caption_parts <- c(caption_parts, source_note)
  if (isTRUE(show_crs_note)) caption_parts <- c(caption_parts, paste0("CRS: EPSG:", sf::st_crs(target_crs)$epsg))
  caption_txt <- if (length(caption_parts) > 0L) paste(caption_parts, collapse = " | ") else NULL

  p <- .apply_map_extent(
    p = p,
    bg_obj = bg_obj,
    bnd_geom = bnd_geom,
    pts_sf = pts_sf,
    cells_sf = cells_sf,
    target_crs = target_crs,
    extent_mode = "common",
    common_pad_m = common_pad_m
  ) +
    ggplot2::labs(title = map_title, caption = caption_txt, x = NULL, y = NULL) +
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

  map_report <- res_csv$report
  map_report$plotted_rows <- nrow(valid_df)
  map_report$occupied_cells <- length(unique(valid_df$cell_id))
  map_report$map_type <- type

  list(
    plot = p,
    data = df,
    report = map_report,
    saved_file = saved_path
  )
}

# ---- Species & Batch Mapping Helpers -----------------------------------------

.sanitize_slug <- function(x) {
  s <- gsub("[^A-Za-z0-9]+", "_", trimws(as.character(x)))
  s <- gsub("^_+|_+$", "", s)
  if (!nzchar(s)) "unknown" else s
}

.apply_map_extent <- function(p,
                              bg_obj,
                              bnd_geom,
                              pts_sf,
                              cells_sf,
                              target_crs,
                              extent_mode = c("common", "species"),
                              pad_m = 50000,
                              common_pad_m = 15000) {
  extent_mode <- match.arg(extent_mode)

  if (extent_mode == "common") {
    if (!is.null(bnd_geom)) {
      bb <- as.numeric(sf::st_bbox(sf::st_transform(bnd_geom, target_crs)))
      if (!is.null(bg_obj)) {
        bb <- c(
          min(bb[1], bg_obj$bbox["xmin"]),
          min(bb[2], bg_obj$bbox["ymin"]),
          max(bb[3], bg_obj$bbox["xmax"]),
          max(bb[4], bg_obj$bbox["ymax"])
        )
      }
      return(p + ggplot2::coord_sf(
        crs = sf::st_crs(target_crs),
        datum = NA,
        expand = FALSE,
        xlim = c(bb[1] - common_pad_m, bb[3] + common_pad_m),
        ylim = c(bb[2] - common_pad_m, bb[4] + common_pad_m)
      ))
    }
    if (!is.null(bg_obj)) {
      return(p + ggplot2::coord_sf(
        crs = sf::st_crs(target_crs),
        datum = NA,
        expand = FALSE,
        xlim = c(bg_obj$bbox["xmin"] - common_pad_m, bg_obj$bbox["xmax"] + common_pad_m),
        ylim = c(bg_obj$bbox["ymin"] - common_pad_m, bg_obj$bbox["ymax"] + common_pad_m)
      ))
    }
  }

  # Species-fitted extent
  src_obj <- if (nrow(pts_sf) > 0L) pts_sf else cells_sf
  bb <- as.numeric(sf::st_bbox(src_obj))
  if (length(bb) == 4L && all(is.finite(bb))) {
    p + ggplot2::coord_sf(
      crs = sf::st_crs(target_crs),
      datum = NA,
      xlim = c(bb[1] - pad_m, bb[3] + pad_m),
      ylim = c(bb[2] - pad_m, bb[4] + pad_m)
    )
  } else {
    p + ggplot2::coord_sf(crs = sf::st_crs(target_crs), datum = NA)
  }
}

# ---- Public Species & Batch Mapping API --------------------------------------

#' Generate separate distribution maps for each species in a CSV file
#'
#' Reads a CSV file once, validates coordinates and assigns 10 x 10 km UTM/MGRS
#' cells, prepares the hypsometric GeoTIFF background once (if provided), and
#' generates a map for each species in `species_col`. Continues if an individual
#' species fails and writes a skipped-records/species report CSV.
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
#' @param height_cm Map height in centimeters (`NULL` computes aspect-matched
#'   height).
#' @param dpi Resolution in DPI for PNG export. Default `300`.
#' @param create_dir Logical. Create `output_dir` if missing? Default `TRUE`.
#' @param overwrite Logical. Overwrite existing map files? Default `FALSE`.
#' @param report_file Path for the skipped/summary report CSV. Defaults to
#'   `file.path(output_dir, "utm_map_species_report.csv")` when `output_dir` is
#'   provided.
#'
#' @return A list with elements `plots` (named list of `ggplot` objects),
#'   `summary` (`data.frame` per species), and `report_file` (path or `NULL`).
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

  res_csv <- utm_from_csv(file = file, lon = lon, lat = lat, boundary = boundary)
  df <- res_csv$data

  if (!species_col %in% names(df)) {
    stop("Species column not found in CSV: '", species_col, "'.", call. = FALSE)
  }
  if (!is.null(category_col) && !category_col %in% names(df)) {
    stop("Category column not found in CSV: '", category_col, "'.", call. = FALSE)
  }

  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      if (isTRUE(create_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      } else {
        stop("Output directory does not exist: ", output_dir, ". Set `create_dir = TRUE` to create it.", call. = FALSE)
      }
    }
  }

  bg_obj <- NULL
  if (!is.null(background)) {
    bg_obj <- if (inherits(background, "utm_background")) {
      background
    } else {
      utm_prepare_background(background, target_crs = target_crs)
    }
  }

  bnd_geom <- .resolve_boundary(boundary)
  if (!is.null(bnd_geom)) {
    bnd_geom <- sf::st_transform(bnd_geom, target_crs)
  }

  grids <- if (isTRUE(grid_10k) || isTRUE(grid_100k)) {
    .get_grids_for_map(bnd_geom = bnd_geom, target_crs = target_crs)
  } else {
    NULL
  }

  sp_raw <- as.character(df[[species_col]])
  sp_clean <- trimws(sp_raw)
  sp_clean[is.na(sp_clean) | !nzchar(sp_clean)] <- NA_character_

  target_species <- if (!is.null(species)) {
    unique(as.character(species))
  } else {
    unique(stats::na.omit(sp_clean))
  }

  if (length(target_species) == 0L) {
    stop("No species found to generate maps.", call. = FALSE)
  }

  plots_list <- vector("list", length(target_species))
  names(plots_list) <- target_species
  summary_rows <- vector("list", length(target_species))

  caption_parts <- character(0)
  if (!is.null(source_note) && nzchar(source_note)) caption_parts <- c(caption_parts, source_note)
  if (isTRUE(show_crs_note)) caption_parts <- c(caption_parts, paste0("CRS: EPSG:", sf::st_crs(target_crs)$epsg))
  caption_txt <- if (length(caption_parts) > 0L) paste(caption_parts, collapse = " | ") else NULL

  for (i in seq_along(target_species)) {
    sp_name <- target_species[i]
    sub_all <- df[!is.na(sp_clean) & sp_clean == sp_name, , drop = FALSE]
    n_total <- nrow(sub_all)
    valid_mask <- !is.na(sub_all$cell_id) & !is.na(sub_all$utm_zone) &
      is.finite(sub_all[[lon]]) & is.finite(sub_all[[lat]])
    sub_valid <- sub_all[valid_mask, , drop = FALSE]
    n_skipped <- n_total - nrow(sub_valid)

    out_path <- if (!is.null(output_dir)) {
      file.path(output_dir, paste0(.sanitize_slug(sp_name), ".", format))
    } else {
      NULL
    }

    res_sp <- tryCatch(
      {
        if (nrow(sub_valid) == 0L) {
          stop("No valid georeferenced records for species '", sp_name, "'.", call. = FALSE)
        }

        pts_sf <- sf::st_as_sf(sub_valid, coords = c(lon, lat), crs = 4326, remove = FALSE)
        pts_sf <- sf::st_transform(pts_sf, target_crs)

        cells_sf <- utm_centroid(unique(sub_valid$cell_id), return_sf = TRUE, target_crs = target_crs)
        cells_sf <- cells_sf[cells_sf$valid, , drop = FALSE]

        if (!is.null(category_col)) {
          cell_cat <- stats::aggregate(
            sub_valid[[category_col]],
            by = list(cell_id = sub_valid$cell_id),
            FUN = function(x) names(sort(table(x), decreasing = TRUE))[1]
          )
          names(cell_cat)[2] <- category_col
          cells_sf <- merge(cells_sf, cell_cat, by = "cell_id", all.x = TRUE)
        }

        p <- ggplot2::ggplot()

        if (!is.null(bg_obj)) {
          if (identical(bg_obj$mode, "rgb")) {
            p <- p + ggplot2::annotation_raster(
              bg_obj$raster_rgb,
              xmin = bg_obj$bbox["xmin"],
              xmax = bg_obj$bbox["xmax"],
              ymin = bg_obj$bbox["ymin"],
              ymax = bg_obj$bbox["ymax"],
              interpolate = TRUE
            )
          } else {
            p <- p + ggplot2::geom_raster(
              data = bg_obj$elev_df,
              ggplot2::aes(x = .data$x, y = .data$y, fill = .data$elevation)
            ) +
              ggplot2::scale_fill_viridis_c(option = "G", name = "Elevation (m)")
          }
        }

        if (isTRUE(grid_10k) && !is.null(grids) && nrow(grids$grid_10k) > 0L) {
          p <- p + ggplot2::geom_sf(
            data = grids$grid_10k,
            fill = NA,
            colour = "#1F2937",
            linewidth = 0.05,
            alpha = 0.16
          )
        }

        if (isTRUE(grid_100k) && !is.null(grids) && nrow(grids$grid_100k) > 0L) {
          p <- p + ggplot2::geom_sf(
            data = grids$grid_100k,
            fill = NA,
            colour = "#111827",
            linewidth = 0.28,
            alpha = 0.70
          )
        }

        if (!is.null(bnd_geom)) {
          p <- p + ggplot2::geom_sf(data = bnd_geom, fill = NA, colour = "#111827", linewidth = 0.30)
        }

        if (type == "cells") {
          if (!is.null(category_col)) {
            p <- p + ggplot2::geom_sf(
              data = cells_sf,
              ggplot2::aes(fill = .data[[category_col]]),
              colour = "#111827", alpha = 0.65, linewidth = 0.35
            )
          } else {
            p <- p + ggplot2::geom_sf(
              data = cells_sf,
              fill = "#2C5F2D", colour = "#111827", alpha = 0.55, linewidth = 0.35
            )
          }
        } else if (type == "centroids") {
          cent_pts_sf <- suppressWarnings(sf::st_centroid(cells_sf))
          if (!is.null(category_col)) {
            p <- p + ggplot2::geom_sf(
              data = cent_pts_sf,
              ggplot2::aes(fill = .data[[category_col]]),
              colour = "#111827", shape = 21, size = 2.4, stroke = 0.45
            )
          } else {
            p <- p + ggplot2::geom_sf(
              data = cent_pts_sf,
              colour = "#111827", fill = "#C83228", shape = 21, size = 2.4, stroke = 0.45
            )
          }
        } else {
          if (!is.null(category_col)) {
            p <- p + ggplot2::geom_sf(
              data = pts_sf,
              ggplot2::aes(colour = .data[[category_col]]),
              size = 2.2, alpha = 0.9
            )
          } else {
            p <- p + ggplot2::geom_sf(
              data = pts_sf,
              colour = "#111827", fill = "#C83228", shape = 21, size = 2.3, stroke = 0.45
            )
          }
        }

        if (isTRUE(scale_bar)) {
          p <- p + ggspatial::annotation_scale(location = "bl", width_hint = 0.2, text_cex = 0.75)
        }
        if (isTRUE(north_arrow)) {
          p <- p + ggspatial::annotation_north_arrow(
            location = "tr", which_north = "true",
            style = ggspatial::north_arrow_fancy_orienteering
          )
        }

        p <- .apply_map_extent(
          p = p,
          bg_obj = bg_obj,
          bnd_geom = bnd_geom,
          pts_sf = pts_sf,
          cells_sf = cells_sf,
          target_crs = target_crs,
          extent_mode = extent_mode,
          pad_m = pad_m,
          common_pad_m = common_pad_m
        ) +
          ggplot2::labs(title = sp_name, caption = caption_txt, x = NULL, y = NULL) +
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

        saved_p <- .save_map_plot(
          plot_obj = p,
          output = out_path,
          width_cm = width_cm,
          height_cm = height_cm,
          dpi = dpi,
          create_dir = create_dir,
          overwrite = overwrite
        )

        plots_list[[i]] <- p
        data.frame(
          species = sp_name,
          status = "ok",
          total_records = n_total,
          plotted_records = nrow(sub_valid),
          skipped_records = n_skipped,
          occupied_cells = length(unique(sub_valid$cell_id)),
          output_file = if (is.null(saved_p)) NA_character_ else saved_p,
          error_message = NA_character_,
          stringsAsFactors = FALSE
        )
      },
      error = function(e) {
        plots_list[[i]] <<- NULL
        data.frame(
          species = sp_name,
          status = "error",
          total_records = n_total,
          plotted_records = nrow(sub_valid),
          skipped_records = n_skipped,
          occupied_cells = length(unique(stats::na.omit(sub_valid$cell_id))),
          output_file = if (is.null(out_path)) NA_character_ else out_path,
          error_message = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )

    summary_rows[[i]] <- res_sp
  }

  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL

  if (!is.null(report_file)) {
    out_r_dir <- dirname(report_file)
    if (!dir.exists(out_r_dir) && isTRUE(create_dir)) {
      dir.create(out_r_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (dir.exists(out_r_dir)) {
      readr::write_csv(summary_df, report_file)
    }
  }

  list(
    plots = plots_list,
    summary = summary_df,
    report_file = report_file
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
#' @param extent_mode Extent mode: `"common"` or `"species"`.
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
#' @param height_cm Map height in centimeters (`NULL` computes aspect-matched
#'   height).
#' @param dpi Resolution in DPI for PNG export. Default `300`.
#' @param create_dir Logical. Create `output_dir` if missing? Default `TRUE`.
#' @param overwrite Logical. Overwrite existing output files? Default `FALSE`.
#' @param log_file Path to batch log CSV. Defaults to
#'   `file.path(output_dir, "utm_map_batch_log.csv")`.
#'
#' @return A `data.frame` summarizing processing status and output paths for
#'   each input CSV file.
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

  if (!dir.exists(output_dir)) {
    if (isTRUE(create_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    } else {
      stop("Output directory does not exist: ", output_dir, ". Set `create_dir = TRUE` to create it.", call. = FALSE)
    }
  }

  if (identical(
    normalizePath(input_dir, winslash = "/", mustWork = TRUE),
    normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  )) {
    stop("`output_dir` must be different from `input_dir`.", call. = FALSE)
  }

  files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE, ignore.case = TRUE)
  if (length(files) == 0L) {
    warning("No CSV files found in: ", input_dir, call. = FALSE)
    return(data.frame(
      file = character(0),
      status = character(0),
      n_maps = integer(0),
      output_target = character(0),
      error_message = character(0),
      stringsAsFactors = FALSE
    ))
  }

  bg_obj <- NULL
  if (!is.null(background)) {
    bg_obj <- if (inherits(background, "utm_background")) {
      background
    } else {
      utm_prepare_background(background, target_crs = target_crs)
    }
  }

  rows <- lapply(files, function(f) {
    base <- .sanitize_slug(sub("\\.csv$", "", basename(f), ignore.case = TRUE))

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
          n_ok <- sum(res_sp$summary$status == "ok", na.rm = TRUE)
          data.frame(
            file = basename(f),
            status = "ok",
            n_maps = as.integer(n_ok),
            output_target = sp_dir,
            error_message = NA_character_,
            stringsAsFactors = FALSE
          )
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
            title = sub("\\.csv$", "", basename(f), ignore.case = TRUE),
            show_crs_note = show_crs_note,
            target_crs = target_crs,
            output = out_map,
            width_cm = width_cm,
            height_cm = height_cm,
            dpi = dpi,
            create_dir = create_dir,
            overwrite = overwrite
          )
          data.frame(
            file = basename(f),
            status = "ok",
            n_maps = 1L,
            output_target = out_map,
            error_message = NA_character_,
            stringsAsFactors = FALSE
          )
        }
      },
      error = function(e) {
        data.frame(
          file = basename(f),
          status = "error",
          n_maps = 0L,
          output_target = NA_character_,
          error_message = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )
  })

  out_log <- do.call(rbind, rows)
  rownames(out_log) <- NULL

  if (!is.null(log_file)) {
    out_l_dir <- dirname(log_file)
    if (!dir.exists(out_l_dir) && isTRUE(create_dir)) {
      dir.create(out_l_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (dir.exists(out_l_dir)) {
      readr::write_csv(out_log, log_file)
    }
  }

  out_log
}

#' Return path to the bundled hypsometric GeoTIFF background if present
#'
#' Looks for `extdata/podklad_hipso_2180.tif` inside the installed or source
#' `utmPL10k` package. Returns `NULL` if no bundled raster is present.
#'
#' @return Character path to the GeoTIFF file or `NULL`.
#' @export
utm_default_background <- function() {
  p <- system.file("extdata/podklad_hipso_2180.tif", package = "utmPL10k")
  if (nzchar(p) && file.exists(p)) {
    return(p)
  }
  p_dev <- file.path("inst", "extdata", "podklad_hipso_2180.tif")
  if (file.exists(p_dev)) {
    return(normalizePath(p_dev, winslash = "/", mustWork = TRUE))
  }
  NULL
}
