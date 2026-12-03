# ---- Internal CSV helpers ----------------------------------------------------

.check_csv_paths <- function(input_file, output_file, overwrite) {
  if (!is.character(input_file) || length(input_file) != 1L || !nzchar(input_file)) {
    stop("`file` must be a single non-empty file path.", call. = FALSE)
  }
  if (!file.exists(input_file)) {
    stop("Input CSV file not found: ", input_file, call. = FALSE)
  }

  if (!is.null(output_file)) {
    if (!is.character(output_file) || length(output_file) != 1L || !nzchar(output_file)) {
      stop("`output` must be NULL or a single non-empty file path.", call. = FALSE)
    }
    in_norm <- normalizePath(input_file, winslash = "/", mustWork = TRUE)
    out_norm <- normalizePath(output_file, winslash = "/", mustWork = FALSE)
    if (identical(in_norm, out_norm)) {
      stop("`output` cannot be the same file as `file` (input files are never overwritten).", call. = FALSE)
    }
    if (file.exists(output_file) && !isTRUE(overwrite)) {
      stop("Output file already exists: ", output_file, ". Set `overwrite = TRUE` to replace it.", call. = FALSE)
    }
    out_dir <- dirname(output_file)
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
  }
}

.build_issue_table <- function(issues) {
  bad <- issues[!is.na(issues)]
  if (length(bad) == 0L) {
    return(data.frame(issue = character(0), n = integer(0), stringsAsFactors = FALSE))
  }
  tab <- sort(table(bad), decreasing = TRUE)
  data.frame(
    issue = names(tab),
    n = as.integer(tab),
    stringsAsFactors = FALSE
  )
}

# ---- Public CSV API ----------------------------------------------------------

#' Convert WGS84 coordinates in a CSV file to 10 x 10 km UTM/MGRS cells
#'
#' Reads a CSV file, preserves all original columns and row order, assigns each
#' record to its 10 x 10 km UTM/MGRS cell, appends cell metadata and centroid
#' coordinates, optionally writes the result to a new CSV file, and returns
#' both the enriched table and a structured validation report.
#'
#' Appended columns: `utm_zone`, `cell_id`, `mgrs_4`, `centroid_e`, `centroid_n`,
#' `centroid_lon`, `centroid_lat`, `in_poland`, and `utm_issue`. Missing or
#' invalid records are preserved in the output with `NA` in UTM columns and a
#' diagnostic reason in `utm_issue`.
#'
#' @param file Path to the input CSV file.
#' @param lon Name of the longitude column (WGS84, decimal degrees).
#' @param lat Name of the latitude column (WGS84, decimal degrees).
#' @param output Optional path to write the output CSV file. Never overwrites
#'   the input file.
#' @param format Cell ID format: `"mgrs"` (default, e.g., `"34UBA99"`) or
#'   `"underscore"` (e.g., `"34_BA99"`).
#' @param boundary Optional `sf`/`sfc` polygon of Poland or path to a local
#'   vector file for exact `in_poland` checks.
#' @param overwrite Logical. Allow overwriting an existing `output` file?
#'   Default is `FALSE`.
#'
#' @return A list with two elements:
#'   - `data`: `data.frame` containing all original columns plus UTM columns.
#'   - `report`: list with `input_file`, `output_file`, `total_rows`,
#'     `valid_rows`, `invalid_rows`, and `issues_summary`.
#' @export
utm_from_csv <- function(file,
                         lon = "longitude",
                         lat = "latitude",
                         output = NULL,
                         format = c("mgrs", "underscore"),
                         boundary = NULL,
                         overwrite = FALSE) {
  format <- match.arg(format)
  .check_csv_paths(file, output, overwrite)

  df <- as.data.frame(
    readr::read_csv(file, show_col_types = FALSE, progress = FALSE),
    stringsAsFactors = FALSE
  )

  if (!lon %in% names(df)) {
    stop("Longitude column not found in CSV: '", lon, "'.", call. = FALSE)
  }
  if (!lat %in% names(df)) {
    stop("Latitude column not found in CSV: '", lat, "'.", call. = FALSE)
  }

  lon_num <- suppressWarnings(as.numeric(df[[lon]]))
  lat_num <- suppressWarnings(as.numeric(df[[lat]]))

  utm_res <- utm_cell(
    lon = lon_num,
    lat = lat_num,
    format = format,
    boundary = boundary,
    return_sf = FALSE
  )

  appended <- data.frame(
    utm_zone = utm_res$utm_zone,
    cell_id = utm_res$cell_id,
    mgrs_4 = utm_res$mgrs_4,
    centroid_e = utm_res$centroid_e,
    centroid_n = utm_res$centroid_n,
    centroid_lon = utm_res$centroid_lon,
    centroid_lat = utm_res$centroid_lat,
    in_poland = utm_res$in_poland,
    utm_issue = utm_res$issue,
    stringsAsFactors = FALSE
  )

  out_df <- cbind(df, appended)

  if (!is.null(output)) {
    readr::write_csv(out_df, output)
  }

  valid_n <- sum(!is.na(out_df$cell_id))
  report <- list(
    input_file = file,
    output_file = output,
    total_rows = nrow(out_df),
    valid_rows = valid_n,
    invalid_rows = nrow(out_df) - valid_n,
    issues_summary = .build_issue_table(out_df$utm_issue)
  )

  list(data = out_df, report = report)
}

#' Compute centroids for 10 x 10 km UTM/MGRS cell IDs in a CSV file
#'
#' Reads a CSV file containing cell identifiers, preserves all original columns
#' and row order, computes metric boundaries and WGS84 centroids, optionally
#' writes the result to a new CSV file, and returns both the enriched table and
#' a validation report.
#'
#' Appended columns: `normalized_id`, `utm_zone`, `e_min`, `e_max`, `n_min`,
#' `n_max`, `centroid_e`, `centroid_n`, `centroid_lon`, `centroid_lat`,
#' `utm_valid`, and `utm_issue`.
#'
#' @param file Path to the input CSV file.
#' @param cell_id Name of the column containing 10 x 10 km cell identifiers.
#' @param output Optional path to write the output CSV file.
#' @param overwrite Logical. Allow overwriting an existing `output` file?
#'   Default is `FALSE`.
#'
#' @return A list with elements `data` and `report`.
#' @export
utm_centroids_csv <- function(file,
                              cell_id = "cell_id",
                              output = NULL,
                              overwrite = FALSE) {
  .check_csv_paths(file, output, overwrite)

  df <- as.data.frame(
    readr::read_csv(file, show_col_types = FALSE, progress = FALSE),
    stringsAsFactors = FALSE
  )

  if (!cell_id %in% names(df)) {
    stop("Cell ID column not found in CSV: '", cell_id, "'.", call. = FALSE)
  }

  ctr_res <- utm_centroid(cell_id = as.character(df[[cell_id]]), return_sf = FALSE)

  appended <- data.frame(
    normalized_id = ctr_res$normalized_id,
    utm_zone = ctr_res$utm_zone,
    e_min = ctr_res$e_min,
    e_max = ctr_res$e_max,
    n_min = ctr_res$n_min,
    n_max = ctr_res$n_max,
    centroid_e = ctr_res$centroid_e,
    centroid_n = ctr_res$centroid_n,
    centroid_lon = ctr_res$centroid_lon,
    centroid_lat = ctr_res$centroid_lat,
    utm_valid = ctr_res$valid,
    utm_issue = ctr_res$issue,
    stringsAsFactors = FALSE
  )

  out_df <- cbind(df, appended)

  if (!is.null(output)) {
    readr::write_csv(out_df, output)
  }

  valid_n <- sum(out_df$utm_valid, na.rm = TRUE)
  report <- list(
    input_file = file,
    output_file = output,
    total_rows = nrow(out_df),
    valid_rows = valid_n,
    invalid_rows = nrow(out_df) - valid_n,
    issues_summary = .build_issue_table(out_df$utm_issue)
  )

  list(data = out_df, report = report)
}

#' Batch-process all CSV files in a directory
#'
#' Processes every `.csv` file in `input_dir` using either [utm_from_csv()]
#' (`mode = "coords"`) or [utm_centroids_csv()] (`mode = "cells"`), saves
#' enriched files into `output_dir`, continues if an individual file fails, and
#' writes a summary log CSV.
#'
#' @param input_dir Directory containing input `.csv` files.
#' @param output_dir Directory where processed `.csv` files will be saved. Must
#'   be different from `input_dir` to guarantee input files are never modified.
#' @param mode Processing mode: `"coords"` (default) or `"cells"`.
#' @param lon Name of longitude column (used when `mode = "coords"`).
#' @param lat Name of latitude column (used when `mode = "coords"`).
#' @param cell_id Name of cell ID column (used when `mode = "cells"`).
#' @param format Cell ID format (`"mgrs"` or `"underscore"`, used when
#'   `mode = "coords"`).
#' @param boundary Optional Poland boundary polygon (`sf`/`sfc` or local path).
#' @param suffix Suffix appended before `.csv` for output filenames. Default is
#'   `"_utm"`.
#' @param log_file Optional path to write the batch summary CSV. Defaults to
#'   `file.path(output_dir, "utm_batch_log.csv")`.
#' @param overwrite Logical. Allow overwriting existing files in `output_dir`?
#'   Default is `FALSE`.
#'
#' @return A `data.frame` summarizing processing status, row counts, and errors
#'   for each file.
#' @export
utm_batch <- function(input_dir,
                      output_dir,
                      mode = c("coords", "cells"),
                      lon = "longitude",
                      lat = "latitude",
                      cell_id = "cell_id",
                      format = c("mgrs", "underscore"),
                      boundary = NULL,
                      suffix = "_utm",
                      log_file = file.path(output_dir, "utm_batch_log.csv"),
                      overwrite = FALSE) {
  mode <- match.arg(mode)
  format <- match.arg(format)

  if (!dir.exists(input_dir)) {
    stop("Input directory not found: ", input_dir, call. = FALSE)
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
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
      output_file = character(0),
      status = character(0),
      total_rows = integer(0),
      valid_rows = integer(0),
      invalid_rows = integer(0),
      error_message = character(0),
      stringsAsFactors = FALSE
    ))
  }

  rows <- lapply(files, function(f) {
    base <- sub("\\.csv$", "", basename(f), ignore.case = TRUE)
    out_f <- file.path(output_dir, paste0(base, suffix, ".csv"))

    tryCatch(
      {
        res <- if (mode == "coords") {
          utm_from_csv(
            file = f, lon = lon, lat = lat, output = out_f,
            format = format, boundary = boundary, overwrite = overwrite
          )
        } else {
          utm_centroids_csv(
            file = f, cell_id = cell_id, output = out_f, overwrite = overwrite
          )
        }

        data.frame(
          file = basename(f),
          output_file = out_f,
          status = "ok",
          total_rows = res$report$total_rows,
          valid_rows = res$report$valid_rows,
          invalid_rows = res$report$invalid_rows,
          error_message = NA_character_,
          stringsAsFactors = FALSE
        )
      },
      error = function(e) {
        data.frame(
          file = basename(f),
          output_file = out_f,
          status = "error",
          total_rows = NA_integer_,
          valid_rows = NA_integer_,
          invalid_rows = NA_integer_,
          error_message = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )
  })

  summary_df <- do.call(rbind, rows)
  rownames(summary_df) <- NULL

  if (!is.null(log_file)) {
    readr::write_csv(summary_df, log_file)
  }

  summary_df
}
