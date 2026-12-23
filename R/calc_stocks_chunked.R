#' CSV without list-columns, in the format used elsewhere (separator ';')
#' @importFrom utils write.table
#' @noRd
#'
write_csv_no_lists <- function(x, path) {
  x <- x[, !vapply(x, is.list, logical(1)), drop = FALSE]

  write.table(x, file = path, row.names = FALSE, na = "", sep = ";", dec = ".")
} # End of 'write_csv_no_lists()'


#' Combine the chunk files of `calc_stocks_chunked()`
#'
#' Can be run on its own, e.g. after a restart.
#'
#' @inheritParams calc_stocks_chunked
#' @param n_chunks Expected number of chunks; `NULL` takes it from the chunk
#'   plan.
#' @return The combined output (invisibly); also written to
#'   `<out_dir>/<name>.csv` and `<name>.rds`.
#' @family stock calculation
#' @importFrom dplyr bind_rows
#' @export
#' @examples
#' \dontrun{
#' # After an interrupted calc_stocks_chunked() run
#' stocks <- combine_stock_chunks(out_dir = "output/stocks/", name = "stocks")
#' }
#'
combine_stock_chunks <- function(out_dir, name = "stocks", n_chunks = NULL) {
  if (is.null(n_chunks)) {
    n_chunks <- max(
      readRDS(file.path(
        out_dir,
        "chunks",
        paste0(name, "_chunk_plan.rds")
      ))$chunk
    )
  }

  files <- file.path(
    out_dir,
    "chunks",
    sprintf("%s_chunk_%02d.rds", name, seq_len(n_chunks))
  )
  present <- file.exists(files)

  if (!any(present)) {
    rlang::abort("No finished chunks found to combine.")
  }

  if (!all(present)) {
    rlang::warn(c(
      "Combining without chunk(s):",
      "x" = paste(which(!present), collapse = ", ")
    ))
  }

  out <- dplyr::bind_rows(lapply(files[present], readRDS))

  saveRDS(out, file.path(out_dir, paste0(name, ".rds")))

  write_csv_no_lists(out, file.path(out_dir, paste0(name, ".csv")))

  rlang::inform(paste0(
    "Combined ",
    sum(present),
    " chunk(s): ",
    nrow(out),
    " rows."
  ))

  invisible(out)
} # End of 'combine_stock_chunks()'


#' Calculate stocks in chunks, saving intermediate results
#'
#' @param data Profile layer data, as for `calc_stocks()`.
#' @param chunk_col Column whose values are never split across chunks
#'   (e.g. the plot identifier, so that a plot's profiles stay together).
#' @param n_chunks Number of chunks (reduced if there are fewer profiles).
#' @param out_dir Directory for the combined files - also for the chunk files
#'   in <out_dir>/chunks/.
#' @param name File name prefix.
#' @param seed Master seed, passed to calc_stocks(), so results are identical
#'   to a single calc_stocks() call.
#' @param resume Skip chunks of which the `.rds` file already exists.
#' @param calc_fun The function to apply per chunk (default `calc_stocks`).
#' @param ... Further arguments for `calc_stocks()` (everything except `data`
#'   and `seed`).
#' @return The combined output (invisibly); also written to
#'   `<out_dir>/<name>.csv` and `<name>.rds`.
#' @family stock calculation
#' @importFrom dplyr bind_rows
#' @export
#' @examples
#' \donttest{
#' # Note: needs the out_dir fix in combine_stock_chunks() (see review)
#' layers <- data.frame(
#'   profile_id = c("A", "A", "B", "B"),
#'   depth_top = c(0, 10, 0, 10),
#'   depth_bottom = c(10, 40, 10, 40),
#'   toc = c(25, 12, 30, 10),
#'   bd = c(1100, 1300, 1000, 1350))
#'
#' out_dir <- file.path(tempdir(), "stocks_chunked")
#' stocks <- calc_stocks_chunked(
#'   layers,
#'   chunk_col = "profile_id",
#'   n_chunks = 2,
#'   out_dir = out_dir,
#'   conc = param_spec("concentration", value_col = "toc"),
#'   bulk_density = "bd",
#'   areal_mass = NULL,
#'   coarse_fragment_vol = 0,
#'   depth_stock = 100,
#'   slope_col = 0)
#' list.files(out_dir, recursive = TRUE)
#' }
#'
# nolint start: cyclocomp_linter.
calc_stocks_chunked <- function(
  data,
  chunk_col = "plot_survey_id",
  n_chunks = 10,
  out_dir,
  name = "stocks",
  seed = 100,
  resume = TRUE,
  calc_fun = calc_stocks,
  ...
) {
  if (!is.data.frame(data)) {
    rlang::abort("`data` must be a data frame (or tibble).")
  }

  rlang::check_string(chunk_col)
  rlang::check_string(out_dir)
  rlang::check_string(name)
  rlang::check_number_whole(n_chunks, min = 1)
  rlang::check_number_whole(seed)
  rlang::check_bool(resume)

  if (!chunk_col %in% names(data)) {
    rlang::abort(paste0("Column '", chunk_col, "' not found in `data`."))
  }

  if (anyNA(data[[chunk_col]])) {
    rlang::abort(paste0("`", chunk_col, "` contains NA."))
  }

  if (!dir.exists(file.path(out_dir, "chunks/"))) {
    dir.create(
      file.path(out_dir, "chunks/"),
      recursive = TRUE,
      showWarnings = FALSE
    )
  }

  # Chunk plan: sorted profiles, equally many per chunk ----

  ids <- sort(unique(data[[chunk_col]]))
  n_chunks <- min(n_chunks, length(ids))
  chunk_of_id <- ceiling(seq_along(ids) * n_chunks / length(ids))

  plan <- data.frame(
    id = as.character(ids),
    chunk = chunk_of_id,
    stringsAsFactors = FALSE
  )

  plan_file <- file.path(out_dir, "chunks", paste0(name, "_chunk_plan.rds"))

  if (file.exists(plan_file)) {
    if (!isTRUE(all.equal(readRDS(plan_file), plan))) {
      rlang::abort(c(
        paste0(
          "The existing chunk plan in '",
          file.path(out_dir, "chunks/"),
          "/' differs from the ",
          "current data or `n_chunks`."
        ),
        "i" = paste0(
          "Use the same data and `n_chunks` to resume, or a new ",
          "`out_dir` / `name` to start again."
        )
      ))
    }
  } else {
    saveRDS(plan, plan_file)
  }

  chunk_file <- function(k, ext) {
    file.path(out_dir, "chunks", sprintf("%s_chunk_%02d.%s", name, k, ext))
  }

  # Run ----

  failed <- integer(0)
  t_start <- Sys.time()
  n_done_now <- 0

  for (k in seq_len(n_chunks)) {
    if (resume && file.exists(chunk_file(k, "rds"))) {
      rlang::inform(paste0(
        "Chunk ",
        k,
        "/",
        n_chunks,
        ": already done - skipped."
      ))
      next
    }

    chunk_data <- data[data[[chunk_col]] %in% ids[chunk_of_id == k], ]

    rlang::inform(paste0(
      "Chunk ",
      k,
      "/",
      n_chunks,
      ": ",
      sum(chunk_of_id == k),
      " ",
      chunk_col,
      "(s), ",
      nrow(chunk_data),
      " rows (start time: ",
      format(Sys.time(), "%H:%M"),
      ")"
    ))

    t0 <- Sys.time()

    chunk_warnings <- list()

    res <- withCallingHandlers(
      tryCatch(
        calc_fun(data = chunk_data, seed = seed, ...),
        error = function(e) e
      ),
      warning = function(w) {
        chunk_warnings[[length(chunk_warnings) + 1]] <<- data.frame(
          chunk = k,
          message = conditionMessage(w),
          stringsAsFactors = FALSE
        )
        rlang::cnd_muffle(w)
      }
    )

    if (inherits(res, "error")) {
      # rlang::warn(c(paste0("Chunk ", k, " failed and is skipped."),
      #               "x" = conditionMessage(res)))

      # Shown immediately (warnings are deferred in a background job), and
      # saved with the call, so the cause can be inspected afterwards
      message("Chunk ", k, " FAILED: ", conditionMessage(res))
      message("  in: ", paste(deparse(conditionCall(res))[1]))

      saveRDS(res, chunk_file(k, "error.rds"))

      failed <- c(failed, k)
      next
    }

    # Saved immediately, so a crash does not lose them
    if (length(chunk_warnings) > 0) {
      write_csv_no_lists(
        bind_rows(chunk_warnings),
        chunk_file(k, "warnings.csv")
      )
    }

    # Write to a temporary file first, so an interrupted write never leaves a
    # corrupt .rds that resume would accept
    tmp <- paste0(chunk_file(k, "rds"), ".tmp")
    saveRDS(res, tmp)
    file.rename(tmp, chunk_file(k, "rds"))

    write_csv_no_lists(res, chunk_file(k, "csv"))

    n_done_now <- n_done_now + 1
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

    avg_elapsed <-
      as.numeric(difftime(Sys.time(), t_start, units = "mins")) / n_done_now

    remaining_chunks <- if (k < n_chunks) {
      rem_idx <- (k + 1):n_chunks
      if (resume) {
        sum(!file.exists(chunk_file(rem_idx, "rds")))
      } else {
        length(rem_idx)
      }
    } else {
      0L
    }

    rlang::inform(paste0(
      "  done in ",
      round(elapsed, 1),
      " min; about ",
      round(avg_elapsed * remaining_chunks / 60, 1),
      " h left at this pace."
    ))
  }

  rlang::inform(paste0(
    "Total time this run: ",
    round(as.numeric(difftime(Sys.time(), t_start, units = "hours")), 2),
    " h"
  ))

  if (length(failed) > 0) {
    rlang::warn(c(
      "Chunk(s) failed:",
      "x" = paste(failed, collapse = ", "),
      "i" = paste0(
        "Fix the cause and run again with ",
        "resume = TRUE: only these chunks are redone."
      )
    ))
  }

  if (length(failed) == n_chunks) {
    rlang::abort(paste0(
      "All chunks failed; see the messages above or ",
      "readRDS('",
      chunk_file(1, "error.rds"),
      "')."
    ))
  }

  invisible(combine_stock_chunks(
    out_dir = out_dir,
    name = name,
    n_chunks = n_chunks
  ))
} # End of 'calc_stocks_chunked()'
# nolint end
