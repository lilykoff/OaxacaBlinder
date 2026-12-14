#' Build a function that draws one bootstrap replicate of the data
#'
#' Internal. Returns a function of no arguments; each call returns one
#' replicate data set (including its replicate weights, for BRR).
#'
#' \code{"resample"} is the ordinary bootstrap: rows are resampled with
#' replacement.
#'
#' \code{"brr_hadamard"} is balanced repeated replication with replicates
#' defined by the columns of a Hadamard matrix: replicate \code{r} keeps the
#' first PSU of stratum \code{h} if \code{H[r, h + 1] == 1} and the second
#' otherwise, and doubles the kept PSUs' weights. The replicates are fully
#' balanced and deterministic; their number is the order of the Hadamard
#' matrix (e.g. 16 for 15 strata), not \code{n_bootstraps}. Requires exactly
#' two PSUs in every stratum.
#'
#' \code{"brr_random"} is a random-half-sample BRR: within each stratum one PSU
#' is kept at random and its weights are multiplied by the number of PSUs in
#' the stratum. Any number of replicates can be used, but the estimates are
#' noisier than Hadamard BRR for the same number of replicates.
#'
#' PSUs are identified by the stratum/PSU pair, so PSU labels may repeat across
#' strata.
#'
#' @param data Data frame.
#' @param method \code{"resample"}, \code{"brr_hadamard"}, or
#'   \code{"brr_random"}.
#' @param weights Name of the weight column (required for BRR).
#' @param strata,psu Names of the stratum and PSU columns (required for BRR).
#'
#' @return A function of no arguments returning a data frame. For
#'   \code{"brr_hadamard"} it has an attribute \code{n_replicates}.
make_bootstrap_sampler <- function(data,
                                   method,
                                   weights = NULL,
                                   strata = NULL,
                                   psu = NULL) {
  if (method == "resample") {
    return(function() {
      idx <- sample.int(
        n = nrow(data),
        size = nrow(data),
        replace = TRUE
      )
      data[idx, ]
    })
  }

  # BRR: set up everything that doesn't change between replicates once
  strata_chr <- as.character(data[[strata]])
  cell_key <- paste(strata_chr, as.character(data[[psu]]), sep = "\r")
  cells <- data.frame(
    key = unique(cell_key),
    stringsAsFactors = FALSE
  )
  cells$id <- seq_len(nrow(cells))
  cells$stratum <- strata_chr[match(cells$key, cell_key)]
  row_cell <- cells$id[match(cell_key, cells$key)]

  cells_by_stratum <- split(cells$id, cells$stratum)
  n_psu <- lengths(cells_by_stratum)
  row_mult <- unname(n_psu[strata_chr])

  # given the ids of the PSUs to keep, build the replicate data set
  make_replicate <- function(chosen) {
    keep <- row_cell %in% chosen
    sample_data <- data[keep, ]
    sample_data[[weights]] <- sample_data[[weights]] * row_mult[keep]
    sample_data
  }

  if (method == "brr_hadamard") {
    if (any(n_psu != 2)) {
      stop("Hadamard BRR requires exactly 2 PSUs in every stratum")
    }
    H <- hadamard_for_strata(length(cells_by_stratum))
    # drop the all-ones first column; one column per stratum
    signs <- H[, seq_along(cells_by_stratum) + 1L, drop = FALSE]
    r <- 0L

    sampler <- function() {
      r <<- r %% nrow(signs) + 1L
      chosen <- vapply(
        seq_along(cells_by_stratum),
        function(h) cells_by_stratum[[h]][if (signs[r, h] == 1) 1L else 2L],
        FUN.VALUE = integer(1)
      )
      make_replicate(chosen)
    }
    attr(sampler, "n_replicates") <- nrow(signs)
    return(sampler)
  }

  # brr_random
  if (any(n_psu != 2)) {
    warning("Each stratum should have exactly 2 PSUs for BRR")
  }
  function() {
    # indexing avoids sample()'s length-1 quirk
    chosen <- vapply(
      cells_by_stratum,
      function(ids) ids[sample.int(length(ids), 1L)],
      FUN.VALUE = integer(1)
    )
    make_replicate(chosen)
  }
}
