#' Create a \code{.do} file to run a command and save estimates
#'
#' Internal function to write a \code{.do} file that will run a
#' command and export a file suitable for reading with
#' \code{read_stata_estimates}.
#'
#' @param command String of Stata estimation command.
#' @param do_path Path to \code{.do} file to save.
#' @param dta_file Data file for Stata to use in same directory as
#'   \code{.do} file.
#' @param est_file Filename (without extension) Stata to save estimate results in same
#'   directory as \code{.do} file.
#'
#' @return Nothing, called only for its side effect of writing the
#'   \code{.do} file.
make_decomp_dofile <- function(command, do_path, dta_file, est_file) {
  do_file_text <-
    c(
      "clear all",
      paste("use", basename(dta_file)),
      command,
      paste0(
        "etable, cstat(_r_b, nformat(%8.0g)) export(",
        basename(est_file),
        ".xlsx, replace)"
      )
    )

  cat(do_file_text, file = do_path, sep = "\n")

  message(
    paste0(
      basename(do_path), " saved to ", dirname(do_path),
      ".\nRun `do ", basename(do_path),
      "` in Stata to produce new test baselines."
    )
  )
  invisible(command)
}

clean_stata_estimates_3f <- function(estimates) {
  # Split estimates into components
  n_x <- (nrow(estimates) - 1) / 3
  endowments <- estimates[1:n_x, ]
  coefficients <- estimates[(n_x + 1):(2 * n_x + 1), ]
  interactions <- estimates[(2 * n_x + 2):nrow(estimates), ]

  # Use 0 as intercept for components that don't have one
  endowments_padded <- rbind(endowments, list("(Intercept)", 0))
  interactions_padded <- rbind(interactions, list("(Intercept)", 0))

  varlevel <-
    cbind(
      endowments_padded[2],
      coefficients[2],
      interactions_padded[2]
    )
  rownames(varlevel) <- endowments_padded[[1]]
  colnames(varlevel) <-
    c("endowments", "coefficients", "interaction")
  # Move intercept to top
  varlevel_intfirst <-
    varlevel[c(nrow(varlevel), 1:(nrow(varlevel) - 1)), ]
  varlevel_intfirst
}

clean_stata_estimates_2f <- function(estimates) {
  # Split estimates into components
  n_x <- (nrow(estimates) - 1) / 2
  explained <- estimates[1:n_x, ]
  unexplained <- estimates[(n_x + 1):nrow(estimates), ]

  # Use 0 as intercept for components that don't have one
  explained_padded <- rbind(explained, list("(Intercept)", 0))

  varlevel <-
    cbind(
      explained_padded[2],
      unexplained[2]
    )
  rownames(varlevel) <- explained_padded[[1]]
  colnames(varlevel) <-
    c("explained", "unexplained")
  # Move intercept to top
  varlevel_intfirst <-
    varlevel[c(nrow(varlevel), 1:(nrow(varlevel) - 1)), ]
  varlevel_intfirst
}

#' Read estimates from Stata's Excel export
#'
#' This internal function reads the estimates produced by running
#' Jann's \code{oaxaca} command in Stata.  The estimates should be
#' exported to a file with extension \code{xlsx} or \code{xls}
#' using Stata using the \code{etable} command, with the option
#' \code{cstat(_r_b)} to ensure that standard errors are not
#' included.
#'
#' @param path The path to the Excel file.
#' @param type Either "twofold" or "threefold".
#'
#' @return A data frame with the same rows and columns as would be
#'   produced in the \code{varlevel} element of the output of
#'   \code{OaxacaBlinderDecomp} (though the rows might be in a
#'   different order).
read_stata_estimates <- function(path, type) {
  stata_estimates <-
    readxl::read_excel(
      path = path,
      col_names = c("name", "value"),
      col_types = c("text", "numeric"),
      skip = 1
    )

  drops <-
    c(
      "group_1", "group_2", "difference",
      "endowments", "coefficients", "interaction",
      "explained", "unexplained", "N"
    )

  estimates <-
    stata_estimates[!(stata_estimates$name %in% drops), ]

  if (type == "threefold") {
    out <- clean_stata_estimates_3f(estimates)
  }
  if (type == "twofold") {
    out <- clean_stata_estimates_2f(estimates)
  }
  out
}

parse_formula <- function(formula) {
  # convert to character and split in depvar, indepvar and groupvar
  fml_str <- as.character(formula)
  lhs <- fml_str[2]
  rhs <- fml_str[3]
  rhs <- strsplit(
    x = gsub("\\s+", "", rhs),
    split = "|",
    fixed = TRUE
  )[[1]]
  group_var <- rhs[2]
  rhs <- rhs[1]

  # returns list of character strings
  list(
    dep_var = lhs,
    indep_var = rhs,
    group_var = group_var
  )
}

build_model_formulas <- function(formula) {
  # get formula components
  fml_comp <- parse_formula(formula)

  # construct formulas
  fml_reg <- paste(fml_comp$dep_var, "~", fml_comp$indep_var)

  # currently; pooled reg without group ind as suggested by Neumark (1988)
  fml_reg_pooled_neumark1988 <-
    paste(fml_comp$dep_var, "~", fml_comp$indep_var)
  fml_reg_pooled_jann2008 <-
    paste(
      fml_comp$dep_var,
      "~",
      fml_comp$indep_var,
      "+",
      fml_comp$group_var
    )

  # convert to formula object
  fml_reg <- as.formula(fml_reg)
  fml_reg_pooled_neumark1988 <-
    as.formula(fml_reg_pooled_neumark1988)
  fml_reg_pooled_jann2008 <- as.formula(fml_reg_pooled_jann2008)

  list(
    fml_reg = fml_reg,
    fml_reg_pooled_neumark1988 = fml_reg_pooled_neumark1988,
    fml_reg_pooled_jann2008 = fml_reg_pooled_jann2008
  )
}

choose_viewpoint_group <- function(data, formula, viewpoint_group) {
  # parse fml for group/dep var
  fml_comp <- parse_formula(formula)
  group_var <- fml_comp$group_var

  stopifnot("Grouping variable should have 2 unique values" = {
    length(unique(data[[group_var]])) == 2
  })

  # Defaults
  if (inherits(data[[group_var]], "factor")) {
    gp_vals <- levels(data[[group_var]])
    group_b_val <- levels(data[[group_var]])[2]
    group_a_val <- levels(data[[group_var]])[1]
  } else {
    gp_vals <- unique(data[[group_var]])
    group_b_val <- gp_vals[order(gp_vals)][2]
    group_a_val <- gp_vals[order(gp_vals)][1]
  }

  # Override default groups if viewpoint group is specified
  if (!is.null(viewpoint_group)) {
    group_b_val <- viewpoint_group
    group_a_val <- gp_vals[gp_vals != viewpoint_group]
  }

  # return with levels specification for metainfo
  list(
    group_a_val = group_a_val,
    group_b_val = group_b_val
  )
}

calculate_gap <- function(y_a, y_b, weighted = FALSE, w_a = NULL, w_b = NULL) {
  if (!weighted) {
    EY_a <- mean(y_a, na.rm = TRUE)
    EY_b <- mean(y_b, na.rm = TRUE)
  } else {
    EY_a <- weighted.mean(y_a, w_a, na.rm = TRUE)
    EY_b <- weighted.mean(y_b, w_b, na.rm = TRUE)
  }

  gap <- EY_a - EY_b
  pct_gap <- gap / EY_a

  list(
    gap = gap,
    pct_gap = pct_gap,
    EY_a = EY_a,
    EY_b = EY_b
  )
}

tidy_estimands_calc <- function(formula_terms, modmat, data) {
  # Levels stored in most places by order only; so best to keep tightly coupled?

  # Get variables of each column in modmat
  vars <- attr(formula_terms, "term.labels")
  var_assign_i <- attr(modmat, "assign") # intercept = 0; gets removed
  mm_col_vars <- vars[var_assign_i] # expand IV levels

  # Get true factor levels from data
  factor_vars <- names(attr(modmat, "contrasts"))
  for (i in factor_vars) data[[i]] <- as.factor(data[[i]])
  var_levels <- lapply(data[vars], levels)
  var_levels_fit <- # fit should contain all but first level
    unlist(lapply(var_levels, function(x) if (is.null(x)) NA else x[-1L]))
  var_levels_ref <- # NULL for non-factors
    unlist(lapply(var_levels, function(x) x[1L]))

  # Get names of each estimated term (not intercept)
  default_model_terms <- colnames(modmat)

  # Assemble data frame of intercept
  terms_int <- data.frame(
    model_term = default_model_terms[1L],
    var = default_model_terms[1L],
    level = NA_character_,
    is_intercept = TRUE,
    is_ref = FALSE,
    row.names = NULL
  )

  # Assemble data frame of estimated terms
  terms_nonref <- data.frame(
    model_term = default_model_terms[-1L],
    var = mm_col_vars,
    level = var_levels_fit,
    is_intercept = FALSE,
    is_ref = FALSE,
    row.names = NULL
  )

  if (length(factor_vars) > 0) {
    # Assemble data frame of reference levels
    terms_ref <- data.frame(
      model_term = rep.int(NA_character_, length(var_levels_ref)),
      var = names(unlist(var_levels_ref)),
      level = var_levels_ref,
      is_intercept = FALSE,
      is_ref = TRUE,
      row.names = NULL
    )
    # names like they (probably) would be if they were fit
    terms_ref$model_term <- paste0(terms_ref$var, terms_ref$level)
    model_terms <- rbind(terms_int, terms_nonref, terms_ref)
  } else {
    model_terms <- rbind(terms_int, terms_nonref)
  }

  model_terms$is_factor <- model_terms$var %in% factor_vars

  mod_order <- order( # order like it probably would be if all were fit
    model_terms$var,
    !model_terms$is_ref,
    model_terms$model_term
  )
  model_terms <- model_terms[mod_order, ]
  model_terms
}

tidy_estimands <- function(formula, data) {
  tidy_estimands_calc(terms(formula), model.matrix(formula, data), data)
}

join_estimands_to_vector <- function(estimands, vector, colname) {
  vector_df <- data.frame(vector)
  colnames(vector_df)[1L] <- colname
  merge(
    estimands,
    vector_df,
    by.x = "model_term",
    by.y = "row.names",
    all = TRUE
  )
}

fit_models <- function(formula, data, group_b_val, weights = NULL) {
  fmls <- build_model_formulas(formula)

  # weights: name of a column in data, or NULL for equal weights.
  # Stored in a column so lm() can find it by name in each subset
  # (lm() evaluates `weights` lazily, so a bare vector in this
  # function's scope would not be found).
  data$.w <- if (is.null(weights)) 1 else data[[weights]]

  # filter datasets for group a/b
  fml_comp <- parse_formula(formula)
  idx <- data[[fml_comp$group_var]] == group_b_val
  data_b <- data[idx, ]
  data_a <- data[!idx, ]

  list(
    group_a = lm(fmls$fml_reg, data = data_a, weights = .w),
    group_b = lm(fmls$fml_reg, data = data_b, weights = .w),
    pooled_neumark1988 =
      lm(fmls$fml_reg_pooled_neumark1988, data = data, weights = .w),
    pooled_jann2008 =
      lm(fmls$fml_reg_pooled_jann2008, data = data, weights = .w)
  )
}

normalize_betas_guy <- function(betas, decomp_estimands) {
  # Normalize betas following Gardeazabal and Ugidos 2004 / Yun 2005 (G.U.Y.)
  all_estimand_betas <-
    join_estimands_to_vector(decomp_estimands, betas, "beta")
  # Drop unmatched betas (hopefully, only group var in Jann pooled)
  estimand_betas <- all_estimand_betas[!is.na(all_estimand_betas$var), ]

  # Adjust factors
  estimand_betas_list <- lapply(
    split(estimand_betas, ~var),
    function(x) {
      if (all(x$is_factor)) {
        x$beta[x$is_ref] <- 0
        k <- nrow(x)
        x$var_mean_beta <- sum(x$beta[!x$is_ref]) / k
        x$beta_adj <- x$beta - x$var_mean_beta
      } else {
        x <- cbind(x, var_mean_beta = NA, beta_adj = x$beta)
      }
      x
    }
  )
  estimand_betas_adj <- Reduce(rbind, estimand_betas_list)

  # Adjust intercept
  intercept_beta <- estimand_betas_adj$beta[estimand_betas_adj$is_intercept]
  total_mean_adj <-
    sum(estimand_betas_adj$var_mean_beta[estimand_betas_adj$is_ref])
  intercept_adj <- intercept_beta + total_mean_adj
  estimand_betas_adj$beta_adj[estimand_betas_adj$is_intercept] <- intercept_adj

  setNames(estimand_betas_adj$beta_adj, estimand_betas_adj$model_term)
}

add_reflevels_to_modmat <- function(modmat, fit_estimands) {
  var_modmat_adj_list <- lapply(
    split(fit_estimands, ~var),
    function(x) {
      var_modmat <- modmat[, x$model_term[!x$is_ref], drop = FALSE]
      if (all(x$is_factor)) {
        ref_indicator <- matrix(1 - rowSums(var_modmat), byrow = TRUE)
        colnames(ref_indicator) <- x$model_term[x$is_ref]
        var_modmat_adj <- cbind(ref_indicator, var_modmat)
      } else {
        var_modmat_adj <- var_modmat
      }
      var_modmat_adj
    }
  )
  modmat_adj <- Reduce(cbind, var_modmat_adj_list)
  modmat_adj
}

extract_betas <- function(fit, baseline_invariant, decomp_estimands) {
  fit_betas <- coef(fit)

  # Fill unestimated levels with zeros
  nonref_estimands <- decomp_estimands[!decomp_estimands$is_ref, ]
  decomp_term_betas <-
    join_estimands_to_vector(nonref_estimands, fit_betas, "beta")
  decomp_term_betas$beta[is.na(decomp_term_betas$beta)] <- 0
  betas <- setNames(decomp_term_betas$beta, decomp_term_betas$model_term)

  if (baseline_invariant) {
    betas <- normalize_betas_guy(betas, decomp_estimands)
  }

  betas
}

calc_EX <- function(fit, betas) {
  modmat <- model.matrix(fit)
  fit_estimands <- tidy_estimands(fit$terms, fit$model)
  modmat <- add_reflevels_to_modmat(modmat, fit_estimands)

  # Weighted column means of the model matrix (weights are those used in
  # the fit; all 1s if unweighted). Assign zeros to EX levels that are
  # missing but have betas (below).
  w <- fit$weights
  if (is.null(w)) w <- rep(1, nrow(modmat))
  fit_EX <- colSums(modmat * w) / sum(w)
  all_betas_EX <- merge(
    data.frame(beta = betas),
    data.frame(EX = fit_EX),
    by = "row.names",
    all = TRUE
  )
  decomp_betas_EX <- all_betas_EX[!is.na(all_betas_EX$beta), ]
  EX <- setNames(decomp_betas_EX$EX, decomp_betas_EX$Row.names)
  EX[is.na(EX)] <- 0

  EX
}

extract_betas_EX <- function(fit, baseline_invariant, decomp_estimands) {
  betas <- extract_betas(fit, baseline_invariant, decomp_estimands)
  EX <- calc_EX(fit, betas)
  list(
    betas = betas,
    EX = EX
  )
}

join_terms <-
  function(x,
           y) {
    x_and_y <-
      merge(x = x, y = y, by = "row.names", all = TRUE)
    rownames(x_and_y) <- x_and_y$Row.names
    x_and_y <- x_and_y[-1]

    x_and_y
  }

calculate_coefs <-
  function(fitted_models,
           type,
           pooled = "neumark",
           baseline_invariant,
           decomp_estimands) {
    r <- lapply(
      fitted_models,
      function(x) extract_betas_EX(x, baseline_invariant, decomp_estimands)
    )

    # extract model matrix averages
    EX_a <- r$group_a$EX
    EX_b <- r$group_b$EX

    # extract betas
    B_a <- r$group_a$betas
    B_b <- r$group_b$betas

    if (pooled == "neumark") {
      EX_pool <- r$pooled_neumark1988$EX
      B_pool <- r$pooled_neumark1988$betas
    } else {
      EX_pool <- r$pooled_jann2008$EX[names(EX_a)] # drops groupvar col
      B_pool <- r$pooled_jann2008$betas[names(B_a)]
    }

    # join terms properly
    term_types <-
      list(
        EX_pool = EX_pool,
        B_pool = B_pool,
        EX_a = EX_a,
        B_a = B_a,
        EX_b = EX_b,
        B_b = B_b
      )
    terms <-
      Reduce(
        join_terms,
        mapply( # set nice column names
          function(terms, nm) setNames(data.frame(terms), nm),
          term_types,
          names(term_types),
          SIMPLIFY = FALSE
        )
      )

    # calculate
    if (type == "threefold") {
      terms$endowments <- (terms$EX_a - terms$EX_b) * terms$B_b
      terms$coefficients <- terms$EX_b * (terms$B_a - terms$B_b)
      terms$interaction <-
        (terms$EX_a - terms$EX_b) *
        (terms$B_a - terms$B_b)


      OVERALL_ENDOW <- sum(terms$endowments)
      OVERALL_COEFF <- sum(terms$coefficients)
      OVERALL_INTER <- sum(terms$interaction)

      variable_level_results <-
        terms[c("endowments", "coefficients", "interaction", "EX_a", "EX_b")]

      overall_results <- list(
        endowments = OVERALL_ENDOW,
        coefficients = OVERALL_COEFF,
        interaction = OVERALL_INTER
      )
    } else if (type == "twofold") {
      # results by variable
      terms$explained <- (terms$EX_a - terms$EX_b) * terms$B_pool
      terms$unexplained_a <- terms$EX_a * (terms$B_a - terms$B_pool)
      terms$unexplained_b <- terms$EX_b * (terms$B_pool - terms$B_b)
      terms$unexplained <- terms$unexplained_a + terms$unexplained_b

      # overall results
      OVERALL_EXPL <- sum(terms$explained)
      OVERALL_UNEXPL_a <- sum(terms$unexplained_a)
      OVERALL_UNEXPL_b <- sum(terms$unexplained_b)
      OVERALL_UNEXPL <- sum(terms$unexplained)

      variable_level_results <-
        terms[
          c(
            "explained", "unexplained",
            "unexplained_a", "unexplained_b",
            "EX_a", "EX_b"
          )
        ]

      overall_results <- list(
        explained = OVERALL_EXPL,
        unexplained = OVERALL_UNEXPL,
        unexplained_a = OVERALL_UNEXPL_a,
        unexplained_b = OVERALL_UNEXPL_b
      )
    }
    variable_level_results$EX_gap <-
      variable_level_results$EX_a - variable_level_results$EX_b

    # return overall & varlevel
    list(
      overall = overall_results,
      varlevel = variable_level_results
    )
  }

extract_coeftype_bootstraps <- function(term_type,
                                        runs,
                                        coef_names) {
  # One list element per coefficient name
  lapply(
    coef_names,
    function(cfname) {
      vapply(runs, `[`, double(1), cfname, term_type)
    }
  ) |>
    setNames(coef_names)
}

extract_bootstrap_estimates <- function(runs,
                                        term_types,
                                        coef_names) {
  # 1 row per run, 1 column per coefficient, 1 df per term_type
  bs_estimates <-
    lapply(term_types, function(term_type) {
      data.frame(
        extract_coeftype_bootstraps(term_type, runs, coef_names),
        check.names = FALSE
      )
    }) |>
    setNames(term_types)

  bs_estimates
}

calculate_pval <- function(data, null_val) {
  # Adapted from https://stats.stackexchange.com/a/83038
  p1 <- sum(data > null_val) / length(data)
  p2 <- sum(data < null_val) / length(data)
  p <- min(p1, p2) * 2
  p
}

summarize_bootstraps <- function(bs_estimates, conf_probs) {
  # term_type, term, summary type in columns; 1 df per term_type
  bs_summaries_list <-
    lapply(
      names(bs_estimates),
      function(term_type) {
        se <- lapply(bs_estimates[[term_type]], sd, na.rm = TRUE)
        ci <- lapply(bs_estimates[[term_type]], quantile, conf_probs)
        pval <- lapply(bs_estimates[[term_type]], calculate_pval, 0)
        summ <- data.frame(
          se = do.call(rbind, se),
          do.call(rbind, ci),
          pval = do.call(rbind, pval),
          check.names = FALSE
        )
        summ <-
          cbind(coef_type = term_type, term = rownames(summ), summ)
        rownames(summ) <- NULL
        summ
      }
    )
  # coef_type, term, summary type in columns
  bs_summaries <- do.call(rbind, bs_summaries_list)

  bs_summaries
}

get_bootstraps <- function(formula,
                           data,
                           n_bootstraps,
                           type,
                           pooled,
                           baseline_invariant,
                           group_b_val,
                           decomp_estimands,
                           conf_probs = conf_probs,
                           weights = NULL,
                           bootstrap_method = "resample",
                           strata = NULL,
                           psu = NULL) {
  draw_sample <-
    make_bootstrap_sampler(data, bootstrap_method, weights, strata, psu)

  # Hadamard BRR has a fixed number of replicates set by the design
  n_reps <- attr(draw_sample, "n_replicates")
  if (!is.null(n_reps)) {
    if (!is.null(n_bootstraps) && n_bootstraps != n_reps) {
      message(
        "Hadamard BRR uses ", n_reps,
        " replicates; `n_bootstraps` is ignored."
      )
    }
    n_bootstraps <- n_reps
  }

  # Run the bootstraps
  runs_all <- replicate(
    n_bootstraps,
    simplify = FALSE,
    {
      sample_data <- draw_sample()
      decomp <- calc_decomp(
        formula,
        sample_data,
        type,
        pooled,
        baseline_invariant,
        group_b_val,
        decomp_estimands,
        weights
      )
      decomp$results
    }
  )

  # Remove runs where sums don't equal gaps, and complain
  bs_checksums <-
    vapply(
      X = runs_all,
      FUN = function(x) {
        isTRUE(all.equal(
          sum(
            x$varlevel[!(names(x$varlevel)
                         %in% c("unexplained_a", "unexplained_b", "EX_a", "EX_b", "EX_gap"))],
            na.rm = FALSE
          ),
          x$gaps$gap
        ))
      },
      FUN.VALUE = logical(1)
    )
  if (sum(bs_checksums) == 0) {
    stop("Sum of estimates did not match gap between groups
      in any bootstrap runs.
      This is a bug.  Please report it at
      https://github.com/davidskalinder/OaxacaBlinder/issues .")
  } else if (sum(!bs_checksums) > 0) {
    runs_all <- runs_all[bs_checksums]
    warning(
      paste(
        "Sum of estimates did not match gap between groups in",
        sum(!bs_checksums), "bootstrap runs and were discarded.",
        sum(bs_checksums), "runs remain.",
        "This is a bug.  Please report it at
          https://github.com/davidskalinder/OaxacaBlinder/issues ."
      )
    )
  }

  # Make each type of list at same grain
  gaps_list <- lapply(
    runs_all,
    function(x) data.frame(x$gaps, row.names = "estimate")
  )
  overall_list <- lapply(
    runs_all,
    function(x) data.frame(x$overall, row.names = "estimate")
  )
  varlevel_list <- lapply(runs_all, `[[`, "varlevel")

  # Extract estimates for each type of list
  gap_types <- names(gaps_list[[1]])
  coef_types <- names(overall_list[[1]])
  varlevel_coef_names <- rownames(varlevel_list[[1]])

  extraction_args <- list(
    gaps =
      list(
        runs = gaps_list,
        term_types = gap_types,
        coef_names = "estimate"
      ),
    overall =
      list(
        runs = overall_list,
        term_types = coef_types,
        coef_names = "estimate"
      ),
    varlevel =
      list(
        runs = varlevel_list,
        term_types = c(coef_types, "EX_a", "EX_b", "EX_gap"),
        coef_names = varlevel_coef_names
      )
  )

  bs_estimates <- lapply(
    extraction_args,
    function(x) do.call(extract_bootstrap_estimates, x)
  )
  # Summarize estimates for each type of list
  bs_summaries <-
    lapply(bs_estimates, summarize_bootstraps, conf_probs)

  # Move coarser metrics back up a level
  bs_summaries <- lapply(
    names(bs_summaries),
    function(x) {
      if (x %in% c("gaps", "overall")) {
        rownames(bs_summaries[[x]]) <- bs_summaries[[x]]$coef_type
        bs_summaries[[x]] <-
          bs_summaries[[x]][!(names(bs_summaries[[x]])
                              %in% c("coef_type", "term"))]
      }
      bs_summaries[[x]]
    }
  ) |> setNames(names(bs_summaries))

  list(
    gaps = bs_summaries$gaps,
    overall = bs_summaries$overall,
    varlevel = bs_summaries$varlevel,
    dists = bs_estimates
  )
}

calc_decomp <- function(formula,
                        data,
                        type,
                        pooled,
                        baseline_invariant,
                        group_b_val,
                        decomp_estimands,
                        weights = NULL) {
  fitted_models <- fit_models(formula, data, group_b_val, weights)
  results <-
    calculate_coefs(
      fitted_models, type, pooled, baseline_invariant, decomp_estimands
    )
  # lm() stores the weights it used (all 1s if unweighted), aligned with
  # the model frame rows, so weighted = TRUE is safe in both cases
  results$gaps <- calculate_gap(
    model.response(fitted_models$group_a$model),
    model.response(fitted_models$group_b$model),
    weighted = TRUE,
    w_a = fitted_models$group_a$weights,
    w_b = fitted_models$group_b$weights
  )
  list(
    fitted_models = fitted_models,
    results = results
  )
}

#' Run a Blinder-Oaxaca decomposition
#' @importFrom stats model.response terms weighted.mean
#' @param formula A formula specifying the model as: \code{dependent_var ~
#'   x_var1 + x_var1 + ... + x_varK | group_var}.
#' @param data A data frame.
#' @param type Type of decomposition to run: either "twofold" (the default) or
#'   "threefold".
#' @param pooled \code{neumark} (the default) to exclude the group variable from
#'   the model, or \code{jann} to include the group variable.
#' @param baseline_invariant Correct for the omitted baseline bias for all
#'   factor variables?
#' @param viewpoint_group Value of group variable from whose viewpoint to
#'   calculate decomposition. \code{NULL}, the default, auto-selects the higher
#'   value or second factor level.
#' @param n_bootstraps Bootstrap repetitions to use when calculating standard
#'   errors. Ignored for \code{bootstrap_method = "brr_hadamard"}, whose number
#'   of replicates is fixed by the design.
#' @param conf_probs CI boundaries for bootstrapped standard errors.
#' @param weights \code{NULL} (the default) for an unweighted decomposition, or
#'   a string naming a numeric column of \code{data} containing (e.g. survey)
#'   weights. Weights are used in the group and pooled regressions, in the
#'   group means of the covariates, and in the outcome gap. With the default
#'   \code{bootstrap_method = "resample"}, bootstrapping resamples rows and
#'   carries their weights along; it does not account for complex survey
#'   designs (see \code{bootstrap_method}).
#' @param bootstrap_method How to draw bootstrap replicates:
#'   \itemize{
#'     \item \code{"resample"} (the default): ordinary bootstrap that resamples
#'       rows with replacement.
#'     \item \code{"brr_hadamard"}: balanced repeated replication using the
#'       columns of a Hadamard matrix. Within each stratum one of the two PSUs is
#'       kept in each replicate and its weights are doubled. The replicates are
#'       balanced and deterministic, and their number is the order of the
#'       Hadamard matrix (e.g. 16 for 15 strata) rather than
#'       \code{n_bootstraps}. Requires exactly two PSUs in every stratum.
#'     \item \code{"brr_random"}: BRR with a randomly chosen PSU kept in each
#'       stratum for each of \code{n_bootstraps} replicates. Noisier than the
#'       Hadamard version for the same number of replicates.
#'   }
#'   Both BRR methods require \code{weights}, \code{strata}, and \code{psu}.
#' @param strata,psu Strings naming the columns of \code{data} that identify the
#'   sampling strata and primary sampling units; required for the BRR methods.
#'   PSU labels may repeat across strata.
#'
#' @return A list with elements \code{overall}, \code{varlevel}, \code{gaps},
#'   \code{meta}, and \code{bootstraps}, which can be queried with
#'   \code{summary()} and \code{coef()}.
#' @export
#'
#' @examples
#' twofold <- OaxacaBlinderDecomp(
#'   formula = real_wage ~ age + education | female,
#'   data = chicago_long,
#'   type = "twofold",
#'   baseline_invariant = TRUE,
#'   n_bootstraps = 100
#' )
#' summary(twofold)
#' coef(twofold)
#' coef(twofold, ci = TRUE)
#'
#' threefold <- OaxacaBlinderDecomp(
#'   real_wage ~ age + education | female, chicago_long,
#'   type = "threefold",
#'   pooled = "jann",
#'   baseline_invariant = TRUE
#' )
#' summary(threefold)
#' coef(threefold)
OaxacaBlinderDecomp <-
  function(formula,
           data,
           type = "twofold",
           pooled = "neumark",
           baseline_invariant = FALSE,
           viewpoint_group = NULL,
           n_bootstraps = NULL,
           conf_probs = c(.025, .975),
           weights = NULL,
           bootstrap_method = c("resample", "brr_hadamard", "brr_random"),
           strata = NULL,
           psu = NULL) {
    dataset_name <- deparse(substitute(data))
    input_data <- data
    bootstrap_method <- match.arg(bootstrap_method)

    if (!is.null(weights)) {
      stopifnot(
        "`weights` should be the name of a single column in `data`" =
          is.character(weights) && length(weights) == 1 &&
          weights %in% names(data),
        "Weights should be numeric" = is.numeric(data[[weights]]),
        "Weights should be non-missing and non-negative" =
          !anyNA(data[[weights]]) && all(data[[weights]] >= 0)
      )
    }

    if (bootstrap_method != "resample") {
      is_col <- function(x) {
        is.character(x) && length(x) == 1 && x %in% names(data)
      }
      stopifnot(
        "BRR requires `weights`" = !is.null(weights),
        "BRR requires `strata` to be the name of a column in `data`" =
          is_col(strata),
        "BRR requires `psu` to be the name of a column in `data`" =
          is_col(psu)
      )
      stopifnot(
        "`strata` and `psu` should not contain missing values" =
          !anyNA(data[[strata]]) && !anyNA(data[[psu]])
      )
    }

    group_vals <- choose_viewpoint_group(input_data, formula, viewpoint_group)
    pooled_formula <- build_model_formulas(formula)$fml_reg
    decomp_estimands <- tidy_estimands(pooled_formula, data)

    decomp <- calc_decomp(
      formula,
      data,
      type,
      pooled,
      baseline_invariant,
      group_b_val = group_vals$group_b_val,
      decomp_estimands,
      weights = weights
    )

    decomp$results$meta <- list(
      type = type,
      group_levels = c(group_vals$group_a_val, group_vals$group_b_val),
      formula = deparse(formula),
      formula_components = parse_formula(formula),
      dataset_name = dataset_name,
      weights = weights,
      bootstrap_method = bootstrap_method,
      strata = strata,
      psu = psu,
      data = input_data
    )

    # Check sum
    stopifnot(
      "Sum of estimates does not match gap between groups.
      This is a bug.  Please report it at
      https://github.com/davidskalinder/OaxacaBlinder/issues ." =
        all.equal(
          sum(
            decomp$results$varlevel[
              !(names(decomp$results$varlevel)
                %in% c("unexplained_a", "unexplained_b", "EX_a", "EX_b", "EX_gap"))
            ],
            na.rm = TRUE
          ),
          decomp$results$gaps$gap
        )
    )

    # Hadamard BRR has a fixed number of replicates, so n_bootstraps is optional
    if (!is.null(n_bootstraps) || bootstrap_method == "brr_hadamard") {
      bootstrap_results <- get_bootstraps(
        formula,
        data,
        n_bootstraps,
        type = type,
        pooled = pooled,
        baseline_invariant = baseline_invariant,
        group_b_val = group_vals$group_b_val,
        decomp_estimands = decomp_estimands,
        conf_probs = conf_probs,
        weights = weights,
        bootstrap_method = bootstrap_method,
        strata = strata,
        psu = psu
      )
      decomp$results$bootstraps <- bootstrap_results
    }

    class(decomp$results) <- "OaxacaBlinderDecomp"
    decomp$results
  }
