# Participant-level bootstrapping function ------------------------------------------
bootstrap_participants <- function(data, id_var){
  participant_id <- unique(data[[id_var]])
  
  # sample the same number of participants with replacement
  sampled_id <- sample(participant_id, size = length(participant_id), replace = TRUE)
  
  # reassemble sampled data
  bootstrap_data <- do.call(
    rbind, 
    lapply(seq_along(sampled_id), function(draw){ # draw is the sequence of sampled_id
      selected_id <- sampled_id[draw]
      
      participant_data <- data[data[[id_var]] == selected_id, drop = FALSE,] 
      
      participant_data$.bootstrap_id <- draw
      
      participant_data
    })
  )
  bootstrap_data
}

# fit a weighted or unweighted linear regression ------------------------------------------

fit_lm <- function(formula, data, weight_var = NULL) {
  lm_args <- list(
    formula = formula,
    data = data,
    weights = if (is.null(weight_var)) NULL else data[[weight_var]]
  )
  
  do.call(stats::lm, lm_args)
}

# match exposure name and any factor suffix ------------------------------------------------

matches_variable <- function(terms, variable) {
  startsWith(terms, variable) & !grepl(":", terms, fixed = TRUE)
}

# extract the coefficient of exposure of interest ------------------------------------------

extract_term <- function(mod_fit, exposure, modifier = NULL) {
  
  tab <- as.data.frame(coef(summary(mod_fit)))
  tab$term <- rownames(tab)
  
  # remove backticks(if any) for matching
  term_clean <- gsub("`", "", tab$term)
  
  
  if (is.null(modifier)) {
    
    # Exposure main effects only
    matched_exp <- matches_variable(term_clean, exposure)
    exp <- tab[matched_exp, "term", drop = TRUE]
    
    if (!exp %in% rownames(tab)) {
      stop(
        "Coefficient '", exp, " not found. Available names: ", paste(rownames(tab), collapse = ", ")
      )
    } 
    
    if(length(exp)>1) {
      warning(
        "Coefficient", exposure, " have more than one level. Current function only extracted ", exp[1], 
        "Extracting coefficients of second level onwards is not supported yet by this function. If you need help with the code, reach out to Yuchan Mou."
      )
    }
    
    out <- tab[exp, "Estimate", drop = FALSE]
    out$term <- rownames(out)
    
  } else {
    
    # Exposure main effects
    matched_exp <- matches_variable(term_clean, exposure)
    exp <- tab[matched_exp, "term", drop = TRUE]
    
    # Split interaction terms into components
    parts <- strsplit(term_clean, ":", fixed = TRUE)
    
    matched_int <- vapply(parts, function(x) {
      if (length(x) != 2L) return(FALSE)
      
      (startsWith(x[1], exposure) &&
          startsWith(x[2], modifier)) ||
        (startsWith(x[1], modifier) &&
           startsWith(x[2], exposure))
    }, logical(1))
    int <- tab[matched_int, "term", drop = TRUE]
    
    out <- tab[c(exp, int), "Estimate", drop = FALSE] 
    out$term <- rownames(out)
    
  }
  
  if (length(out) == 0) return(NULL)
  
  return(out)
  
}

# Simple version, NOT IN USE
#extract_estimate <- function(fit, term) {
  
#  coefficients <- stats::coef(fit)
  
#  if (!term %in% names(coefficients)) {
#    stop(
#      "Coefficient '", term, "' not found. Available names: ", paste(names(coefficients), collapse = ", ")
#    )
#  }
  
#  unname(coefficients[term])
#}


# Parallel linear regression with bootstrap samples from imputed datasets ------------------------------------------
## data_imp should be a datalist with imputed datasets
## exposure = "exposure of interest"
## modifier = "effect modifier of interest"
## weight_var = "weight_column"
parallel_lm_boot <- function(
    data_imp,
    model_grid,
    exposure,
    modifier = NULL,
    weight_var = NULL, 
    id = id_var,
    B = 1000,
    n_workers = future::nbrOfWorkers(),
    seed = 2026
) {
  
  # extract the number of imputations and models 
  
  M <- length(data_imp)
  n_models <- nrow(model_grid)
  
  stopifnot(
    M >= 2,
    n_models >= 1,
    B >= 2,
    length(exposure) == 1,
    is.character(exposure),
    all(c("outcome", "formula") %in% names(model_grid)),
    !anyDuplicated(model_grid$outcome)
  )
  
  # Check participant ID and weight columns
  for (m in seq_len(M)) {
    
    if (!id_var %in% names(data_imp[[m]])) {
      stop("ID not found in imputation ", m)
    }
    
    if (anyNA(data_imp[[m]][[id_var]])) {
      stop("Missing participant IDs in imputation ", m)
    }
    
    if (!is.null(weight_var)) {
      if (!weight_var %in% names(data_imp[[m]])) {
        stop("Weight not found in imputation ", m)
      }
    }
  }
  
  
  # parallel bootstrap analysis
  
  message("Number of parallel workers: ", n_workers)
  
  start_time <- Sys.time()
  
  
  parallel_results <- future.apply::future_lapply(
    
    X = seq_len(M),
    
    future.seed = seed,
    
    FUN = function(m) {
      
      imp_df <- data_imp[[m]]
      
      # vector to store original estimates for imputed dataset m
      if (is.null(modifier)) {
  
        imp_estimates_m <- data.frame(
          outcome = model_grid$outcome,
          x = treatment,
          estimate_x = rep(NA_real_, n_models)
        )
      
      } else {
        
        if (is.numeric(imp_df[[modifier]])) {
          # numeric modifier: one interaction term, named exactly like the variable
          modifier_levels    <- NA_character_
          interaction_levels <- ""
        } else {
          modifier_levels    <- levels(imp_df[[modifier]])
          interaction_levels <- modifier_levels[-1]  # exclude reference level
        }
        
        imp_estimates_m <- data.frame(
          outcome = rep(model_grid$outcome, each = length(interaction_levels)),
          x = treatment,
          em = modifier,
          reference_level = modifier_levels[1],
          modifier_level = rep(interaction_levels, times = n_models),
          estimate_x = NA_real_,
          estimate_em = NA_real_
        )
        
      }
      
      # fit models in original imputed dataset
      
      for (i in seq_len(n_models)) {
        
        imp_fit <- fit_lm(
          formula = model_grid$formula[[i]],
          data = imp_df,
          weight_var = weight_var
        )
        
        
        if (is.null(modifier)) {
        
          # needs to work on this  
        est <- extract_term(imp_fit, exposure = exposure)
        
        # remove backticks for matching
        est$term <- gsub("`", "", est$term)
        
        # identify the treatment main effect term, e.g. "OC_ini1"
        main_term <- est$term[!grepl(":", est$term, fixed = TRUE)]
        
        if (length(main_term) != 1) {
          stop("Expected one treatment main-effect coefficient (ie, dichotomized variable).")
        }
        
        # rows corresponding to the current outcome
        rows <- which(imp_estimates_m$outcome == model_grid$outcome[i])
        
        # store the treatment effect
        imp_estimates_m$estimate_x[rows] <-
          est$Estimate[match(main_term, est$term)]
        
        } else {
          est <- extract_term(imp_fit, exposure = exposure, modifier = modifier)
          
          # remove backticks for matching
          est$term <- gsub("`", "", est$term)
          
          # identify the treatment main effect term, e.g. "OC_ini1"
          main_term <- est$term[!grepl(":", est$term, fixed = TRUE)]
          
          if (length(main_term) != 1) {
            stop("Expected one treatment main-effect coefficient (ie, dichotomized variable).")
          }
          
          # rows corresponding to the current outcome
          rows <- which(imp_estimates_m$outcome == model_grid$outcome[i])
          
          # store the treatment effect
          imp_estimates_m$estimate_x[rows] <-
            est$Estimate[match(main_term, est$term)]
          
          # expected modifier terms, e.g. "sexual_orientation_17Bisexual"
          modifier_terms <- paste0(
            modifier,
            imp_estimates_m$modifier_level[rows]
          )
          
          # match interactions, allow reverse ordering of the variables
          idx <- match(
            paste(main_term, modifier_terms, sep = ":"),
            est$term
          )
          
          idx_reverse <- match(
            paste(modifier_terms, main_term, sep = ":"),
            est$term
          )
          
          idx[is.na(idx)] <- idx_reverse[is.na(idx)]
          
          # store interaction coefficients
          imp_estimates_m$estimate_em[rows] <- est$Estimate[idx]
        }
        
      }
      
      
      # vector to store bootstrap estimates for imputed dataset m
      # Create a copy of the result structure per bootstrap 
      n_result_rows <- nrow(imp_estimates_m)
      
      bootstrap_estimates_m <- imp_estimates_m[
        rep(seq_len(n_result_rows), times = B),
        ,
        drop = FALSE
      ]
      
      rownames(bootstrap_estimates_m) <- NULL
      
      bootstrap_estimates_m$boot <- rep(
        seq_len(B),
        each = n_result_rows
      )
      
      
      # clear the original estimates
      bootstrap_estimates_m$estimate_x <- NA_real_
      
      if (!is.null(modifier)) {
        bootstrap_estimates_m$estimate_em <- NA_real_
      }
      
      
      # fit models in bootstrap datasets
      
      for (b in seq_len(B)) {
        
        bootstrap_data <- bootstrap_participants(
          data = imp_df,
          id_var = id_var
        )
        
        for (i in seq_len(n_models)) {
          
          bootstrap_fit <- fit_lm(
            formula = model_grid$formula[[i]],
            data = bootstrap_data,
            weight_var = weight_var
          )
          
          # Works with or without a modifier
          est <- extract_term(
            bootstrap_fit,
            exposure = exposure,
            modifier = modifier
          )
          
          # Remove backticks for matching
          est$term <- gsub("`", "", est$term)
          
          # Identify the exposure main-effect term
          main_term <- est$term[!grepl(":", est$term, fixed = TRUE)]
          
          if (length(main_term) != 1) {
            stop(
              "Expected one exposure main effect coefficient."
            )
          }
          
          # Identify the outcome rows within this bootstrap replicate
          # Each replicate occupies n_result_rows consecutive rows
          rows <- (b - 1L) * n_result_rows +
            which(imp_estimates_m$outcome == model_grid$outcome[i])
          
          # Store exposure main effect
          bootstrap_estimates_m$estimate_x[rows] <-
            est$Estimate[match(main_term, est$term)]
          
          if (!is.null(modifier)) {
            
            modifier_terms <- paste0(
              modifier,
              bootstrap_estimates_m$modifier_level[rows]
            )
            
            # Match interactions in either variable order
            idx <- match(
              paste(main_term, modifier_terms, sep = ":"),
              est$term
            )
            
            idx_reverse <- match(
              paste(modifier_terms, main_term, sep = ":"),
              est$term
            )
            
            idx[is.na(idx)] <- idx_reverse[is.na(idx)]
            
            # Store interaction coefficients
            bootstrap_estimates_m$estimate_em[rows] <-
              est$Estimate[idx]
          }
        }
      }
      
      message("Completed imputation: ", m, " of ", M)
      
      # each worker returns the results for one imputation
      list(
        imp_estimates = imp_estimates_m,
        bootstrap_estimates = bootstrap_estimates_m
      )
    }
  )
  
  # calculate running time
  end_time <- Sys.time()
  
  message(
    "Total runtime: ",
    round(
      as.numeric(
        difftime(end_time, start_time, units = "mins")
      ),
      1
    ),
    " minutes"
  )
  
  
  # key columns for identifying result
  key_cols <- c("outcome", "x")
  
  if (!is.null(modifier)) {
    key_cols <- c(
      key_cols,
      "em", "reference_level", "modifier_level"
    )
  }
  
  estimate_cols <- if (is.null(modifier)) {
    "estimate_x"
  } else {
    c("estimate_x", "estimate_em")
  }
  
  
  # combine original estimates across imputations
  imp_estimates <- lapply(
    parallel_results,
    function(x) x$imp_estimates
  )
  names(imp_estimates) <- paste0("imp_", seq_len(M))
  
  
  # combine bootstrap estimates across imputations
  bootstrap_estimates <- lapply(
    parallel_results,
    function(x) x$bootstrap_estimates
  )
  names(bootstrap_estimates) <- paste0("imp_", seq_len(M))
  
  
  # Check coefficient columns across ALL imputations
  has_missing <- function(results) {
    any(vapply(
      results,
      function(x) anyNA(x[estimate_cols]),
      logical(1)
    ))
  }
  
  if (has_missing(imp_estimates) ||
      has_missing(bootstrap_estimates)) {
    warning(
      "Some original or bootstrap coefficients are NA. ",
      "Bootstrap SEs will be NA for coefficients with missing replicates."
    )
  }
  
  
  # calculate bootstrap SE separately within each imputation
  se_boot <- lapply(seq_len(M), function(m) {
    
    bootstrap_estimates[[m]] %>% 
      dplyr::group_by(
        dplyr::across(dplyr::all_of(key_cols))
      ) %>% 
      dplyr::summarise(
        dplyr::across(
          dplyr::all_of(estimate_cols),
          list(
            se = ~ stats::sd(.x, na.rm = FALSE),
            b = ~ sum(!is.na(.x))
          ),
          .names = "{.col}__{.fn}"
        ),
        .groups = "drop"
      ) %>% 
      tidyr::pivot_longer(
        cols = -dplyr::all_of(key_cols),
        names_to = c("coefficient", ".value"),
        names_sep = "__"
      ) %>% 
      dplyr::mutate(.imp = m)
  })
  
  names(se_boot) <- paste0("imp_", seq_len(M))
  
  
  # match original estimates to bootstrap SEs within each imputation
  join_cols <- c(key_cols, "coefficient")
  
  pooling_df <- dplyr::bind_rows(
    lapply(seq_len(M), function(m) {
      
      imp_long_m <- tidyr::pivot_longer(
        imp_estimates[[m]],
        cols = dplyr::all_of(estimate_cols),
        names_to = "coefficient",
        values_to = "estimate"
      )
      
      dplyr::left_join(
        imp_long_m,
        se_boot[[m]],
        by = join_cols
      )
    })
  )
  
  
  # assign a unique pooling term to each result, ensure that we are pooling the estimates of the same terms from each imputation
  term_lookup <- pooling_df |>
    dplyr::select(dplyr::all_of(join_cols)) |>
    dplyr::distinct() |>
    dplyr::mutate(
      term = paste0("parameter_", dplyr::row_number())
    )
  
  pooling_df <- dplyr::left_join(
    pooling_df,
    term_lookup,
    by = join_cols
  ) %>% 
    rename(std.error = se)
  
  
  # pool original estimates using bootstrap-derived SEs
  est_summary <- mice::pool.table(
    dplyr::select(
      pooling_df,
      .imp, term, estimate, std.error
    ),
    dfcom = Inf
  )
  
  # restore readable result labels
  est_summary <- dplyr::left_join(
    est_summary,
    term_lookup,
    by = "term"
  ) %>%
    dplyr::relocate(
      dplyr::all_of(setdiff(names(term_lookup), "term")),
      .before = 1
    ) %>% 
    dplyr::select(-term)
    
  
  # return results
  res <- list(
    imp_estimates = imp_estimates,
    bootstrap_estimates = bootstrap_estimates,
    se_boot = se_boot,
    pooling_df = pooling_df,
    est_summary = est_summary
  )
  
  res
}

