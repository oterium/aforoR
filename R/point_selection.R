#' Select Discriminative Points for Functional Data Classification (Delaigle, Hall & Bathia)
#'
#' Implements the Delaigle, Hall & Bathia (2012) componentwise feature-selection algorithm
#' to identify a parsimonious subset of contour or wavelet indices that maximize
#' group classification accuracy while avoiding redundancy.
#'
#' @param data An object of class \code{fdata} or a matrix where each row is an observation.
#' @param grouping A factor specifying the class labels for each observation.
#' @param method Classification method to use. One of "lda", "qda", "NaiveBayes",
#'               "logistic", "knn", "svm".
#' @param cv Logical. If TRUE, use cross-validation to estimate error.
#' @param p Numeric. Stopping criterion. Stop when improvement is less than p * error.
#' @param delta_t Numeric. Minimum distance between selected points (as a fraction of total points).
#' @param mean_error Metric for error. Either "mtotal" (overall error) or "mgroups" (mean error per group).
#' @param parallel Logical. If TRUE, use parallel processing (supported on Windows via \code{parLapply} or Unix via \code{mclapply}).
#' @param n_cores Optional integer. Number of cores to use when \code{parallel = TRUE}. If NULL, automatically detected and safely constrained to CRAN/CI limits.
#'
#' @details
#' While depth-based componentwise classification is also available in the
#' \pkg{ddalpha} package via \code{ddalpha::compclassf.train()}
#' (Pokotylo, Mozharovskyi, & Dyckerhoff, 2019,
#' \doi{10.18637/jss.v091.i05}), \code{select_points_dhb()} provides a
#' lightweight, MIT-licensed implementation tailored directly to AFORO
#' contour and wavelet matrices (\eqn{N \times 512}), supporting additional
#' classifiers (\code{"svm"}, \code{"NaiveBayes"}, \code{"logistic"}), balanced
#' per-group error (\code{"mgroups"}), and direct extraction of anatomical point
#' indices.
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{selected_indices}: Indices of the selected points.
#'     \item \code{error_path}: Vector of error rates at each iteration.
#'     \item \code{confusion_matrix}: Final confusion matrix using cross-validation.
#'   }
#' @references
#' Delaigle, A., Hall, P., & Bathia, N. (2012). Componentwise classification and clustering of functional data.
#' \emph{Biometrika}, 99(2), 299-313. \doi{10.1093/biomet/ass003}.
#'
#' Pokotylo, O., Mozharovskyi, P., & Dyckerhoff, R. (2019). Depth and depth-based classification
#' with R package ddalpha. \emph{Journal of Statistical Software}, 91(5), 1-46.
#' \doi{10.18637/jss.v091.i05}.
#' @export
#' @importFrom stats predict na.omit
#' @examples
#' \donttest{
#' if (requireNamespace("MASS", quietly = TRUE)) {
#'   data("Aphanopus_W5")
#'   sub_idx <- c(1:15, 72:86)
#'   col_idx <- seq(3, 514, by = 8)
#'   res <- select_points_dhb(
#'     data = Aphanopus_W5[sub_idx, col_idx],
#'     grouping = Aphanopus_W5$Species[sub_idx],
#'     method = "lda",
#'     p = 0.05,
#'     parallel = FALSE
#'   )
#'   print(res$selected_indices)
#' }
#' }
select_points_dhb <- function(data, grouping, method = "lda", cv = TRUE,
                              p = 0.01, delta_t = 0.01, mean_error = "mgroups",
                              parallel = FALSE, n_cores = NULL) {
    method <- match.arg(method, c("lda", "qda", "NaiveBayes", "logistic", "knn", "svm"))
    mean_error <- match.arg(mean_error, c("mgroups", "mtotal"))

    if (!is.logical(cv) || length(cv) != 1 || is.na(cv)) {
        stop("cv must be a logical value (TRUE or FALSE)")
    }
    if (!is.logical(parallel) || length(parallel) != 1 || is.na(parallel)) {
        stop("parallel must be a logical value (TRUE or FALSE)")
    }
    if (!is.numeric(p) || length(p) != 1 || is.na(p) || p <= 0) {
        stop("p must be a positive numeric value")
    }
    if (!is.numeric(delta_t) || length(delta_t) != 1 || is.na(delta_t) || delta_t <= 0 || delta_t >= 1) {
        stop("delta_t must be a numeric value between 0 and 1")
    }

    # Ensure fda.usc is available if data is fdata
    if (inherits(data, "fdata")) {
        if (!requireNamespace("fda.usc", quietly = TRUE)) {
            stop("Package 'fda.usc' is required for fdata objects. Please install it.")
        }
        x_data <- data$data
    } else {
        x_data <- as.matrix(data)
    }

    if (!is.numeric(x_data)) {
        stop("data must be numeric")
    }
    if (any(is.na(x_data))) {
        stop("data cannot contain NA values")
    }
    if (any(is.infinite(x_data))) {
        stop("data cannot contain infinite values")
    }

    if (any(is.na(grouping))) {
        stop("grouping cannot contain NA values")
    }
    grouping <- as.factor(grouping)
    if (nrow(x_data) != length(grouping)) {
        stop("nrow(data) must match length(grouping)")
    }
    if (nrow(x_data) < 2) {
        stop("data must contain at least 2 observations")
    }
    if (ncol(x_data) < 1) {
        stop("data must contain at least 1 variable/column")
    }
    if (length(levels(grouping)) < 2) {
        stop("grouping must contain at least 2 distinct classes")
    }

    n_points <- ncol(x_data)
    delta_idx <- max(1, floor(delta_t * n_points))

    # helper for error calculation
    calc_ferror <- function(groups, pred, metric) {
        tab <- table(groups, pred)
        if (metric == "mtotal") {
            return(1 - sum(diag(tab)) / sum(tab))
        } else {
            # mgroups: mean error of groups
            diag_vals <- diag(tab)
            row_sums <- rowSums(tab)
            # avoid division by zero
            group_errors <- 1 - (diag_vals / ifelse(row_sums == 0, 1, row_sums))
            return(mean(group_errors))
        }
    }

    # Wrapper for classification methods
    run_discriminant <- function(x_train, groups, method, cv_opt) {
        # Ensure necessary packages are available
        pkg <- switch(method,
            "lda" = "MASS",
            "qda" = "MASS",
            "NaiveBayes" = "klaR",
            "logistic" = "nnet",
            "knn" = "class",
            "svm" = "e1071"
        )

        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(sprintf("Package '%s' is required for method '%s'.", pkg, method))
        }

        if (method == "lda") {
            if (cv_opt) {
                fit <- MASS::lda(x_train, grouping = groups, CV = TRUE)
                return(fit$class)
            } else {
                fit <- MASS::lda(x_train, grouping = groups)
                return(predict(fit, x_train)$class)
            }
        } else if (method == "qda") {
            if (cv_opt) {
                fit <- MASS::qda(x_train, grouping = groups, CV = TRUE)
                return(fit$class)
            } else {
                fit <- MASS::qda(x_train, grouping = groups)
                return(predict(fit, x_train)$class)
            }
        } else if (method == "NaiveBayes") {
            # Naive Bayes CV manual implementation (as in original)
            if (cv_opt) {
                preds <- sapply(seq_along(groups), function(i) {
                    fit <- klaR::NaiveBayes(x_train[-i, , drop = FALSE], grouping = groups[-i])
                    as.character(predict(fit, x_train[i, , drop = FALSE])$class)
                })
                return(factor(preds, levels = levels(groups)))
            } else {
                fit <- klaR::NaiveBayes(x_train, grouping = groups)
                return(predict(fit, x_train)$class)
            }
        } else if (method == "logistic") {
            if (cv_opt) {
                preds <- sapply(seq_along(groups), function(i) {
                    fit <- nnet::multinom(groups[-i] ~ ., data = as.data.frame(x_train[-i, , drop = FALSE]), trace = FALSE)
                    as.character(predict(fit, as.data.frame(x_train[i, , drop = FALSE])))
                })
                return(factor(preds, levels = levels(groups)))
            } else {
                fit <- nnet::multinom(groups ~ ., data = as.data.frame(x_train), trace = FALSE)
                return(predict(fit, as.data.frame(x_train)))
            }
        } else if (method == "knn") {
            k_val <- min(length(levels(groups)), nrow(x_train) - 1)
            if (k_val < 1) k_val <- 1
            if (cv_opt) {
                return(class::knn.cv(train = x_train, cl = groups, k = k_val))
            } else {
                return(class::knn(train = x_train, test = x_train, cl = groups, k = k_val))
            }
        } else if (method == "svm") {
            # Simple SVM without tuning for performance during selection
            if (cv_opt) {
                preds <- sapply(seq_along(groups), function(i) {
                    fit <- e1071::svm(x_train[-i, , drop = FALSE], groups[-i])
                    as.character(predict(fit, x_train[i, , drop = FALSE]))
                })
                return(factor(preds, levels = levels(groups)))
            } else {
                fit <- e1071::svm(x_train, groups)
                return(predict(fit, x_train))
            }
        }
    }

    # Determine number of cores respecting CRAN/CI limits
    actual_cores <- 1L
    if (parallel) {
        chk_limit <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
        limit_2 <- nzchar(chk_limit) && chk_limit != "false"

        if (!is.null(n_cores)) {
            if (!is.numeric(n_cores) || length(n_cores) != 1 || is.na(n_cores) || n_cores < 1) {
                stop("n_cores must be a positive integer")
            }
            actual_cores <- as.integer(n_cores)
        } else {
            detected <- parallel::detectCores()
            actual_cores <- if (is.na(detected) || detected < 2) 1L else (detected - 1L)
        }

        if (limit_2) {
            actual_cores <- min(actual_cores, 2L)
        }
    }

    # Windows parallel cluster initialization
    cl <- NULL
    if (parallel && .Platform$OS.type != "unix") {
        cl <- parallel::makeCluster(actual_cores)
        on.exit({
            if (!is.null(cl)) {
                try(parallel::stopCluster(cl), silent = TRUE)
                cl <- NULL
            }
        }, add = TRUE)
        parallel::clusterExport(cl, varlist = c("x_data", "grouping", "method", "cv", "mean_error", "run_discriminant", "calc_ferror"), envir = environment())
    }

    find_best_next_point <- function(available_indices, current_indices) {
        eval_point <- function(idx) {
            test_indices <- c(current_indices, idx)
            preds <- run_discriminant(x_data[, test_indices, drop = FALSE], grouping, method, cv)
            calc_ferror(grouping, preds, mean_error)
        }

        if (parallel) {
            if (.Platform$OS.type == "unix") {
                errors <- parallel::mclapply(available_indices, eval_point, mc.cores = actual_cores)
            } else {
                # Windows parallel - reuse cl
                errors <- parallel::parLapply(cl, available_indices, eval_point)
            }
        } else {
            errors <- lapply(available_indices, eval_point)
        }

        errors <- unlist(errors)
        best_idx <- available_indices[which.min(errors)]
        return(list(error = min(errors), index = best_idx))
    }

    # Sequential phase
    M <- 1:n_points
    selected_tn <- c()
    error_history <- c()

    # r=1
    step1 <- find_best_next_point(M, c())
    error_history <- c(error_history, step1$error)
    selected_tn <- c(selected_tn, step1$index)

    # Iterative selection
    while (TRUE) {
        # Exclude indices within 2 * delta_idx of ANY already selected point
        excluded <- vapply(M, function(m) any(abs(m - selected_tn) < (2 * delta_idx)), logical(1))
        M_available <- setdiff(M[!excluded], selected_tn)

        if (length(M_available) == 0) break

        step <- find_best_next_point(M_available, selected_tn)

        # Stopping criterion
        improvement <- (error_history[length(error_history)] - step$error)
        if (improvement < p * error_history[length(error_history)]) {
            break
        }

        error_history <- c(error_history, step$error)
        selected_tn <- c(selected_tn, step$index)

        # QDA constraint: can't have more points than samples in smallest group - 2
        if (method == "qda") {
            min_group_size <- min(table(grouping))
            if (length(selected_tn) >= min_group_size - 2) break
        }

        # Limit maximum points to avoid overfitting and computational cost
        if (length(selected_tn) >= 10) break
    }

    # Refinement Phase (simplified and modernized)
    if (length(selected_tn) >= 2 && length(selected_tn) <= 4) {
        buffer_size <- if (length(selected_tn) <= 3) 10 else 5

        # Create search ranges around selected points
        ranges <- lapply(selected_tn, function(idx) {
            low <- max(1, idx - 2 * delta_idx * buffer_size)
            high <- min(n_points, idx + 2 * delta_idx * buffer_size)
            seq(low, high, by = max(1, 2 * delta_idx))
        })

        # Generate combinations using expand.grid, excluding duplicate indices
        grid <- do.call(expand.grid, ranges)
        valid_rows <- apply(grid, 1, function(r) length(unique(r)) == length(r))
        grid <- grid[valid_rows, , drop = FALSE]

        if (nrow(grid) > 0) {
            # Function to evaluate a combination
            eval_comb <- function(row_idx) {
                indices <- as.numeric(grid[row_idx, ])
                preds <- run_discriminant(x_data[, indices, drop = FALSE], grouping, method, cv)
                calc_ferror(grouping, preds, mean_error)
            }

            if (parallel) {
                # Re-use or create cluster for grid search if necessary
                if (.Platform$OS.type == "unix") {
                    grid_errors <- parallel::mclapply(seq_len(nrow(grid)), eval_comb, mc.cores = actual_cores)
                } else {
                    # Export grid to the existing cl cluster
                    parallel::clusterExport(cl, varlist = "grid", envir = environment())
                    grid_errors <- parallel::parLapply(cl, seq_len(nrow(grid)), eval_comb)
                }
            } else {
                grid_errors <- lapply(seq_len(nrow(grid)), eval_comb)
            }

            grid_errors <- unlist(grid_errors)
            best_row <- which.min(grid_errors)

            if (grid_errors[best_row] < error_history[length(error_history)]) {
                error_history[length(error_history)] <- grid_errors[best_row]
                selected_tn <- as.numeric(grid[best_row, ])
            }
        }
    }

    # Final cross-validation confusion matrix
    final_preds <- run_discriminant(x_data[, selected_tn, drop = FALSE], grouping, method, cv_opt = TRUE)
    conf_matrix <- table(groups = grouping, predicted = final_preds)

    if (!is.null(cl)) {
        try(parallel::stopCluster(cl), silent = TRUE)
        cl <- NULL
    }

    return(list(
        selected_indices = selected_tn,
        error_path = error_history,
        confusion_matrix = conf_matrix
    ))
}
