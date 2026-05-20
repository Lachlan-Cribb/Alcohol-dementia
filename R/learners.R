## Learners for simulation (trimmed for speed)
sim_learners <- list(
  c("SL.mean", "All"),
  c("SL.glm_custom", "All"),
  c("SL.elasticnet", "All"),
  c("SL.earth", "All")
)

## learners for real analysis
learners <- list(
  c("SL.mean", "All"),
  c("SL.glm", "All"),
  c("SL.glm_custom", "All"),
  c("SL.bayesglm_norm", "All"),
  c("SL.elasticnet", "All"),
  c("SL.mgcv", "All"),
  c("SL.mgcv_numeric_time", "All"),
  c("SL.earth", "All"),
  c("SL.earth_numeric_time", "All")
)

## elastic net wrapper
SL.elasticnet <- function(...) {
  SL.glmnet(..., alpha = 0.5)
}

time_as_numeric <- function(data) {
  if ("time" %in% names(data)) {
    data$time <- as.numeric(as.character(data$time))
  }
  data
}

## GLM with custom formula
SL.glm_custom <- function(Y, X, newX, family, obsWeights, ...) {
  formula_terms <- character(0)

  if ("AgeAtRand" %in% colnames(X)) {
    formula_terms <- c(formula_terms, "I(AgeAtRand^2)", "I(AgeAtRand^3)")
  }

  formula <- if (length(formula_terms) == 0) {
    Y ~ .
  } else {
    as.formula(paste("Y ~ . +", paste(formula_terms, collapse = " + ")))
  }

  fit.glm <- stats::glm(
    formula,
    data = X,
    family = family,
    weights = obsWeights
  )

  pred <- predict(fit.glm, newdata = newX, type = "response")
  fit <- list(object = fit.glm)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.glm_custom")
  out
}

predict.SL.glm_custom <- function(object, newdata, ...) {
  predict(object$object, newdata = newdata, type = "response")
}

## MGCV gam wrapper
SL.mgcv <- function(
  Y,
  X,
  newX,
  family,
  obsWeights = NULL,
  id = NULL,
  degree = -1,
  continuous_values = 4,
  smooth_fn = "s",
  exclude_spline = NULL,
  method = "fREML",
  select = TRUE,
  gamma = 1,
  formula_rhs = NULL,
  ...
) {
  #SuperLearner:::.SL.require("mgcv")

  reload_gam <- FALSE

  # Check for GAM package's namespace and unload to ensure proper formula handling.
  # This is not ideal because it adds extra unnecessary computation, and may
  # not be 100% reversible.
  if (FALSE && isNamespaceLoaded("gam") && "package:gam" %in% search()) {
    #gam_ns = getNamespace("gam")
    reload_gam <- TRUE
    # Unload gam namespace to avoid any function name conflicts.
    unloadNamespace("gam")
  }

  if (is.null(formula_rhs)) {
    # Only spline numeric covariates; factors should enter as parametric terms.
    possible_vars <- setdiff(colnames(X), exclude_spline)
    spline_vars <- possible_vars[vapply(
      possible_vars,
      function(v) {
        x <- X[[v]]
        is.numeric(x) && length(unique(stats::na.omit(x))) >= continuous_values
      },
      logical(1)
    )]

    standard_vars <- setdiff(colnames(X), spline_vars)

    formula_spline <- NULL
    if (length(spline_vars) > 0) {
      # Cap k per variable at its number of unique values
      spline_terms <- vapply(
        spline_vars,
        function(v) {
          n_unique <- length(unique(X[[v]]))
          k_val <- if (degree == -1) min(10L, n_unique) else min(degree, n_unique)
          paste0(smooth_fn, "(", v, ", bs = 'cr', k = ", k_val, ")")
        },
        character(1)
      )
      formula_spline <- paste(spline_terms, collapse = " + ")
    }

    formula_std <- NULL
    # Check if we have any non-continuous vars.
    if (length(standard_vars) > 0) {
      formula_std <- paste(standard_vars, collapse = " + ")
    }

    formula_rhs <- paste(c(formula_spline, formula_std), collapse = " + ")
  }

  # Combine with a + between formulas, which is skipped if one side is NULL.
  # Specify outcome name to be _Y so that a covariate can be named "Y".
  # NOTE: mgcv doesn't seem to support `_Y` in its formula interface :/
  formula_str <- paste("Y ~ ", formula_rhs)

  exports <- c("s", "te", "ti", "t2", "gam.control", "gam.fit")

  # Copy these functions into this environment.
  # This does seem to resolve potential conflicts with package:gam.
  importIntoEnv(environment(), exports, asNamespace("mgcv"), exports)

  formula <- as.formula(formula_str)

  # NOTE: this can generate an error if there are too few observations per
  # covariate.
  fit <- mgcv::bam(
    formula,
    data = X,
    family = family,
    weights = obsWeights,
    method = method,
    select = select,
    gamma = gamma,
    discrete = TRUE
  )
  #})

  pred <- predict(fit, newdata = newX, type = "response")
  fit <- list(object = fit)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.mgcv")

  #if (reload_gam) {
  #  loadNamespace("gam")
  #}

  return(out)
}

## MGCV gam wrapper with numeric time
SL.mgcv_numeric_time <- function(
  Y,
  X,
  newX,
  family,
  obsWeights = NULL,
  id = NULL,
  degree = -1,
  continuous_values = 4,
  smooth_fn = "s",
  exclude_spline = NULL,
  method = "fREML",
  select = TRUE,
  gamma = 1,
  formula_rhs = NULL,
  ...
) {
  #SuperLearner:::.SL.require("mgcv")

  X <- time_as_numeric(X)
  newX <- time_as_numeric(newX)

  reload_gam <- FALSE

  # Check for GAM package's namespace and unload to ensure proper formula handling.
  # This is not ideal because it adds extra unnecessary computation, and may
  # not be 100% reversible.
  if (FALSE && isNamespaceLoaded("gam") && "package:gam" %in% search()) {
    #gam_ns = getNamespace("gam")
    reload_gam <- TRUE
    # Unload gam namespace to avoid any function name conflicts.
    unloadNamespace("gam")
  }

  if (is.null(formula_rhs)) {
    # Only spline numeric covariates; factors should enter as parametric terms.
    possible_vars <- setdiff(colnames(X), exclude_spline)
    spline_vars <- possible_vars[vapply(
      possible_vars,
      function(v) {
        x <- X[[v]]
        is.numeric(x) && length(unique(stats::na.omit(x))) >= continuous_values
      },
      logical(1)
    )]

    standard_vars <- setdiff(colnames(X), spline_vars)

    formula_spline <- NULL
    if (length(spline_vars) > 0) {
      # Cap k per variable at its number of unique values
      spline_terms <- vapply(
        spline_vars,
        function(v) {
          n_unique <- length(unique(X[[v]]))
          k_val <- if (degree == -1) min(10L, n_unique) else min(degree, n_unique)
          paste0(smooth_fn, "(", v, ", bs = 'cr', k = ", k_val, ")")
        },
        character(1)
      )
      formula_spline <- paste(spline_terms, collapse = " + ")
    }

    formula_std <- NULL
    # Check if we have any non-continuous vars.
    if (length(standard_vars) > 0) {
      formula_std <- paste(standard_vars, collapse = " + ")
    }

    formula_rhs <- paste(c(formula_spline, formula_std), collapse = " + ")
  }

  # Combine with a + between formulas, which is skipped if one side is NULL.
  # Specify outcome name to be _Y so that a covariate can be named "Y".
  # NOTE: mgcv doesn't seem to support `_Y` in its formula interface :/
  formula_str <- paste("Y ~ ", formula_rhs)

  exports <- c("s", "te", "ti", "t2", "gam.control", "gam.fit")

  # Copy these functions into this environment.
  # This does seem to resolve potential conflicts with package:gam.
  importIntoEnv(environment(), exports, asNamespace("mgcv"), exports)

  formula <- as.formula(formula_str)

  # NOTE: this can generate an error if there are too few observations per
  # covariate.
  fit <- mgcv::bam(
    formula,
    data = X,
    family = family,
    weights = obsWeights,
    method = method,
    select = select,
    gamma = gamma,
    discrete = TRUE
  )
  #})

  pred <- predict(fit, newdata = newX, type = "response")
  fit <- list(object = fit)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.mgcv_numeric_time", "SL.mgcv")

  #if (reload_gam) {
  #  loadNamespace("gam")
  #}

  return(out)
}

predict.SL.mgcv_numeric_time <- function(object, newdata, ...) {
  newdata <- time_as_numeric(newdata)
  predict(object$object, newdata = newdata, type = "response")
}

predict.SL.mgcv <- function(object, newdata, ...) {
  # SuperLearner:::.SL.require('mgcv')
  pred <- predict(object$object, newdata = newdata, type = "response")
  pred
}

SL.bayesglm_norm <- function(Y, X, newX, family, obsWeights, ...) {
  #.SL.require("arm")
  fit.glm <- arm::bayesglm(
    Y ~ .,
    data = X,
    family = family,
    weights = obsWeights,
    prior.scale = 1,
    prior.df = Inf,
    prior.df.for.intercept = Inf
  )
  pred <- predict(fit.glm, newdata = newX, type = "response")
  fit <- list(object = fit.glm)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.bayesglm")
  out
}

predict.SL.bayesglm <- function(object, newdata, ...) {
  predict(object$object, newdata = newdata, type = "response")
}

SL.earth <- function(
  Y,
  X,
  newX,
  family,
  obsWeights,
  id,
  degree = 2,
  penalty = 3,
  nk = max(21, 2 * ncol(X) + 1),
  pmethod = "backward",
  nfold = 0,
  ncross = 1,
  minspan = 0,
  endspan = 0,
  ...
) {
  if (family$family == "gaussian") {
    fit.earth <- earth::earth(
      x = X,
      y = Y,
      degree = degree,
      nk = nk,
      penalty = penalty,
      pmethod = pmethod,
      nfold = nfold,
      ncross = ncross,
      minspan = minspan,
      endspan = endspan
    )
  }
  if (family$family == "binomial") {
    fit.earth <- earth::earth(
      x = X,
      y = Y,
      degree = degree,
      nk = nk,
      penalty = penalty,
      pmethod = pmethod,
      nfold = nfold,
      ncross = ncross,
      minspan = minspan,
      endspan = endspan,
      glm = list(family = binomial)
    )
  }
  if (family$family == "quasibinomial") {
    fit.earth <- earth::earth(
      x = X,
      y = Y,
      degree = degree,
      nk = nk,
      penalty = penalty,
      pmethod = pmethod,
      nfold = nfold,
      ncross = ncross,
      minspan = minspan,
      endspan = endspan,
      glm = list(family = quasibinomial)
    )
  }
  pred <- predict(fit.earth, newdata = newX, type = "response")
  fit <- list(object = fit.earth)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.earth")
  return(out)
}

SL.earth_numeric_time <- function(
  Y,
  X,
  newX,
  family,
  obsWeights,
  id,
  degree = 2,
  penalty = 3,
  nk = max(21, 2 * ncol(X) + 1),
  pmethod = "backward",
  nfold = 0,
  ncross = 1,
  minspan = 0,
  endspan = 0,
  ...
) {
  X <- time_as_numeric(X)
  newX <- time_as_numeric(newX)

  if (family$family == "gaussian") {
    fit.earth <- earth::earth(
      x = X,
      y = Y,
      degree = degree,
      nk = nk,
      penalty = penalty,
      pmethod = pmethod,
      nfold = nfold,
      ncross = ncross,
      minspan = minspan,
      endspan = endspan
    )
  }
  if (family$family == "binomial") {
    fit.earth <- earth::earth(
      x = X,
      y = Y,
      degree = degree,
      nk = nk,
      penalty = penalty,
      pmethod = pmethod,
      nfold = nfold,
      ncross = ncross,
      minspan = minspan,
      endspan = endspan,
      glm = list(family = binomial)
    )
  }
  if (family$family == "quasibinomial") {
    fit.earth <- earth::earth(
      x = X,
      y = Y,
      degree = degree,
      nk = nk,
      penalty = penalty,
      pmethod = pmethod,
      nfold = nfold,
      ncross = ncross,
      minspan = minspan,
      endspan = endspan,
      glm = list(family = quasibinomial)
    )
  }
  pred <- predict(fit.earth, newdata = newX, type = "response")
  fit <- list(object = fit.earth)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.earth_numeric_time", "SL.earth")
  return(out)
}

predict.SL.earth_numeric_time <- function(object, newdata, ...) {
  newdata <- time_as_numeric(newdata)
  predict(object$object, newdata = newdata, type = "response")
}
