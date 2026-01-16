learners <- c(
  "SL.mean",
  "SL.glm",
  "SL.bayesglm",
  "SL.mgcv",
  "SL.earth",
  "SL.polymars"
)

SL.mgcv <- function(
  Y,
  X,
  newX,
  family,
  obsWeights,
  deg.gam = 5,
  cts.num = 5,
  ...
) {
  cts.x <- apply(X, 2, function(x) (length(unique(x)) > cts.num))

  # Build smooth terms with appropriate k for each variable
  if (any(cts.x)) {
    smooth_terms <- sapply(colnames(X)[cts.x], function(v) {
      n_unique <- length(unique(X[[v]]))
      k <- min(deg.gam, n_unique - 1)
      if (k < 5) {
        # Too few unique values for a smooth, treat as linear
        v
      } else {
        paste0("s(", v, ", k=", k, ")")
      }
    })
  } else {
    smooth_terms <- NULL
  }

  linear_terms <- if (any(!cts.x)) colnames(X)[!cts.x] else NULL

  all_terms <- c(smooth_terms, linear_terms)
  gam.model <- as.formula(paste("Y ~", paste(all_terms, collapse = " + ")))

  fit.gam <- mgcv::gam(
    gam.model,
    data = X,
    family = family,
    weights = obsWeights,
    method = "REML"
  )
  pred <- mgcv::predict.gam(fit.gam, newdata = newX, type = "response")
  fit <- list(object = fit.gam)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.mgcv")
  return(out)
}

predict.SL.mgcv <- function(object, newdata, ...) {
  pred <- mgcv::predict.gam(
    object = object$object,
    newdata = newdata,
    type = "response"
  )
}

## Bayesglm

SL.bayesglm <- function(Y, X, newX, family, obsWeights, ...) {
  fit.glm <- arm::bayesglm(
    Y ~ .,
    data = X,
    family = family,
    weights = obsWeights,
    prior.scale = 1,
    prior.df = Inf,
    prior.scale.for.intercept = 10,
    prior.df.for.intercept = Inf,
    scaled = FALSE
  )
  pred <- predict(fit.glm, newdata = newX, type = "response")
  fit <- list(object = fit.glm)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.bayesglm")
  out
}
