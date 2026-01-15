learners <- c(
  "SL.glm",
  "SL.mean",
  "SL.gam",
  "SL.earth",
  "SL.polymars",
  "SL.glmnet"
)

SL.undersmoothed_lasso <- function(
  Y,
  X,
  newX,
  family,
  obsWeights,
  id,
  alpha = 1,
  nlambda = 100,
  ...
) {
  if (!is.matrix(X)) {
    X <- model.matrix(~ -1 + ., X)
    newX <- model.matrix(~ -1 + ., newX)
  }
  fit <- glmnet::glmnet(
    x = X,
    y = Y,
    weights = obsWeights,
    lambda = NULL,
    family = family$family,
    alpha = alpha,
    nlambda = nlambda,
    ...
  )
  # Undersmooth: use smallest lambda (last in sequence)
  selected_lambda <- fit$lambda[length(fit$lambda)]
  pred <- predict(
    fit,
    newx = newX,
    type = "response",
    s = selected_lambda
  )
  fit_out <- list(object = fit, selected_lambda = selected_lambda)
  class(fit_out) <- "SL.undersmoothed_glmnet"
  out <- list(pred = pred, fit = fit_out)
  return(out)
}

SL.undersmoothed_ridge <- function(..., alpha = 0) {
  SL.undersmoothed_lasso(..., alpha = alpha)
}

predict.SL.undersmoothed_glmnet <- function(
  object,
  newdata,
  remove_extra_cols = T,
  add_missing_cols = T,
  ...
) {
  if (!is.matrix(newdata)) {
    newdata <- model.matrix(~ -1 + ., newdata)
  }
  original_cols = rownames(object$object$beta)
  if (remove_extra_cols) {
    extra_cols = setdiff(colnames(newdata), original_cols)
    if (length(extra_cols) > 0) {
      warning(paste(
        "Removing extra columns in prediction data:",
        paste(extra_cols, collapse = ", ")
      ))
      newdata = newdata[, !colnames(newdata) %in% extra_cols, drop = FALSE]
    }
  }
  if (add_missing_cols) {
    missing_cols = setdiff(original_cols, colnames(newdata))
    if (length(missing_cols) > 0) {
      warning(paste(
        "Adding missing columns in prediction data:",
        paste(missing_cols, collapse = ", ")
      ))
      new_cols = matrix(0, nrow = nrow(newdata), ncol = length(missing_cols))
      colnames(new_cols) = missing_cols
      newdata = cbind(newdata, new_cols)
      newdata = newdata[, original_cols, drop = FALSE]
    }
  }
  pred <- predict(
    object$object,
    newx = newdata,
    type = "response",
    s = object$selected_lambda
  )
  return(pred)
}
