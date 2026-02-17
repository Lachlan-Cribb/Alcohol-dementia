SL.bayesglm_norm <- function(Y, X, newX, family, obsWeights, ...) {
  #.SL.require("arm")
  fit.glm <- arm::bayesglm(
    Y ~ .,
    data = X,
    family = family,
    weights = obsWeights,
    prior.scale = 2,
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
