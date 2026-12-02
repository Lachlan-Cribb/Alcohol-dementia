adjust_mnar_scores <- function(data, observed, baseline_sds, delta, max_follow_up) {
  adjusted <- copy(data)
  rows <- match(adjusted$shared_monash_id, observed$shared_monash_id)
  for (test in names(baseline_sds)) {
    shift <- delta * baseline_sds[[test]]
    for (visit in follow_up_visits(max_follow_up)) {
      column <- paste0("AV", visit, "_", test)
      missing <- is.na(observed[[column]][rows])
      scores <- as.double(adjusted[[column]])
      scores[missing] <- scores[missing] - shift
      set(adjusted, j = column, value = scores)
    }
  }
  adjusted
}
