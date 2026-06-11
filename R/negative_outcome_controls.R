## Study withdrawal negative outcome control
make_ltfu_outcome <- function(
  data,
  max_follow_up,
  id_col = "shared_monash_id"
) {
  visits <- follow_up_visits(max_follow_up)

  for (k in visits) {
    prefix <- paste0("AV", k, "_")
    ltfu_cens_var <- paste0(prefix, "Cind_Cens_Cens")
    data[, (ltfu_cens_var) := 0]
  }

  data[]
}
