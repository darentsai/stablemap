#' Age Effect
#'
#' @param age index of age groups
#' @param n_age number of age groups
#' @param min_rate rate in the first age group
#' @param rr ratio of the rate in the last age group to that in the first age group
#'
#' @return age-specific disease rate
#'
#' @name age_ef
#' @export
#'
exp_age_ef <- function(age, n_age, min_rate = 25e-5, rr = 10) {
  if(n_age == 1)
    res <- log(min_rate)
  else
    res <- log(min_rate) + log(rr) / (n_age - 1) * (age - 1)

  rate <- exp(res)
  return(rate)
}
