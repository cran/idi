#' @importFrom stats runif
"generate_time" <- function(n, param.sim) {
  wis <- param.sim[[1]]
  pp  <- param.sim[[2]]
  u <- runif(n, 0, 1)
  out <- rep(NA, n)
  for (it in 1:n) {
    out[it] <- wis[min(which(pp >= u[it]))]
  }
  return(out)
}
