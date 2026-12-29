"param_sim" <- function(data, grp.var, index.var, km) {

  wis <- sort(unique(data[data[,grp.var] == 1 & !is.na(data[,index.var]),
                          index.var]))

  alphas <- rep(NA, length(wis))
  for (i in seq_along(alphas)) {
    wi <- wis[i]
    pos <- max(which(km$time <= wi))
    si <- km$surv[pos]
    alphas[i] <- 1 / si
  }
  alpha <- sum(alphas)
  res <- rep(NA, length(wis))
  pp <- cumsum(alphas / alpha)
  res <- list(wis = wis, pp = pp)
  return(res)
}
