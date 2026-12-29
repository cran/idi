"truncated_km" <- function(data, timevar, index.var) {

  data$dtime = NA
  data$etime = NA

  data[is.na(data[,index.var]),'dtime'] = data[is.na(data[,index.var]),timevar]
  data[is.na(data[,index.var]),'etime'] = 1

  data[!is.na(data[,index.var]),'dtime'] = data[!is.na(data[,index.var]),index.var]
  data[!is.na(data[,index.var]),'etime'] = 0

  times <- sort(unique(data[, 'dtime']))

  ntimes <- length(times)
  ys <- rep(NA, ntimes)
  ns <- rep(NA, ntimes)

  for (time in times) {
    j <- which(times == time)
    ys[j] <- nrow(data[data[, 'dtime'] >= time, ])
    ns[j] <-  nrow(data[data[, 'dtime'] == time & data[, 'etime'] == 1, ])
  }
  survs <- sapply(1:ntimes, function(i) {
    ifelse(ys[i] == 1, 1,
           1 - (ns[i] / ys[i]))})
  survs <- cumprod(survs)
  times <- c(0, times)
  survs <- c(1, survs)
  km <- data.frame("time" = times, "surv" = survs)
  return(km)
}
