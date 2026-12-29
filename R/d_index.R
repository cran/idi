"d_index" <- function(x, alphas, alpha, vect.lt, km) {
  if (x < min(km$time)) return(0)
  if (x >= max(km$time)) return(1)
  res <- 0
  for (i in seq_along(alphas)) res <- res + alphas[i] *
    (1 * vect.lt[i] <= x)
  res <- res / alpha
  return(res)
}
