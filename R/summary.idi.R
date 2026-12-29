#' Summary function for an IDI object
#' @aliases summary.idi
#' @usage
#' \method{summary}{idi}(object, ...)
#' @param object An object of class "idi"
#' @param ... other unused arguments
#' @return Summary
#' @seealso \code{\link{idi}}
##' @export
"summary.idi" <- function (object, ...)
{
  fmt <- function(x){
    out <- format(round(x,3),nsmall = 3)
    return(out)
  }

  x <- object
  if (!inherits(x, "idi")){
    stop("Object must be of class 'idi'")
  }
  q_n <- qnorm(p = .975, mean = 0, sd = 1)

  cat("Index Date Imputation for Externally Controlled Trial. \n\n")
  if(!('ps.weight' %in% names(x))){
    cat("Propensity-score adjustment method: ", x$type.ps, "\n")
    if(x$type.ps != 'none'){
      cat("Estimand: ", x$estimand, "\n\n")
    }else{
      cat('\n')
    }
  }else{
    cat("Propensity-score adjustment method: ", x$type.ps, "with pre-specified weights", "\n\n")
  }
  cat("Imputation averaging method: ", x$type.boot, "\n\n")
  cat("----------------------------------- \n\n")
  cat("Initial number of observations: ", nrow(x$data), "\n")
  cat(" Single-arm trial: ", nrow( x$data[x$data[, x$vars[["group"]]] == 1,]),"\n")
  cat(" External Control Cohort: ", nrow( x$data[x$data[, x$vars[["group"]]] == 0,]),"\n\n")
  if(x$type.ps == "weighting"){
    cat("Effective Sample Size after IDI: ", "\n")
    cat("   Average: ", x$sample.sizes[[1]][1],"\n")
    cat("   Range: (",x$sample.sizes[[1]][2],", ",x$sample.sizes[[1]][3],")","\n",sep = "")
    cat(" Treated Cohort: ", x$sample.sizes[[2]],"\n")
    cat(" External Control Cohort: ","\n")
    cat("   Average: ", x$sample.sizes[[3]][1],"\n")
    cat("   Range: (",x$sample.sizes[[3]][2],", ",x$sample.sizes[[3]][3],")",
        "\n\n",sep = "")
  }else{
    cat("Average number of observations after IDI: ", "\n")
    cat("   Average: ", x$sample.sizes[[1]][1],"\n")
    cat("   Range: (",x$sample.sizes[[1]][2],", ",x$sample.sizes[[1]][3],")","\n",sep = "")
    cat(" Treated Cohort: ", x$sample.sizes[[2]],"\n")
    cat(" External Control Cohort: ","\n")
    cat("   Average: ", x$sample.sizes[[3]][1],"\n")
    cat("   Range: (",x$sample.sizes[[3]][2],", ",x$sample.sizes[[3]][3],")",
        "\n\n",sep = "")
  }
  cat("----------------------------------- \n\n")
  cat("List of variables:", "\n\n")
  cat(" Group variable: ", "'",x$vars[["group"]],"'", "\n",sep = "")
  cat(" Time variable: ", "'", x$vars[["time"]], "'", "\n", sep = "")
  cat(" Event variable: ", "'", x$vars[["event"]], "'", "\n", sep = "")
  cat(" Index date variable: ", "'", x$vars[["index"]], "'", "\n", sep = "")
  if(x$type.ps != 'none'){
    output <- paste(" Predictors:", paste0("'", x$vars[["predictors"]], "'", collapse = ", "))
    cat(output, "\n\n")
  }else{
    cat('\n')
  }
  if(x$data.only == FALSE){
    cat("----------------------------------- \n\n")
    cat("Treatment effect: \n\n")
    cat("Log-hazard ratio: ", "Est = ", fmt(x$log.HR[[1]]), ", Std.err = ",
        fmt(x$log.HR[[2]]), ", CI = ",
        paste("(",fmt(x$log.HR[[4]]), ", ",
              fmt(x$log.HR[[5]]), ")",sep =""), "\n", sep ="")
    cat("Hazard ratio: ","Est = ", fmt(x$HR[[1]]), ", Std.err = ", fmt(x$HR[[2]]), ", CI = ",
        paste("(",fmt(x$HR[[4]]), ", ",
              fmt(x$HR[[5]]), ")",sep =""),"\n\n", sep ="")
    cat("Median survival times: \n\n")
    print(x$median.surv, digits = 4)
  }else{
    cat("----------------------------------- \n\n")
    cat("No analysis performed. Number of returned datasets: ", length(x$data.boot), "\n\n", sep="")
    cat("----------------------------------- \n\n")
  }

  return(invisible())
}
