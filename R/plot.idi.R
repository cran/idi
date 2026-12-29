#' Plot function for an IDI object
#' Plots the diagnostic plots of an IDI object, as well as the
#' associated estimated survival curves.
#' @aliases plot.idi
#' @usage
#' \method{plot}{idi}(x, ...)
#' @param x An object of class "idi"
#' @param ... other unused arguments
#' @return Plots
#' @seealso \code{\link{idi}}
##' @export
"plot.idi" <- function (x, ...)
{
  if (!inherits(x, "idi"))
    stop("Object must be of class 'idi'")

  if(x$data.only == FALSE){

    if(x$type.ps != 'none'){
      plot(x$index.diag.plot)
      plot(x$smds.plot)
      plot(x$surv.plot)
    }else{
      plot(x$index.diag.plot)
      plot(x$surv.plot)
    }

  }else{
    if(x$type.ps != 'none'){
      plot(x$index.diag.plot)
      plot(x$smds.plot)
    }else{
      plot(x$index.diag.plot)
    }
  }


  return(invisible())
}
