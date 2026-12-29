#' @import ggplot2
#' @importFrom stats quantile terms
"plot_post" <- function(data, grp.var, index.var, type.ps, ps.weight = NULL, n = 100) {

  # Exclude non-initiators

  data = data[(data[,grp.var] == 0) |
                (data[,grp.var] == 1 & !is.na(data[,index.var])),]

  if(type.ps == "weighting"){
    # Inverse weighted empirical CDF quantile
    wquantile <- function(x, w, probs) {
      ord <- order(x)
      x <- x[ord]
      w <- w[ord]
      cum_w <- cumsum(w)

      vapply(probs, function(p) {
        if (p <= 0) return(x[1])
        x[which(cum_w >= p * sum(w))[1]]
      }, numeric(1))
    }
    quantile_Z0 <- quantile_Z1 <- NULL
    probs <- seq(0, 1, length.out = n)

    if(is.null(ps.weight)){
      q0 <- wquantile(x = data[data[,grp.var] == 0, index.var],
                      w = data[data[,grp.var] == 0, "ps_w"], probs)
      q1 <- wquantile(x = data[data[,grp.var] == 1, index.var],
                      w = data[data[,grp.var] == 1, "ps_w"], probs)
    }else{
      q0 <- wquantile(x = data[data[,grp.var] == 0, index.var],
                      w = data[data[,grp.var] == 0, ps.weight], probs)
      q1 <- wquantile(x = data[data[,grp.var] == 1, index.var],
                      w = data[data[,grp.var] == 1, ps.weight], probs)
    }

    qq_data <- data.frame(
      'probability' = probs,
      'quantile_Z0' = q0,
      'quantile_Z1' = q1
    )

    lim <- range(c(q0, q1))

    p <- ggplot2::ggplot(
      qq_data,
      ggplot2::aes(x = quantile_Z0, y = quantile_Z1)
    ) +
      ggplot2::geom_point(shape = 21, size = 4,
                          color = "black",
                          fill = "white") +
      ggplot2::geom_abline(
        slope = 1, intercept = 0,
        color = "red", linetype = "dashed", linewidth = 1
      ) +
      ggplot2::coord_equal(xlim = lim, ylim = lim) +
      labs(title = "Q-Q plot of the index time distribution \n",
           x = "\n Observed (Treated Cohort) \n",
           y = "\n Imputed (External Control Cohort) \n") +
      theme(
        panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        linewidth = 0, linetype = "solid"),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        legend.title=element_text(size=20),
        legend.text=element_text(size=15),
        legend.key.size = unit(0.5,'cm'),
        legend.key.width = unit(1.5,'cm'),
        title = element_text(size=20),
        axis.line.x = element_line(color="black", linewidth = 1),
        axis.line.y = element_line(color="black", linewidth = 1),
        axis.text = element_text(size=15),
        axis.title  = element_text(size=20),
        axis.ticks.length=unit(.3, "cm"),
        aspect.ratio=9/16
      )
  }else{
    probs <- seq(0, 1, length.out = n)

    q0 <- quantile(x = data[data[,grp.var] == 0, index.var], probs = probs)
    q1 <- quantile(x = data[data[,grp.var] == 1, index.var], probs = probs)

    qq_data <- data.frame(
      "probability" = probs,
      "quantile_Z0" = q0,
      "quantile_Z1" = q1
    )

    lim <- range(c(q0, q1))

    p <- ggplot2::ggplot(
      qq_data,
      ggplot2::aes(x = quantile_Z0, y = quantile_Z1)
    ) +
      ggplot2::geom_point(shape = 21, size = 4,
                          color = "black",
                          fill = "white") +
      ggplot2::geom_abline(
        slope = 1, intercept = 0,
        color = "red", linetype = "dashed", linewidth = 1
      ) +
      ggplot2::coord_equal(xlim = lim, ylim = lim) +
      labs(title = "Q-Q Plot of the Observed Truncation Times \n",
           x = "\nLater-phase Cohort \n",
           y = "\n External Control Cohort \n") +
      theme(
        panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        linewidth = 0, linetype = "solid"),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        legend.title=element_text(size=20),
        legend.text=element_text(size=15),
        legend.key.size = unit(0.5,'cm'),
        legend.key.width = unit(1.5,'cm'),
        title = element_text(size=20),
        axis.line.x = element_line(color="black", linewidth = 1),
        axis.line.y = element_line(color="black", linewidth = 1),
        axis.text = element_text(size=15),
        axis.title  = element_text(size=20),
        axis.ticks.length=unit(.3, "cm")
      )
  }
  return(p)
}

