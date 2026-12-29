#' @import ggplot2
"plot_surv" <- function (x, ...)
{
    times_surv <- unique(x$surv.est$Time)


    df1 = x$surv.est[x$surv.est$Strata == 1,]
    df0 = x$surv.est[x$surv.est$Strata == 0,]


    df1$n.censor = 0
    df0$n.censor = 0
    df1$Strata = 'SA'
    df0$Strata = 'EC'

    df_f = rbind(df1,df0)
    df_f$Strata <- factor(df_f$Strata)

    linetype = "solid"
    ylim = c(0,1)
    y.breaks = c(0,0.2,0.4,0.6,0.8,1)
    xlim = c(0,max(times_surv))

    if(x$type.boot == 1){
      plot_idi_out <- ggplot2::ggplot(df_f, ggplot2::aes(x = !!sym("Time"),
                                                         y = !!sym("Est"),
                                                         colour=!!sym("Strata"))) +
        geom_step(data = df_f,linewidth = 2, linetype = linetype)+
        ggplot2::scale_y_continuous(breaks = y.breaks, limits = ylim) +
        ggplot2::scale_color_manual(breaks=c("SA","EC"),
                                    values=c('red','#2C68B7'),
                                    labels = c('Treated Cohort',
                                               'External Control Cohort'),
                                    name = '')+
        ggplot2::coord_cartesian(xlim = xlim)+
        .geom_confint(data = df_f,
                      mapping = aes(x = !!sym("Time"), ymin = !!sym("Lower"),
                                    ymax = !!sym("Upper"),
                                    fill  = !!sym("Strata")), alpha = 0.3)+
        ggplot2::scale_fill_manual(breaks=c("SA","EC"),
                                   values=c('red',"#2C68B7"))+
        theme_minimal()+
        labs(title = "",
             x = "\nTime (months)",
             y = "Survival probability \n") +
        guides(
          color = guide_legend(
            direction = "horizontal",
            label.position = "left"
          ),
          fill = "none")+
        theme(
          panel.background = element_rect(fill = "white",
                                          colour = "white",
                                          linewidth = 0, linetype = "solid"),
          legend.position = "top",
          legend.title=element_text(size = 20),
          legend.text=element_text(size = 15),
          legend.key.size = unit(0.2,'cm'),
          legend.key.width = unit(1,'cm'),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          title = element_text(size=20),
          panel.grid.major = element_line(linewidth = 1),
          panel.grid.minor = element_line(linewidth = 0.2),
          axis.text = element_text(size=15),
          axis.title  = element_text(size=20),
          axis.ticks = element_line(color = "black", linewidth  = 1),
          axis.ticks.length=unit(0.15, "cm")
        )
    }else{
      plot_idi_out <- ggplot2::ggplot(df_f, ggplot2::aes(x = !!sym("Time"),
                                                         y = !!sym("Average"),
                                                         colour=!!sym("Strata"))) +
        geom_step(data = df_f,linewidth = 2, linetype = linetype)+
        ggplot2::scale_y_continuous(breaks = y.breaks, limits = ylim) +
        ggplot2::scale_color_manual(breaks=c("SA","EC"),
                                    values=c('red','#2C68B7'),
                                    labels = c('Treated Cohort',
                                               'External Control Cohort'),
                                    name = '')+
        ggplot2::coord_cartesian(xlim = xlim)+
        .geom_confint(data = df_f,
                      mapping = aes(x = !!sym("Time"), ymin = !!sym("Lower"),
                                    ymax = !!sym("Upper"),
                                    fill  = !!sym("Strata")), alpha = 0.3)+
        ggplot2::scale_fill_manual(breaks=c("SA","EC"),
                                   values=c('red',"#2C68B7"))+
        theme_minimal()+
        labs(title = "",
             x = "\nTime (months)",
             y = "Survival probability \n") +
        guides(
          color = guide_legend(
            direction = "horizontal",
            label.position = "left"
          ),
          fill = "none")+
        theme(
          panel.background = element_rect(fill = "white",
                                          colour = "white",
                                          linewidth = 0, linetype = "solid"),
          legend.position = "top",
          legend.title=element_text(size = 20),
          legend.text=element_text(size = 15),
          legend.key.size = unit(0.2,'cm'),
          legend.key.width = unit(1,'cm'),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          title = element_text(size=20),
          panel.grid.major = element_line(linewidth = 1),
          panel.grid.minor = element_line(linewidth = 0.2),
          axis.text = element_text(size=15),
          axis.title  = element_text(size=20),
          axis.ticks = element_line(color = "black", linewidth  = 1),
          axis.ticks.length=unit(0.15, "cm")
        )
    }




  return(plot_idi_out)
}


####

# The following piece of program is derived from the R package 'survminer' .
# by Alboukadel Kassambara, Marcin Kosinski,
# Przemyslaw Biecek, Scheipl Fabian

.geom_confint <- function (mapping = NULL, data = NULL, stat = "identity",
                           position = "identity", na.rm = FALSE, ...) {
  ggplot2::layer(mapping = mapping,
                 data = data,
                 stat = stat,
                 geom = GeomConfint,
                 position = position,
                 params = list(na.rm = na.rm, ...))
}
GeomConfint <- ggplot2::ggproto('GeomConfint', ggplot2::GeomRibbon,
                                required_aes = c("x", "ymin", "ymax"),
                                draw_group = function(self, data, panel_scales, coord, na.rm = FALSE) {
                                  if (na.rm) data <- data[stats::complete.cases(self$required_aes), ]
                                  data <- data[order(data$group, data$x), ]
                                  data <- self$stairstep_confint(data)
                                  if (!is.null(data$linewidth)) data$linewidth <- data$linewidth[1]
                                  if (!is.null(data$linetype)) data$linetype <- data$linetype[1]
                                  ggplot2::GeomRibbon$draw_group(data, panel_scales, coord, na.rm = na.rm)
                                },
                                stairstep_confint = function (data) {
                                  data <- as.data.frame(data)[order(data$x), ]
                                  n <- nrow(data)
                                  ys <- rep(1:n, each = 2)[-2 * n]
                                  xs <- c(1, rep(2:n, each = 2))
                                  data.frame(x = data$x[xs], ymin = data$ymin[ys], ymax = data$ymax[ys],
                                             data[xs, setdiff(names(data), c("x", "ymin", "ymax"))])
                                }
)
