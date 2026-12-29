#' @import ggplot2
require(ggplot2)
"plot_covariate_imbalance" <- function(data,
                                       list.data.ps,
                                       formula,
                                       index.var,
                                       type.ps,
                                       ps.weight = NULL) {


  # Extract the response and predictor variables from the formula
  response.var <- as.character(formula[[2]])
  predictor.vars <- attr(terms(formula), "term.labels")

  # exclude non initiators
  data = data[(data[,response.var] == 0) |
                (data[,response.var] == 1 & !is.na(data[,index.var])), ]

  list.data.ps = lapply(list.data.ps,function(data){
    data = data[(data[,response.var] == 0) |
                  (data[,response.var] == 1 & !is.na(data[,index.var])), ]
    return(data)
  })

  #remove interaction terms
  predictor.vars <- predictor.vars[!grepl(":", predictor.vars)]
  # Check if the response variable is binary
  if (length(unique(data[[response.var]])) != 2) {
    stop("The response variable must be binary.")
  }

  # Initialize mean differences
  mean_diffs <- lapply(predictor.vars,function(var){
    if(is.numeric(data[[var]])){
      ll = list(var, 0)
    }else{
      levels <- unique(data[[var]])
      ll = vector("list",length = 1 + length(levels))
      ll[[1]] = var
      for(k in 1:length(levels)){
        ll[[1+k]] = list(paste(var,' : ', levels[k], sep = '' ),0)
      }
    }
    ll
  })
  mean.diffs.ps <- mean_diffs

  # Function to calculate standardized mean difference for a covariate
  calculate_smd <- function(data, response.var, covariate, type.ps) {
    if(type.ps %in% c("matching","none")){
      if (is.numeric(data[[covariate]])) {
        m0 <- mean(data[data[[response.var]] == 0, covariate], na.rm = TRUE)
        m1 <- mean(data[data[[response.var]] == 1, covariate], na.rm = TRUE)
        sd0 <- sd(data[data[[response.var]] == 0, covariate], na.rm = TRUE)
        sd1 <- sd(data[data[[response.var]] == 1, covariate], na.rm = TRUE)

        l0 <- sum(data[[response.var]] == 0)
        l1 <- sum(data[[response.var]] == 1)
        s_p <- sqrt(((l0 - 1) * sd0^2 + (l1 - 1) * sd1^2) / (l0 + l1 - 2))
        return((m0 - m1) / s_p)

      } else {
        # Convert categorical variable to binary indicators
        levels <- unique(data[[covariate]])
        smd_values <- sapply(levels, function(level) {
          m0 <- mean(data[data[[response.var]] == 0, covariate] == level, na.rm = TRUE)
          m1 <- mean(data[data[[response.var]] == 1, covariate] == level, na.rm = TRUE)
          sd0 <- sd(data[data[[response.var]] == 0, covariate] == level, na.rm = TRUE)
          sd1 <- sd(data[data[[response.var]] == 1, covariate] == level, na.rm = TRUE)
          l0 <- sum(data[[response.var]] == 0)
          l1 <- sum(data[[response.var]] == 1)
          s_p <- sqrt(((l0 - 1) * sd0^2 + (l1 - 1) * sd1^2) / (l0 + l1 - 2))
          return((m0 - m1) / s_p)
        })
        return(as.numeric(smd_values))
      }
    }else{
      weighted_mean <- function(x, w) {
        sum(x * w) / sum(w)
      }
      weighted_sd <- function(x, w) {
        m <- weighted_mean(x, w)
        sqrt(sum(w * (x - m)^2) / sum(w))
      }

      if(is.null(ps.weight)){
        if (is.numeric(data[[covariate]])) {
          m0 <- weighted_mean(data[data[[response.var]] == 0, covariate], data[data[[response.var]] == 0, "ps_w"])
          m1 <- weighted_mean(data[data[[response.var]] == 1, covariate], data[data[[response.var]] == 1, "ps_w"])

          # Unweighted pooled SD
          sd0 <- sd(data[data[[response.var]] == 0, covariate])
          sd1 <- sd(data[data[[response.var]] == 1, covariate])


          l0 <- sum(data[[response.var]] == 0)
          l1 <- sum(data[[response.var]] == 1)
          s_p <- sqrt(((l0 - 1) * sd0^2 + (l1 - 1) * sd1^2) / (l0 + l1 - 2))
          return((m0 - m1) / s_p)

        } else {
          # Convert categorical variable to binary indicators
          levels <- unique(data[[covariate]])
          smd_values <- sapply(levels, function(level) {

            m0 <- weighted_mean(data[data[[response.var]] == 0, covariate] == level, data[data[[response.var]] == 0, "ps_w"])
            m1 <- weighted_mean(data[data[[response.var]] == 1, covariate] == level, data[data[[response.var]] == 1, "ps_w"])

            # Unweighted pooled SD
            sd0 <- sd(data[data[[response.var]] == 0, covariate] == level)
            sd1 <- sd(data[data[[response.var]] == 1, covariate] == level)

            l0 <- sum(data[[response.var]] == 0)
            l1 <- sum(data[[response.var]] == 1)
            s_p <- sqrt(((l0 - 1) * sd0^2 + (l1 - 1) * sd1^2) / (l0 + l1 - 2))
            (m0 - m1) / s_p
          })

        }
      }else{
        if (is.numeric(data[[covariate]])) {
          m0 <- weighted_mean(data[data[[response.var]] == 0, covariate], data[data[[response.var]] == 0, ps.weight])
          m1 <- weighted_mean(data[data[[response.var]] == 1, covariate], data[data[[response.var]] == 1, ps.weight])

          # Unweighted pooled SD
          sd0 <- sd(data[data[[response.var]] == 0, covariate])
          sd1 <- sd(data[data[[response.var]] == 1, covariate])

          l0 <- sum(data[[response.var]] == 0)
          l1 <- sum(data[[response.var]] == 1)
          s_p <- sqrt(((l0 - 1) * sd0^2 + (l1 - 1) * sd1^2) / (l0 + l1 - 2))
          return((m0 - m1) / s_p)

        } else {
          # Convert categorical variable to binary indicators
          levels <- unique(data[[covariate]])
          smd_values <- sapply(levels, function(level) {
            m0 <- weighted_mean(data[data[[response.var]] == 0, covariate] == level, data[data[[response.var]] == 0, ps.weight])
            m1 <- weighted_mean(data[data[[response.var]] == 1, covariate] == level, data[data[[response.var]] == 1, ps.weight])

            # Unweighted pooled SD
            sd0 <- sd(data[data[[response.var]] == 0, covariate] == level)
            sd1 <- sd(data[data[[response.var]] == 1, covariate] == level)

            l0 <- sum(data[[response.var]] == 0)
            l1 <- sum(data[[response.var]] == 1)
            s_p <- sqrt(((l0 - 1) * sd0^2 + (l1 - 1) * sd1^2) / (l0 + l1 - 2))
            (m0 - m1) / s_p
          })
        }
      }

    }

  }

  # Before adjustment
  for (i in seq_along(predictor.vars)) {
    covariate <- predictor.vars[i]
    temp <- calculate_smd(data, response.var, covariate, type.ps = "matching")
    if(length(temp)  == 1){
      mean_diffs[[i]][[2]] <- temp
    }else{
      for(k in 1:length(temp)){
        mean_diffs[[i]][[k+1]][[2]] = temp[k]
      }
    }
  }

  # PS adjustment
  if (type.ps %in% c("matching","none")) {
    for (i in seq_along(predictor.vars)) {
      covariate <- predictor.vars[i]
      m_m <- lapply(list.data.ps, function(data_ps) {
        calculate_smd(data_ps, response.var, covariate, type.ps = "matching")
      })
      if(length(m_m[[1]]) == 1){
        mean.diffs.ps[[i]][[2]] <- mean(sapply(m_m,function(m) m), na.rm = TRUE)
      }else{
        for(k in 1:length(m_m[[1]])){
          mean.diffs.ps[[i]][[k+1]][[2]] = mean(sapply(m_m, function(m) m[k]), na.rm = TRUE)
        }
      }
    }
  } else {
    weighted_mean <- function(x, w) {
      sum(x * w) / sum(w)
    }
    weighted_sd <- function(x, w) {
      m <- weighted_mean(x, w)
      sqrt(sum(w * (x - m)^2) / sum(w))
    }
    for (i in seq_along(predictor.vars)) {
      covariate <- predictor.vars[i]
      m_m <- lapply(list.data.ps, function(data_ps) {
        calculate_smd(data_ps, response.var, covariate, type.ps = "weighting")
      })
      if(length(m_m[[1]]) == 1){
        mean.diffs.ps[[i]][[2]] <- mean(sapply(m_m,function(m) m), na.rm = TRUE)
      }else{
        for(k in 1:length(m_m[[1]])){
          mean.diffs.ps[[i]][[k+1]][[2]] = mean(sapply(m_m, function(m) m[k]), na.rm = TRUE)
        }
      }
    }
  }

  if(type.ps == "matching"){
    lab_type.ps = "IDI (PS Matching)"
  }else if(type.ps == "none"){
    lab_type.ps = "IDI (no PS adjustment)"
  }else{
    lab_type.ps  = "IDI (PS Weighting)"
  }
  y_var <- NULL
  for( r in mean_diffs){
    if(length(r) == 2) y_var <- c(y_var,r[[1]])
    if(length(r) > 2){
      for(k in 2:length(r))  y_var <- c(y_var,r[[k]][[1]])
    }
  }
  x_var1 <- NULL
  for( r in mean_diffs){
    if(length(r) == 2) x_var1 <- c(x_var1,r[[2]])
    if(length(r) > 2){
      for(k in 2:length(r))  x_var1 <- c(x_var1,r[[k]][[2]])
    }
  }
  x_var2 <- NULL
  for( r in mean.diffs.ps){
    if(length(r) == 2) x_var2 <- c(x_var2,r[[2]])
    if(length(r) > 2){
      for(k in 2:length(r))  x_var2 <- c(x_var2,r[[k]][[2]])
    }
  }

  plot <- ggplot() +
    aes(x = x_var1, y = y_var, col = "A") +
    geom_point(size = 4) +
    geom_point(aes(x = x_var2, y = y_var, col = "B"), size = 4) +
    scale_color_manual(
      breaks = c("A", "B"),
      values = c("blue", "red"),
      labels = c("Before adjustment", lab_type.ps),
      name = NULL
    ) +
    geom_vline(xintercept = 0, linewidth = 2) +
    labs(
      title = "Covariate imbalance between groups \n",
      x = "\n Standardized Mean Differences between the treated and external control cohorts",
      y = "Covariate"
    ) +
    theme(
      panel.background = element_rect(fill = "white", colour = "white",
                                      linewidth = 0, linetype = "solid"),
      panel.grid = element_blank(),
      panel.border = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = 20),
      legend.text = element_text(size = 15),
      legend.key.size = unit(0.5, 'cm'),
      legend.key.width = unit(1.5, 'cm'),
      title = element_text(size = 20),
      axis.line.x = element_line(color = "black", linewidth = 1),
      axis.line.y = element_line(color = "black", linewidth = 1),
      axis.text = element_text(size = 15),
      axis.title = element_text(size = 20),
      axis.ticks.length = unit(0.3, "cm")
    )

  plot
}

