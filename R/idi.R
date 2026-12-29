#' This function estimates the distribution of the index date
#' in a single-arm group and uses for imputation in an external-control arm.
#' Analysis are then done at the index time. Propensity score adjustement
#' are available.
#' @importFrom stats as.formula binomial predict terms
#' @importFrom stats glm pnorm qnorm quasibinomial sd glm
#' @importFrom survival coxph basehaz survfit Surv
#' @importFrom MatchIt match.data matchit
#' @param data A 'data.frame' object containing
#' the information of the patients in the single-arm and
#' external-control group. This dataset must contain information
#' regarding measured confounders and follow-up time for all patients
#' as well as information for the truncation time for the single-arm patients.
#' Truncation time value for the external-control patients must be set as
#' missing ('NA').
#' @param type.ps The type of propensity score adjusment to be used.
#' Possible values are 'weighting' and 'matching' or 'none' for no adjustment.
#' Alternatively, the argument `ps.weight` can be used to pre-specify the
#' weights.
#' @param formula.ps A formula for the propensity score model (logistic)
#' with the group variable on the left hand side and the covariates on the
#' right hand size. All the variables must be contained in 'data'.
#' @param link.ps The link function in the propensity
#' score model compatible with the quasi-binomial family. Default is logit.
#' @param estimand The type of estimand used with the propensity score
#' weighting. Available options are 'ATT', 'ATE' and 'ATO'. Default is 'ATT".
#' @param grp.var A string containing the name of the group variable
#' in 'data'. This variable must be binary (0-1) with '1' encoding the single-arm
#' trial and '0' the external-control group.
#' @param time.var A string containing the name of the follow-up time in 'data'.
#' @param index.var A string containing the name of the index times in 'data'.
#' For the single-arm trial, `grp.var = 1`, missing values should correspond to
#' non-initiator patients, and non missing value to the treated patients who
#' initiated the treatment of interest at time `index.var`.
#' For the external control cohort, missing values are imputed.
#' @param int.var A string containing an intermediate variable to determine eligibility
#' at the imputed index date. Default is 'NULL' and 'time.var' is used to assess
#' eligibility.
#' @param evt.var A string containing the name of the event indicator in 'data'.
#' @param ps.weight Optional. A string of the variable in `data` that contains
#' pre-specified sampling weights.
#' @param nboot An integer whose value correspond to the number of bootstrap
#' replicates to be used to estimate the empirical distribution of the treatment
#' effect. The function will run `nboot` + 1 analyses, with the first
#' analysis performed on the full, unbootstrapped datasets.
#' @param data.boot A TRUE/FALSE variable. If set to 'TRUE', the 'nboot' + 1
#' bootstrapped datasets will be outputed. Default is 'FALSE'. Note that
#' those datasets might contain new variables, including 'ps_w' corresponding
#' to the propensity score weights (if 'type.ps' is 'weighting') and
#' another variable 'time.var_adj' corresponding to the followed-up time variable
#' 'time.var' adjusted at the imputed index date.
#' @param eval.times Optional. A vector indicating the times at which the survival
#' in both group should be evaluated. If left unspecified, the function
#' will use the follow-up times observed in 'data'
#' @param type.boot Controls how the variability introduced by the index date
#' imputation is accounted for. Possible values are 1 for non-parametric
#' bootstrap and 2 for multiple imputation. Default is 1.
#' @param data.only A binary variable. If set to 'TRUE', no analysis
#' will be performed by the function and only the bootstrapped datasets will be
#' returned. Default is 'FALSE'. Cannot be set to 'TRUE' if argument
#' 'data.boot' is set to 'FALSE'.
#' @param seed An integer used to set the seed in the `set.seed()` function.
#' Default is 1.
#' @return This function returns an 'idi' object that contains the following
#' elements.
#' \item{log.HR}{A list containing the estimate, standard error, p-value and
#' 95% confidence interval of the marginal log hazard ratio}
#' \item{HR}{A list containing the estimate, standard error, p-value and
#' 95% confidence interval of the marginal hazard-ratio}
#' \item{data}{The provided dataset}
#' \item{data.out}{The dataset after imputation and propensity score
#' adjustement. In this dataset, a column for the adjusted follow-up time
#' is created whose name is the name of the 'time.var' argument
#' with the suffix "_adj". When 'type.ps' is set to 'weighting',
#' an additional column 'ps_w' is created which contains the estimated
#' propensity score weight of each subject.}
#' \item{est.boot}{Vector containing the bootstrapped estimated
#' log hazard ratios}
#' \item{est.hr.boot}{Vector containing the bootstrapped estimated hazard ratios}
#' \item{data.boot}{A list containing the bootstrapped datasets. Only
#' returned if the argument 'data.boot' is set to 'TRUE'. In these datasets,
#' a column for the adjusted follow-up time is created whose name is
#' the name of the 'time.var' argument #with the suffix "_adj".
#' When 'type.ps' is set to 'weighting', an additional column 'ps_w'
#' is created which contains the estimated propensity score weight
#' of each subject.}
#' \item{type.ps}{The type of propensity score adjustment used,
#' either 'matching' or 'weighting'}
#' \item{estimand}{The type of estimand the approach targets. Either 'ATT',
#' 'ATE', 'ATO', 'ATU' or as defined by user-supplied weights.}
#' \item{type.boot}{The type of bootstrap approach used to account for the
#' variability introduced by the index date imputation.
#' Either non-parametric bootstrap or multiple imputation.}
#' \item{surv_obj}{A 'survfit' object to estimate the Kaplan-Meier curves
#' of the treated and external-control groups at the index date.}
#' \item{sample.sizes}{A list containing a summary of the average sample-sizes
#' of the bootstrapped datasets after imputation. For the
#' External Control Cohort, the range of the sample-sizes is also provided.
#' When propensity score weighting is used, these sample sizes correspond
#' to effective sample sizes.}
#' \item{eval.times}{Vector of the times points at which survival and
#' survival differences are evaluated.}
#' \item{surv.est}{A data.frame object containing estimated survivals in
#' the single-arm and external control group and their associated
#' 95% confidence intervals}
#' \item{surv.diff}{A data.frame object containing the estimated survival
#' differences and their associated 95% confidence interval.}
#' \item{median.surv}{A data.frame object containing the estimated median
#' survival time and associated 95% confidence interval in each group.}
#' \item{Call}{The call to the function.}
#' \item{data.only}{A boolean variable indicating whether no analysis was
#' performed and only the adjusted datasets were returned.}
#' \item{vars}{A list containing the different variables used for the
#' analysis, including the treatment indicator, the predictors, the follow-up
#' and event indicator as well as the index time variable.}
#' \item{surv.plot}{A ggplot object showing the estimated survival curves
#' at the adjusted index date with their associated confidence intervals.
#' The external control survival curve is based on the average of the
#' 'nboot' estimated curves.}
#' \item{smds.plot}{A ggplot object showing the standardized mean
#' differences for each covariate between the treated and the external control
#' cohorts before and after index date imputation and
#' propensity score adjustment.}
#' \item{index.diag.plot}{A Q-Q plot comparing the empirical
#' distribution of the index times observed in the treated cohort the imputed
#' times in the adjusted external control cohort.}
#' @export
#' @examples
#'
#' \donttest{
#' data('data_idi')
#' res=idi(data = data_idi,
#'         type.ps = "weighting",
#'         formula.ps =  G ~ X1+X2,
#'         grp.var = 'G',
#'         time.var = "tsurv",
#'         type.boot = 1,
#'         index.var = 'R',
#'         evt.var = "delta",
#'         data.boot = FALSE,
#'        nboot = 50)
#' summary(res)
#'}
"idi" <- function(data = NULL,
                  type.ps = "weighting",
                  formula.ps = NULL,
                  link.ps = "logit",
                  estimand = 'ATT',
                  grp.var = NULL,
                  time.var = NULL,
                  index.var = NULL,
                  int.var = NULL,
                  evt.var = NULL,
                  ps.weight = NULL,
                  nboot = 100,
                  data.boot = FALSE,
                  eval.times  = NULL,
                  type.boot = 1,
                  data.only = FALSE,
                  seed = 1) {

  if(missing(ps.weight)){
    if(type.ps == 'none'){
      if (any(c(missing(data),
                missing(grp.var), missing(time.var),
                missing(index.var), missing(evt.var)))) {
        stop("Please provide a value for the following arguments: 'data',
         'grp.var','time.var','index.var' and 'evt.var'")
      }
      if (!missing(formula.ps)){
        message("Since 'type.ps' is 'none', argument 'formula.ps' will be ignored.\n")
      }
    }else{
      if (any(c(missing(data), missing(formula.ps),
                missing(grp.var), missing(time.var),
                missing(index.var), missing(evt.var)))) {
        stop("Please provide a value for the following arguments: 'data',
         'formula.ps','grp.var','time.var','index.var' and 'evt.var'")
      }
    }

  }else{
    if (any(c(missing(data),
              missing(grp.var), missing(time.var),
              missing(index.var), missing(evt.var)))) {
      stop("Please provide a value for the following arguments: 'data',
            'grp.var','time.var','index.var' and 'evt.var'")
    }
  }

  dataset_cols <- names(data)
  if(!(grp.var %in% dataset_cols)){
    stop("Variable 'grp.var' not found in 'data'.")
  }
  if(!(grp.var %in% dataset_cols)){
    stop("Variable 'grp.var' not found in 'data'.")
  }
  if(!(time.var %in% dataset_cols)){
    stop("Variable 'time.var' not found in 'data'.")
  }else{
    if(!is.numeric(data[, time.var])){
      stop("Variable 'time.var' must be numeric.")
    }else if(any(is.na(data[, time.var]))){
      stop("Missing values not allowed for variable 'time.var'.")
    }else{
      if(any(data[, time.var] < 0)){
        stop("Negative values not allowed for variable 'time.var'.")
      }
    }
  }
  if(!(index.var %in% dataset_cols)){
    stop("Variable 'index.var' not found in 'data'.")
  }
  if(!(evt.var %in% dataset_cols)){
    stop("Variable 'evt.var' not found in 'data'.")
  }
  if(!(missing(int.var) & is.null(int.var))){
    if(!(int.var %in% dataset_cols)){
      stop("Variable 'int.var' not found in 'data'.")
    }else{
      if(!is.numeric(data[, int.var])){
        stop("Variable 'int.var' must be numeric.")
      }else if(any(is.na(data[, int.var]))){
        stop("Missing values not allowed for variable 'int.var'.")
      }else{
        if(any(data[, int.var] < 0)){
          stop("Negative values not allowed for variable 'int.var'.")
        }
      }
      if(any(data[, time.var] - data[, int.var] < 0)){
        stop("Variable 'int.var' must not be smaller than variable 'time.var'.")
      }
    }
  }else{
    int.var = NULL
  }
  if(!(type.ps %in% c('weighting','matching','none'))){
    stop("Variable 'type.ps' must be either 'matching', 'weighting' or 'none'")
  }
  if(missing(ps.weight) | is.null(ps.weight)){
    ps.weight = NULL
    if (!(type.ps %in% c("weighting", "matching","none"))){
      stop("Variable 'type.ps' must be either 'matching', 'weighting' or 'none'")
    }
    if(!(estimand %in% c('ATT','ATE','ATO','ATU'))){
      stop("Variable 'estimand' must be either 'ATT', 'ATE', 'ATO' or 'ATU'")
    }
    if(type.ps == 'matching' & estimand != 'ATT'){
      stop("When 'type.ps' = 'matching', 'estimand' must be 'ATT'")
    }
    if(!(link.ps %in% c("logit","probit","cauchit",
                        "log","cloglog","identity"))){
      stop("Variable 'link.ps' must be one of the following: 'identity', 'logit',
           'probit', 'log', 'cloglog' or 'cauchit'.")
    }else{
      family.ps = quasibinomial(link = link.ps)
    }
  }else{
    if(!(ps.weight %in% dataset_cols)){
      stop("Variable 'ps.weight' must correspond to a column in 'data'. ")
    }else{
      if(!(is.numeric(data[[ps.weight]]))){
        stop("Variable 'ps.weight' must be numeric. ")
      }
      if(any(is.na(data[[ps.weight]]))){
        stop("No missing values allowed in variable 'ps.weight'.")
      }
      if(any(!is.finite(data[[ps.weight]]))){
        stop("Variable 'ps.weight' contains non-finite values. ")
      }
      if(type.ps != "weighting"){
        stop("When variable 'ps.weight' is specified,
             only 'type.ps' = 'weighting' is allowed. ")
      }
      if(!missing(estimand)){
        message("The estimand will be defined by the 'ps.weight' argument
                and variable 'estimand' will be ignored \n")
      }
    }
  }
  if (!is.data.frame(data)) {
    stop("Variable 'data' must be a 'data.frame' object")
  }
  if (!is.numeric(data[, grp.var])) {
    stop("Variable 'grp.var' must be numerical")
  }else {
    if (any(!(data[, grp.var] %in% c(0, 1)))) {
      stop("Variable 'grp.var' must be 0/1 values only.")
    }else{
      if(any((data[!is.na(data[,index.var]), time.var] -
              data[!is.na(data[,index.var]), index.var]) <= 0)){
        stop("Truncation times must not be larger than follow-up times.
        Please check the dataset.")
      }
    }
  }
  if (!is.numeric(data[, grp.var])) {
    stop("Variable 'grp.var' must be numeric.")
  }else {
    if (any(!(data[, grp.var] %in% c(0, 1)))) {
      stop("Variable 'grp.var' must be numeric with 0/1 values only.")
    }
  }
  if(!(type.boot %in% c(1,2))){
    stop("Argument 'type.boot' must be set to either 1 or 2.")
  }
  if(!is.numeric(nboot)){
    stop("Argument 'nboot' must be numeric")
  }else{
    if(nboot < 1){
      stop("Argument 'nboot' must > 0.")
    }else{
      nboot = as.integer(nboot)
    }
  }
  if(data.only & !data.boot){
    stop("Argument 'data.only' cannot be set to 'TRUE'
    if 'data.boot' is set to 'FALSE'.")
  }
  if(!(missing(eval.times) | is.null(eval.times))){
    if(!is.numeric(eval.times)){
      stop("Argument 'eval.times' must be numeric")
    }else{
      if(any(is.na(eval.times))){
        stop("Please remove missing values in variable 'eval.times'.")
      }
      if(any(!is.finite(eval.times))){
        stop("Please remove non-finite values in variable 'eval.times'.")
      }
      if(any(eval.times<0)){
        stop("Please remove negative values in variable 'eval.times'.")
      }
      eval.times = sort(unique(c(0,eval.times)))
    }
  }else{
    eval.times = NULL
  }

  if(!is.numeric(seed) | !is.finite(seed)){
    stop("Argument 'seed' must be numeric")
  }else{
    set.seed(seed)
  }

  conf.type = 'plain'

  ps_w = NULL
  w_lt = NULL

  call <- match.call()

  expit <- function(x) 1 / (1 + exp(-x))

  newtime <- paste(time.var,"_adj",sep = "")

  if(data.boot){
    if(type.ps == "weighting" & is.null(ps.weight)){
      message("Variables '",newtime,"' and 'ps_w' will be created in the datasets. \n")
    }else{
      message("Variable '",newtime,"' will be created in the datasets. \n")
    }
  }

  if(is.null(int.var)){
    res.km <- truncated_km(data[data[, grp.var] == 1, ],
                           timevar = time.var,
                           index.var = index.var)
  }else{
    res.km <- truncated_km(data[data[, grp.var] == 1, ],
                           timevar = int.var,
                           index.var = index.var)
  }

  psim <- param_sim(data,
                    grp.var = grp.var,
                    index.var = index.var,
                    km = res.km)

  if(is.null(ps.weight) & type.ps != "none"){

    response.var <- as.character(formula.ps[[2]])
    predictor.vars <- attr(terms(formula.ps), "term.labels")

    if(response.var != grp.var){
      stop("Response variable in 'formula.ps' must be 'grp.var'.")
    }
    if(any(is.na(data[[response.var]])))
      stop("Missing data not allowed. Please check your dataset.")
    for(var in predictor.vars){
      if(any(is.na(data[[var]])))
        stop("Missing data not allowed. Please check your dataset.")
    }
    formula_vars_ps <- all.vars(formula.ps)
    missing_vars <- setdiff(formula_vars_ps, dataset_cols)
    if (length(missing_vars) != 0) {
      stop("Error in the 'formula.ps' argument.
    Please check the variables in the dataset.")
    }
  }


  #
  if(is.null(eval.times)){
    eval.times = sort(unique(c(0,data[,time.var])))
  }


  est_surv <- function(surv_obj, eval.times){
    surv_obj = summary(surv_obj)
    df <- data.frame(
      strata = surv_obj$strata,
      time   = surv_obj$time,
      surv   = surv_obj$surv,
      se     = surv_obj$std.err
    )
    ls <- unique(df$strata)
    res.surv = lapply(eval.times,function(ts){

      dff0 <- df[df$strata == ls[[1]],]
      dff1 <- df[df$strata == ls[[2]],]

      if(ts < min(dff0$time)){
        point_s0 = 1
      }else if(ts > max(dff0$time)){
        pos0 = length(dff0$time )
        point_s0 = dff0[pos0,'surv']
      }else{
        pos0 = min(which(dff0$time >= ts))
        point_s0 = dff0[pos0,'surv']
      }
      if(ts < min(dff0$time)){
        se_s0 = 0
      }else if(ts > max(dff0$time)){
        pos0 = length(dff0$time )
        se_s0 = dff0[pos0,'se']
      }else{
        pos0 = min(which(dff0$time >= ts))
        se_s0 = dff0[pos0,'se']
      }
      if(is.nan(se_s0)){
        se_s0 = NA
      }

      if(ts < min(dff1$time)){
        point_s1 = 1
      }else if(ts > max(dff1$time)){
        pos1 = length(dff1$time )
        point_s1 = dff1[pos1,'surv']
      }else{
        pos1 = min(which(dff1$time >= ts))
        point_s1 = dff1[pos1,'surv']
      }
      if(ts < min(dff1$time)){
        se_s1 = 0
      }else if(ts > max(dff1$time)){
        pos1 = length(dff1$time )
        se_s1 = dff1[pos1,'se']
      }else{
        pos1 = min(which(dff1$time >= ts))
        se_s1 = dff1[pos1,'se']
      }
      if(is.nan(se_s1)){
        se_s1 = NA
      }

      point_d = point_s1 - point_s0
      se_d = sqrt(se_s1**2 + se_s0**2)

      return(list('time' = ts,
                  'Surv0' = c(point_s0,se_s0),
                  'Surv1' = c(point_s1,se_s1),
                  'Survdiff' = c(point_d,se_d)))

    })
    return(res.surv)
  }
  tconfs <- function(surv){
    if(surv < 0){
      return(0)
    }else if(surv > 1){
      return(1)
    }else{
      return(surv)
    }
  }

  if(type.boot == 1){
    #type.boot = 1: Bootstrap both the single-arm and EC datasets
    if (type.ps == "matching") {
      # MATCHING
      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {
          data_temp = data

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data = data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          match <- matchit(formula = formula.ps,
                           data = data_temp, family = family.ps)
          dmatch <- match.data(match)

          dat_temp <- dmatch[(dmatch[,grp.var] == 0) |
                               (dmatch[,grp.var] == 1 &
                                  !is.na(dmatch[,index.var]))
                             , ]

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }

            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]

          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }


        }else {
          datatemp <- data
          dat1a_temp <- datatemp[datatemp[, grp.var] == 1 &
                                   is.na(datatemp[, index.var]), ]
          dat1b_temp <- datatemp[datatemp[, grp.var] == 1 &
                                   !is.na(datatemp[, index.var]), ]
          dat0_temp <- datatemp[datatemp[, grp.var] == 0, ]

          n1a <- nrow(dat1a_temp)
          n1b <- nrow(dat1b_temp)
          n0 <- nrow(dat0_temp)

          ids1a <- sample(1:n1a, n1a, replace = TRUE)
          ids1b <- sample(1:n1b, n1b, replace = TRUE)
          ids0 <- sample(1:n0, n0, replace = TRUE)

          data_temp <- rbind(dat1a_temp[ids1a, ],
                             dat1b_temp[ids1b, ],
                             dat0_temp[ids0, ])
          rownames(data_temp) <- NULL

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data = data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          match <- matchit(formula = formula.ps,
                           data = data_temp, family = family.ps)
          dmatch <- match.data(match)
          dat_temp <- dmatch[(dmatch[,grp.var] == 0) |
                               (dmatch[,grp.var] == 1 &
                                  !is.na(dmatch[,index.var]))
                             , ]

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }

            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]

          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }else if(type.ps == 'weighting' & is.null(ps.weight)) {
      # WEIGHTING
      res <- lapply(1:( nboot + 1), function(jj) {
        if (jj == 1) {

          data_temp = data

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data = data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          mod_ps <- glm(formula = formula.ps, data = data_temp,
                        family = family.ps)

          data_temp <- data_temp[(data_temp[,grp.var] == 0) |
                                   (data_temp[,grp.var] == 1 &
                                      !is.na(data_temp[,index.var])),]
          data_temp$ps_w <- NA
          for (tp in seq_len(nrow(data_temp))){
            temp <- data_temp[tp, ]
            if (temp[, grp.var] == 1) {
              if(estimand == 'ATU'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <-  (1-pp) / pp
                data_temp[tp, "ps_w"] <- w
              }else if(estimand == 'ATE'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- 1 / pp
                data_temp[tp, "ps_w"] <- w
              }else if(estimand == 'ATO'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- 1 - pp
                data_temp[tp, "ps_w"] <- w
              }else{
                ## ATT
                data_temp[tp, "ps_w"] <- 1
              }
            }else {
              if(estimand == 'ATU'){
                data_temp[tp, "ps_w"] <- 1
              }else if (estimand == 'ATE'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- 1 / (1 - pp)
                data_temp[tp, "ps_w"] <- w
              }else if(estimand == 'ATO'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- pp
                data_temp[tp, "ps_w"] <- w
              }else{
                ## ATT
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <-  pp / (1 - pp)
                data_temp[tp, "ps_w"] <- w
              }
            }
          }

          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -
                dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }
          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = ps_w, dat_temp)
            surv_obj <- survfit(form_temp,weights = ps_w,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }else {

          datatemp <- data
          dat1a_temp <- datatemp[datatemp[, grp.var] == 1 &
                                   is.na(datatemp[, index.var]), ]
          dat1b_temp <- datatemp[datatemp[, grp.var] == 1 &
                                   !is.na(datatemp[, index.var]), ]
          dat0_temp <- datatemp[datatemp[, grp.var] == 0, ]

          n1a <- nrow(dat1a_temp)
          n1b <- nrow(dat1b_temp)
          n0 <- nrow(dat0_temp)

          ids1a <- sample(1:n1a, n1a, replace = TRUE)
          ids1b <- sample(1:n1b, n1b, replace = TRUE)
          ids0 <- sample(1:n0, n0, replace = TRUE)

          data_temp <- rbind(dat1a_temp[ids1a, ],
                             dat1b_temp[ids1b, ],
                             dat0_temp[ids0, ])
          rownames(data_temp) <- NULL

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data = data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          mod_ps <- glm(formula = formula.ps, data = data_temp,
                        family = family.ps)

          data_temp <- data_temp[(data_temp[,grp.var] == 0) |
                                   (data_temp[,grp.var] == 1 &
                                      !is.na(data_temp[,index.var])),]
          data_temp$ps_w <- NA
          for (tp in seq_len(nrow(data_temp))){
            temp <- data_temp[tp, ]
            if (temp[, grp.var] == 1) {
              if(estimand == 'ATU'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <-  (1-pp) / pp
                data_temp[tp, "ps_w"] <- w
              }else if(estimand == 'ATE'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- 1 / pp
                data_temp[tp, "ps_w"] <- w
              }else if(estimand == 'ATO'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- 1 - pp
                data_temp[tp, "ps_w"] <- w
              }else{
                ## ATT
                data_temp[tp, "ps_w"] <- 1
              }
            }else {
              if(estimand == 'ATU'){
                data_temp[tp, "ps_w"] <- 1
              }else if (estimand == 'ATE'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- 1 / (1 - pp)
                data_temp[tp, "ps_w"] <- w
              }else if(estimand == 'ATO'){
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <- pp
                data_temp[tp, "ps_w"] <- w
              }else{
                ## ATT
                pp <- predict(mod_ps, newdata = temp, type = "response")
                w <-  pp / (1 - pp)
                data_temp[tp, "ps_w"] <- w
              }
            }
          }

          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -
                dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }
          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = ps_w, dat_temp)
            surv_obj <- survfit(form_temp,weights = ps_w,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }else if(type.ps == 'weighting' & !is.null(ps.weight)) {
      # WEIGHTING with pre-specified weights
      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {

          data_temp = data

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          dat_temp <- data_temp[(data_temp[,grp.var] == 0) |
                                  (data_temp[,grp.var] == 1 &
                                     !is.na(data_temp[,index.var])),]

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = eval(as.name(ps.weight)),
                              dat_temp)
            surv_obj <- survfit(form_temp, weights = eval(as.name(ps.weight)),
                                dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }else {
          datatemp <- data
          dat1a_temp <- datatemp[datatemp[, grp.var] == 1 &
                                   is.na(datatemp[, index.var]), ]
          dat1b_temp <- datatemp[datatemp[, grp.var] == 1 &
                                   !is.na(datatemp[, index.var]), ]
          dat0_temp <- datatemp[datatemp[, grp.var] == 0, ]

          n1a <- nrow(dat1a_temp)
          n1b <- nrow(dat1b_temp)
          n0 <- nrow(dat0_temp)

          ids1a <- sample(1:n1a, n1a, replace = TRUE)
          ids1b <- sample(1:n1b, n1b, replace = TRUE)
          ids0 <- sample(1:n0, n0, replace = TRUE)

          data_temp <- rbind(dat1a_temp[ids1a, ],
                             dat1b_temp[ids1b, ],
                             dat0_temp[ids0, ])
          rownames(data_temp) <- NULL

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          dat_temp <- data_temp[(data_temp[,grp.var] == 0) |
                                  (data_temp[,grp.var] == 1 &
                                     !is.na(data_temp[,index.var])),]

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = eval(as.name(ps.weight)),
                              dat_temp)
            surv_obj <- survfit(form_temp, weights = eval(as.name(ps.weight)),
                                dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }
    else{
      # no PS adjustment
      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {
          data_temp = data

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          dat_temp <- data_temp[(data_temp[,grp.var] == 0) |
                                  (data_temp[,grp.var] == 1 &
                                     !is.na(data_temp[,index.var])),]

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }else {
          datatemp <- data
          dat1a_temp <- datatemp[datatemp[, grp.var] == 1 &
                                    is.na(datatemp[, index.var]), ]
          dat1b_temp <- datatemp[datatemp[, grp.var] == 1 &
                                    !is.na(datatemp[, index.var]), ]
          dat0_temp <- datatemp[datatemp[, grp.var] == 0, ]

          n1a <- nrow(dat1a_temp)
          n1b <- nrow(dat1b_temp)
          n0 <- nrow(dat0_temp)

          ids1a <- sample(1:n1a, n1a, replace = TRUE)
          ids1b <- sample(1:n1b, n1b, replace = TRUE)
          ids0 <- sample(1:n0, n0, replace = TRUE)

          data_temp <- rbind(dat1a_temp[ids1a, ],
                             dat1b_temp[ids1b, ],
                             dat0_temp[ids0, ])
          rownames(data_temp) <- NULL

          if(is.null(int.var)){
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = time.var,
                                   index.var = index.var)
          }else{
            res.km <- truncated_km(data_temp[data_temp[, grp.var] == 1, ],
                                   timevar = int.var,
                                   index.var = index.var)
          }

          psim <- param_sim(data_temp,
                            grp.var = grp.var,
                            index.var = index.var,
                            km = res.km)

          dat_temp <- data_temp[(data_temp[,grp.var] == 0) |
                                  (data_temp[,grp.var] == 1 &
                                     !is.na(data_temp[,index.var])),]

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }
        }
        return(res_temp)
      })
    }
  }else{
    #type.boot = 2: Only repeat the imputation
    if (type.ps == "matching") {
      # MATCHING
      match <- matchit(formula = formula.ps,
                       data = data, family = family.ps)
      dmatch <- match.data(match)

      dmatch <- dmatch[(dmatch[,grp.var] == 0) |
                         (dmatch[,grp.var] == 1 &
                            !is.na(dmatch[,index.var]))
                       , ]

      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {

          dat_temp <- dmatch

          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var]
              -  dat_temp[i, index.var]
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }
          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]

          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))

            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)

          }else{
            res_temp <- dat_temp
          }

        }else {
          data_temp <- dmatch
          dat_temp = data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var]
              -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }
          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))

            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)

          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }else if(type.ps == "weighting" & is.null(ps.weight)) {
      # WEIGHTING
      data_temp <- data
      mod_ps <- glm(formula = formula.ps, data = data_temp,
                    family = family.ps)

      data_temp = data_temp[(data_temp[,grp.var] == 0) |
                              (data_temp[,grp.var] == 1 &
                                 !is.na(data_temp[,index.var])),]
      data_temp$ps_w <- NA
      for (tp in seq_len(nrow(data_temp))){
        temp <- data_temp[tp, ]
        if (temp[, grp.var] == 1) {
          if(estimand == 'ATU'){
            pp <- predict(mod_ps, newdata = temp, type = "response")
            w <-  (1-pp) / pp
            data_temp[tp, "ps_w"] <- w
          }else if(estimand == 'ATE'){
            pp <- predict(mod_ps, newdata = temp, type = "response")
            w <- 1 / pp
            data_temp[tp, "ps_w"] <- w
          }else if(estimand == 'ATO'){
            pp <- predict(mod_ps, newdata = temp, type = "response")
            w <- 1 - pp
            data_temp[tp, "ps_w"] <- w
          }else{
            ## ATT
            data_temp[tp, "ps_w"] <- 1
          }
        }else {
          if(estimand == 'ATU'){
            data_temp[tp, "ps_w"] <- 1
          }else if (estimand == 'ATE'){
            pp <- predict(mod_ps, newdata = temp, type = "response")
            w <- 1 / (1 - pp)
            data_temp[tp, "ps_w"] <- w
          }else if(estimand == 'ATO'){
            pp <- predict(mod_ps, newdata = temp, type = "response")
            w <- pp
            data_temp[tp, "ps_w"] <- w
          }else{
            ## ATT
            pp <- predict(mod_ps, newdata = temp, type = "response")
            w <-  pp / (1 - pp)
            data_temp[tp, "ps_w"] <- w
          }
        }
      }

      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {
          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = ps_w, dat_temp)
            surv_obj <- survfit(form_temp,weights = ps_w,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }else {
          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = ps_w, dat_temp)
            surv_obj <- survfit(form_temp,weights = ps_w,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }else if(type.ps == "weighting" & !is.null(ps.weight)){
      # WEIGHTING with pre-specified weights
      data_temp <- data[(data[,grp.var] == 0) |
                          (data[,grp.var] == 1 &
                             !is.na(data[,index.var])),]

      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {
          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var]
              -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = eval(as.name(ps.weight)),
                              dat_temp)
            surv_obj <- survfit(form_temp, weights = eval(as.name(ps.weight)),
                                dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }else {
          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, weights = eval(as.name(ps.weight)),
                              dat_temp)
            surv_obj <- survfit(form_temp, weights = eval(as.name(ps.weight)),
                                dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }else{
      # no PS adjustment
      data_temp <- data[(data[,grp.var] == 0) |
                          (data[,grp.var] == 1 &
                             !is.na(data[,index.var])),]

      res <- lapply(1:(nboot + 1), function(jj) {
        if (jj == 1) {
          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var]
              -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }else {
          dat_temp <- data_temp
          for (i in seq_len(nrow(dat_temp))){
            if (dat_temp[i, grp.var] == 1) {
              dat_temp[i, newtime] <- dat_temp[i, time.var] -  dat_temp[i, index.var]
              if(!is.null(int.var)){
                dat_temp[i, "eligible"] = 1
              }
            }else {
              if(is.na(dat_temp[i, index.var])){
                w_temp <- generate_time(n = 1, param.sim = psim)
                dat_temp[i, index.var] <- w_temp
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }else{
                w_temp <- dat_temp[i, index.var]
                dat_temp[i, newtime] <- dat_temp[i, time.var] - w_temp
                if(!is.null(int.var)){
                  dat_temp[i, "eligible"] = 1*(dat_temp[i, int.var] > w_temp)
                }
              }
            }
          }
          if(!is.null(int.var)){
            dat_temp = dat_temp[dat_temp$eligible == 1,]
          }

          dat_temp <- dat_temp[dat_temp[[newtime]] > 0, ]
          if(!data.only){
            form_temp <- as.formula(paste("Surv(",newtime,",", evt.var, ") ~ ",
                                          grp.var, sep = ""))
            temp_cox <- coxph(form_temp, dat_temp)
            surv_obj <- survfit(form_temp,dat_temp, conf.type = conf.type)
            res.surv = est_surv(surv_obj = surv_obj, eval.times = eval.times)
            res_temp <- list(as.numeric(summary(temp_cox)$coefficients),
                             dat_temp,surv_obj,res.surv)
          }else{
            res_temp <- dat_temp
          }

        }
        return(res_temp)
      })
    }
  }

  if(!data.only){
    if(type.boot == 1){
      points <- sapply(res, function(r) r[[1]][[1]])
      m <- mean(points)
      se <- sd(points)
      pval <- 2 * (1 - pnorm(abs(m), 0, se))

      ## HR
      points_hr <- sapply(res, function(r) exp(r[[1]][[1]]))
      m_hr <- mean(points_hr)
      se_hr <- sd(points_hr)
      pval_hr <- pval
    }else{
      points <- sapply(res, function(r) r[[1]][[1]])
      m <- mean(points)
      va_ind <- mean(sapply(res, function(r) r[[1]][[3]]**2))
      va_out <- sum((points - mean(points))**2)/(nboot)
      va_tot <- va_ind + va_out + va_out / (1+nboot)
      se = sqrt(va_tot)
      pval <- 2 * (1 - pnorm(abs(m), 0, se))


      ## HR
      points_hr <- sapply(res, function(r) exp(r[[1]][[1]]))
      m_hr <- mean(points_hr)
      va_ind_hr <- mean(sapply(res, function(r){
        se_sq = r[[1]][[3]]**2
        mu = r[[1]][[1]]
        var = (exp(se_sq)-1)*(exp(2*mu+se_sq))
        return(var)}))
      va_out_hr <- sum((points_hr - mean(points_hr))**2)/(nboot)
      va_tot_hr <- va_ind_hr + va_out_hr + va_out_hr / (1+nboot)

      se_hr <- sqrt(va_tot_hr)
      pval_hr <- pval
    }


    output<- NULL
    q_n <- qnorm(.975,0,1)

    output$log.HR = list('est' = m, 'std.err' = se, 'p.value' = pval,
                         'lower 95% CI' = m - q_n * se,
                         'upper 95% CI' = m + q_n * se)
    output$HR = list('est' = m_hr, 'std.err' = se_hr, 'p' = pval_hr,
                     "lower 95% CI" = exp(output$log.HR[[4]]),
                     'upper 95% CI' = exp(output$log.HR[[5]]))

    output$data <- data
    data.out <- res[[1]][[2]]
    if(is.null(int.var)){
      data.out <- data.out[, !names(data.out) %in% c("w_lt", "var2")]
    }else{
      data.out <- data.out[, !names(data.out) %in% c("w_lt", "eligible")]
    }
    output$data.out <- data.out
    output$est.boot = points
    output$est.hr.boot = points_hr
    out.data.boot = lapply(1:(1+nboot),function(boot){
      df = res[[boot]][[2]]
      if(boot > 1){
        rownames(df) = NULL
      }
      if(is.null(int.var)){
        df <- df[, !names(df) %in% c("w_lt", "var2")]
      }else{
        df <- df[, !names(df) %in% c("w_lt", "eligible")]
      }
      if(type.ps == 'matching'){
        df <- df[, !names(df) %in% c("distance", "weights",'subclass')]
      }
      return(df)
    })

    if(data.boot == TRUE){
      output$data.boot = out.data.boot
    }
    output$type.ps <- type.ps
    if(is.null(ps.weight)){
      output$estimand = estimand
    }
    if(!is.null(ps.weight)){
      output$ps.weight = ps.weight
    }
    output$type.boot <- ifelse(type.boot == 1,"Bootstrap","Multiple Imputation")
    output$surv.obj <- res[[1]][[3]]


    ## Sample size
    if(type.ps %in% c('matching','none')){
      sa.sample.size = sapply(res,function(r){
        df = r[[2]]
        nrow(df[df[,grp.var] == 1,])
      })
      ec.sample.size = sapply(res,function(r){
        df = r[[2]]
        nrow(df[df[,grp.var] == 0,])
      })
    }else{
      # ESS based on ps weight
      if(!is.null(ps.weight)){
        sa.sample.size = sapply(res,function(r){
          df = r[[2]]
          w <- df[df[,grp.var] == 1, ps.weight]
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
        ec.sample.size = sapply(res,function(r){
          df = r[[2]]
          w <- df[df[,grp.var] == 0, ps.weight]
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
      }else{
        sa.sample.size = sapply(res,function(r){
          df = r[[2]]
          w <- df[df[,grp.var] == 1, 'ps_w']
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
        ec.sample.size = sapply(res,function(r){
          df = r[[2]]
          w <- df[df[,grp.var] == 0, 'ps_w']
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
      }
    }


    output$sample.sizes <- list('Total' = round(c('Average' = mean(sa.sample.size+ec.sample.size),
                                                  'Min' = min(sa.sample.size+ec.sample.size),
                                                  'Max' = max(sa.sample.size+ec.sample.size))),
                                'Treated Cohort' = round(mean(sa.sample.size)),
                                'External Control Cohort' =
                                  round(c('Average' = mean(ec.sample.size),
                                          'Min' = min(ec.sample.size),
                                          'Max' = max(ec.sample.size))))

    if(!is.null(eval.times)){
      if(type.boot == 1){
        res.time.surv <- lapply(seq_along(eval.times),function(pts){

          ls <- unique(names(res[[1]][[3]]$strata))
          #
          res.surv<-lapply(seq_along(ls),function(plev){
            point_s_boot = sapply(1:(1+nboot),function(i) res[[i]][[4]][[pts]][[1+plev]][1])
            point_s = point_s_boot[1]
            mean_s <- mean(point_s_boot, na.rm = TRUE)
            se_s <- sd(point_s_boot)

            qs = as.numeric(quantile(point_s_boot, probs = c(0.025,0.975)))
            lower = qs[1]
            upper = qs[2]

            out_surv<-c(point_s,mean_s,se_s,lower, upper)
            names(out_surv) = c("Est","Average","Std.err","Lower","Upper")
            out <- list("strata" = as.character(ls[plev]),
                        "Surv" = out_surv)
            return(out)
          })
          diffs <- sapply(1:(1+nboot),function(iter){
            diff = res[[iter]][[4]][[pts]][[4]][1]
            return(diff)
          })
          point_diff = diffs[1]
          mean_diff = mean(diffs, na.rm = TRUE)
          se_diff = sd(diffs, na.rm = TRUE)

          qdiff = as.numeric(quantile(diffs, probs = c(0.025,0.975)))
          lower_diff = qdiff[1]
          upper_diff = qdiff[2]

          diffs <- c('Est'  = point_diff,
                     'Average' = mean_diff,
                     'Std.err' = se_diff,
                     'Lower' = lower_diff,
                     'Upper' = upper_diff)

          out <- list("time" = eval.times[pts],"res.surv" = res.surv,
                      "difference.surv" = diffs)
        })
      }else{
        res.time.surv <- lapply(seq_along(eval.times),function(pts){
          ls <- unique(names(res[[1]][[3]]$strata))
          res.surv<-lapply(seq_along(ls),function(plev){

            point_s_boot = sapply(1:(1+nboot),function(i) res[[i]][[4]][[pts]][[1+plev]][1])
            v_s_boot = sapply(1:(1+nboot),function(i) res[[i]][[4]][[pts]][[1+plev]][2]**2)

            point_s = point_s_boot[1]
            mean_s <- mean(point_s_boot, na.rm = TRUE)

            v1  = mean(v_s_boot, na.rm = TRUE)
            v2 = sd(point_s_boot, na.rm = TRUE)**2

            se_s <- sqrt(v1 + v2 + v2 / (1+nboot))

            if(is.na(se_s) | is.nan(se_s)){
              se_s = 0
              lower  = point_s
              upper  = point_s
              out_surv<-c(point_s,mean_s,se_s,lower, upper)
              names(out_surv) = c("Est","Average","Std.err","Lower","Upper")
              out <- list("strata" = as.character(ls[plev]),
                          "Surv" = out_surv)
            }else{

              lower  = tconfs(mean_s - q_n * se_s)
              upper  = tconfs(mean_s + q_n * se_s)

              if(is.na(lower) | is.nan(lower)){
                lower = point_s
              }
              if(is.na(upper) | is.nan(upper)){
                upper = point_s
              }

              out_surv<-c(point_s,mean_s,se_s,lower, upper)

              names(out_surv) = c("Est","Average","Std.err","Lower","Upper")
              out <- list("strata" = as.character(ls[plev]),
                          "Surv" = out_surv)
            }

            return(out)
          })

          diffs <- sapply(1:(1+nboot),function(iter){
            diff = res[[iter]][[4]][[pts]][[4]][1]
            return(diff)
          })
          v_diffs <- sapply(1:(1+nboot),function(iter){
            v_diff = res[[iter]][[4]][[pts]][[4]][2]**2
            return(v_diff)
          })

          point_diff = diffs[1]
          mean_diff = mean(diffs, na.rm = TRUE)

          v1_diff  = mean(v_diffs, na.rm = TRUE)
          v2_diff = sd(diffs, na.rm = TRUE)**2

          se_diff = sqrt(v1_diff + v2_diff + v2_diff / (1+nboot))


          if(is.na(se_diff) | is.nan(se_diff)){
            se_diff = 0
            lower_diff  = point_diff
            upper_diff  = point_diff
            diffs <- c('Est'  = point_diff,
                       'Average' = mean_diff,
                       'Std.err' = se_diff,
                       'Lower' = lower_diff,
                       'Upper' = upper_diff)

            out <- list("time" = eval.times[pts],"res.surv" = res.surv,
                        "difference.surv" = diffs)
          }else{
            lower_diff = mean_diff - q_n * se_diff
            upper_diff = mean_diff + q_n * se_diff
            diffs <- c('Est'  = point_diff,
                       'Average' = mean_diff,
                       'Std.err' = se_diff,
                       'Lower' = lower_diff,
                       'Upper' = upper_diff)

            out <- list("time" = eval.times[pts],"res.surv" = res.surv,
                        "difference.surv" = diffs)
          }
        })
      }

      surv.est = res.time.surv
      surv.diff = lapply(res.time.surv,function(r){
        ts = r$time
        diff = r$difference.surv
        c('time' = ts, diff)
      })

      df0  = lapply(surv.est,function(r){
        grp = r$res.surv[[1]]$strata
        grp = as.numeric(strsplit(grp, "=")[[1]][2])
        u= list('Strata' = grp,
                'Time' = r$time,
                'Est' = r$res.surv[[1]]$Surv[1],
                'Average' = r$res.surv[[1]]$Surv[2],
                'Std.err' = r$res.surv[[1]]$Surv[3],
                'Lower' = r$res.surv[[1]]$Surv[4],
                'Upper' = r$res.surv[[1]]$Surv[5])
      })
      df0 = as.data.frame(do.call(rbind.data.frame, df0))

      df1  = lapply(surv.est,function(r){
        grp = r$res.surv[[2]]$strata
        grp = as.numeric(strsplit(grp, "=")[[1]][2])
        u= list('Strata' = grp,
                'Time' = r$time,
                'Est' = r$res.surv[[2]]$Surv[1],
                'Average' = r$res.surv[[2]]$Surv[2],
                'Std.err' = r$res.surv[[2]]$Surv[3],
                'Lower' = r$res.surv[[2]]$Surv[4],
                'Upper' = r$res.surv[[2]]$Surv[5])
      })
      df1 = as.data.frame(do.call(rbind.data.frame, df1))

      df = rbind(df0,df1)

      output$surv.est = df
      output$surv.diff = as.data.frame(do.call(rbind, surv.diff))

      # median
      get_median_surv <- function(dat) {
        median_time  <- if (any(dat$Average  <= 0.5)) dat$Time[which(dat$Average  <= 0.5)[1]] else NA
        median_lower <- if (any(dat$Lower <= 0.5)) dat$Time[which(dat$Lower <= 0.5)[1]] else NA
        median_upper <- if (any(dat$Upper <= 0.5)) dat$Time[which(dat$Upper <= 0.5)[1]] else NA

        data.frame(
          "Strata" = unique(dat$Strata),
          "Median" = median_time,
          "Lower 95% CI" = median_lower,
          "Upper 95% CI" = median_upper,
          check.names = FALSE
        )
      }

      output$median.surv = rbind(get_median_surv(df0),
                                 get_median_surv(df1))
      if(all(is.na(output$median.surv))) output$median.surv = NA
    }

    output$eval.times = eval.times

    if(!missing(formula.ps) & type.ps != 'none'){

      response.var <- as.character(formula.ps[[2]])
      predictor.vars <- attr(terms(formula.ps),"term.labels")
      output$call <- call
      output$data.only <- FALSE
      output$vars <- list("response" = response.var,
                          "predictors" = predictor.vars,
                          'group' = grp.var,
                          "time" = time.var,
                          "event" = evt.var,
                          "index" = index.var)

      output$surv.plot = plot_surv(output)
      if(is.null(ps.weight)){
        output$smds.plot <- plot_covariate_imbalance(data = output$data,
                                                     list.data.ps = out.data.boot,
                                                     index.var = index.var,
                                                     formula = formula.ps,
                                                     type.ps = type.ps,
                                                     ps.weight = NULL)
      }else{
        output$smds.plot <- plot_covariate_imbalance(data = output$data,
                                                     list.data.ps = out.data.boot,
                                                     index.var = index.var,
                                                     formula = formula.ps,
                                                     type.ps = type.ps,
                                                     ps.weight = ps.weight)
      }
    }else{
      output$call <- call
      output$data.only <- FALSE
      output$vars <- list('group' = grp.var,
                          "time" = time.var,
                          "event" = evt.var,
                          "index" = index.var)

      output$surv.plot = plot_surv(output)
    }

    output$index.diag.plot <- plot_post(data = output$data.out,
                                        grp.var = grp.var,
                                        index.var = index.var,
                                        type.ps = type.ps,
                                        ps.weight  = ps.weight)

    class(output) <- "idi"
  }else{

    output<- NULL
    output$data <- data
    output$data.out <- res[[1]]
    out.data.boot = lapply(1:(1+nboot),function(boot){
      df = res[[boot]]
      if(is.null(int.var)){
        df <- df[, !names(df) %in% c("w_lt", "var2")]
      }else{
        df <- df[, !names(df) %in% c("w_lt", "eligible")]
      }
      return(df)
    })
    if(data.boot == TRUE){
      output$data.boot = out.data.boot
    }
    output$type.ps <- type.ps
    output$type.boot <- ifelse(type.boot == 1,"Bootstrap","Multiple Imputation")

    ## Sample size
    if(type.ps %in% c('matching','none')){
      sa.sample.size = sapply(res,function(r){
        df = r
        nrow(df[df[,grp.var] == 1,])
      })
      ec.sample.size = sapply(res,function(r){
        df = r
        nrow(df[df[,grp.var] == 0,])
      })
    }else{
      # ESS based on ps weight
      if(!is.null(ps.weight)){
        sa.sample.size = sapply(res,function(r){
          df = r
          w <- df[df[,grp.var] == 1, ps.weight]
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
        ec.sample.size = sapply(res,function(r){
          df = r
          w <- df[df[,grp.var] == 0, ps.weight]
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
      }else{
        sa.sample.size = sapply(res,function(r){
          df = r
          w <- df[df[,grp.var] == 1, 'ps_w']
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
        ec.sample.size = sapply(res,function(r){
          df = r
          w <- df[df[,grp.var] == 0, 'ps_w']
          ess = (sum(w)**2) / sum(w**2)
          ess
        })
      }
    }

    output$sample.sizes <- list('Total' = round(c('Average' = mean(sa.sample.size+ec.sample.size),
                                                  'Min' = min(sa.sample.size+ec.sample.size),
                                                  'Max' = max(sa.sample.size+ec.sample.size))),
                                'Treated Cohort' = round(mean(sa.sample.size)),
                                'External Control Cohort' =
                                  round(c('Average' = mean(ec.sample.size),
                                          'Min' = min(ec.sample.size),
                                          'Max' = max(ec.sample.size))))

    if(!missing(formula.ps) & type.ps != 'none' ){
      response.var <- as.character(formula.ps[[2]])
      predictor.vars <- attr(terms(formula.ps),"term.labels")
      output$call <- call
      output$data.only <- TRUE
      output$vars <- list("response" = response.var,
                          "predictors" = predictor.vars,
                          'group' = grp.var,
                          "time" = time.var,
                          "event" = evt.var,
                          "index" = index.var)
      if(is.null(ps.weight)){
        output$smds.plot <- plot_covariate_imbalance(data = output$data,
                                                     list.data.ps = out.data.boot,
                                                     index.var = index.var,
                                                     formula = formula.ps,
                                                     type.ps = type.ps,
                                                     ps.weight = NULL)
      }else{
        output$smds.plot <- plot_covariate_imbalance(data = output$data,
                                                     list.data.ps = out.data.boot,
                                                     index.var = index.var,
                                                     formula = formula.ps,
                                                     type.ps = type.ps,
                                                     ps.weight = ps.weight)
      }
    }else{
      output$call <- call
      output$data.only <- TRUE
      output$vars <- list('group' = grp.var,
                          "time" = time.var,
                          "event" = evt.var,
                          "index" = index.var)
    }

    output$index.diag.plot <- plot_post(data = output$data.out,
                                        grp.var = grp.var,
                                        index.var = index.var,
                                        type.ps = type.ps,
                                        ps.weight  = ps.weight)
    class(output) <- "idi"
  }

  return(output)
}
