## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----eval = FALSE, include  = TRUE--------------------------------------------
# idi(data = NULL, type.ps = "weighting", formula.ps = NULL,
#     link.ps = "logit", estimand = 'ATT', grp.var = NULL,
#     time.var = NULL, index.var = NULL, int.var = NULL,
#     evt.var = NULL, ps.weight = NULL, nboot = 100,
#     data.boot = FALSE, eval.times  = NULL, type.boot = 1,
#     data.only = FALSE, seed = 1)

## ----eval = TRUE, echo = FALSE------------------------------------------------
require(idi)
data("data_idi")
head(data_idi)

## ----eval = TRUE, echo = TRUE-------------------------------------------------
require(survival)

# Naive analysis dataset: compare the external control patients (G = 0)
# with treated patients of the single-arm trial (G = 1 and !is.na(R))

data_naive = data_idi[(data_idi[,'G'] == 0) | 
                        (data_idi[,'G'] == 1 & !is.na(data_idi[,'R'])), ]

mm  <- coxph(Surv(tsurv,delta) ~ X1 + X2 + G,data = data_naive)
print(mm)

## ----eval = TRUE, echo  = FALSE, fig.width=12, fig.height=6, out.width="80%"----
fit <- survfit(Surv(tsurv,delta)~ factor(G),data = data_naive)
plot(fit,
     conf.int = TRUE,
     col = c("red", "blue"),
     lty = 1,
     xlab = "Time",
     ylab = "Survival probability")

legend("topright",
       legend = levels(factor(data_naive$G)),
       col = c("red", "blue"),
       lty = 1,
       title = "Group")

## ----eval = TRUE, echo = TRUE-------------------------------------------------
require(idi)
data("data_idi")
res=idi(data = data_idi, 
         type.ps = "weighting",
         formula.ps =  G ~ X1+X2,
         grp.var = 'G',
         time.var = "tsurv", 
         type.boot = 1,
         index.var = 'R',
         evt.var = "delta",
         data.boot = FALSE,
         nboot = 50)

## ----eval  = FALSE, echo = TRUE-----------------------------------------------
# summary(res)

## ----eval  = TRUE, echo = FALSE-----------------------------------------------
summary(res)

## ----eval = TRUE--------------------------------------------------------------
res$log.HR$p.value

## ----eval = TRUE, echo  = FALSE, fig.width=12, fig.height=6, out.width="80%"----
plot(res$index.diag.plot)

## ----eval = TRUE, echo  = FALSE, fig.width=12, fig.height=6, out.width="80%"----
plot(res$smds.plot)

## ----eval = TRUE, echo  = FALSE, fig.width=12, fig.height=6, out.width="80%"----
plot(res$surv.plot)

## ----eval = FALSE, include= TRUE, echo = TRUE---------------------------------
# plot(res)

## ----eval = TRUE, include= TRUE, echo = TRUE----------------------------------
head(res$surv.diff)

## ----eval = TRUE, include= TRUE, echo = TRUE, fig.width=12, fig.height=6, out.width="80%"----
plot(x = res$surv.diff$time, y =  res$surv.diff$Average, lty = 1,
     ylim = c(min(res$surv.diff$Lower),max(res$surv.diff$Upper)),
     xlab = "Time",
     ylab = "Survival difference")
lines(x = res$surv.diff$time, y = res$surv.diff$Upper, lty = 2)
lines(x = res$surv.diff$time, y = res$surv.diff$Lower, lty = 2)

