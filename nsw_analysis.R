library(gtools)
library(MatchIt)
library(Matching)

set.seed(2132)

### Data
## observational sample (from MatchIt)
data(lalonde, package = "MatchIt")
nsw_data <- lalonde
nsw_data$black <- as.numeric(nsw_data$race == "black")
nsw_data$hisp  <- as.numeric(nsw_data$race == "hispan")
nsw_data$u74   <- as.numeric(nsw_data$re74 == 0)
nsw_data$u75   <- as.numeric(nsw_data$re75 == 0)
n <- nrow(nsw_data)


## experimental sample (from Matching)
data(lalonde, package = "Matching")
exp_data <- lalonde

taus <- c(0.50, 0.75, 0.90)

## function to get minimizer of the weighted check loss
wquant <- function(y, w, tau){
  o  <- order(y)
  cw <- cumsum(w[o]) / sum(w[o])
  y[o][which(cw >= tau)[1]]
}

### Experimental benchmarks
bench <- c(NA,
           ##ATT
           mean(exp_data$re78[exp_data$treat == 1]) - mean(exp_data$re78[exp_data$treat == 0]),
           #Quantile
           quantile(exp_data$re78[exp_data$treat == 1], taus, type = 1) -
             quantile(exp_data$re78[exp_data$treat == 0], taus, type = 1))
names(bench) <- c("psreg", "att", "qtt50", "qtt75", "qtt90")
bench


###BB (Method II): propensity score re-estimated within each draw
BB <- 1000
Boot_res_bb  <- array(0, c(BB, 5))
Boot_res_fix <- array(0, c(BB, 5))
colnames(Boot_res_bb) <- colnames(Boot_res_fix) <- names(bench)

## propensity score at the full-sample estimate (fixed gamma)
ps.glm <- glm(treat ~ age + I(age^2) + educ + I(educ^2) + married + nodegree + black + hisp +
                re74 + re75 + I(re74^2) + I(re75^2) + u74 + u75 + educ:re74,
              data = nsw_data, family = quasibinomial)
ps_fix <- pmin(pmax(ps.glm$fitted.values, 0.01), 0.99)

for (i in 1:BB){
  w <- as.numeric(rdirichlet(1, rep(1, n)))

  ## first stage: weighted logistic propensity model, scores trimmed to [0.01, 0.99]
  ps.glm_bb <- glm(treat ~ age + I(age^2) + educ + I(educ^2) + married + nodegree + black + hisp +
                     re74 + re75 + I(re74^2) + I(re75^2) + u74 + u75 + educ:re74,
                   data = nsw_data, weights = w, family = quasibinomial)
  nsw_data$ps_bb <- pmin(pmax(ps.glm_bb$fitted.values, 0.01), 0.99)

  ## second stage, target 1: propensity score regression (squared loss)
  or.lm_bb <- lm(re78 ~ treat + age + educ + black + hisp + married + nodegree +
                   re74 + re75 + u74 + u75 + ps_bb,
                 data = nsw_data, weights = w)
  Boot_res_bb[i, 1] <- or.lm_bb$coefficients["treat"]

  ## target 2: ATT (weighted squared loss with ATT weights)
  wt <- w * ifelse(nsw_data$treat == 1, 1, nsw_data$ps_bb / (1 - nsw_data$ps_bb))
  d  <- nsw_data$treat
  y  <- nsw_data$re78
  Boot_res_bb[i, 2] <- sum(wt * y * d) / sum(wt * d) - sum(wt * y * (1 - d)) / sum(wt * (1 - d))

  ## target 3: QTT (weighted check loss)
  for (k in 1:3){
    Boot_res_bb[i, 2 + k] <- wquant(y[d == 1], wt[d == 1], taus[k]) - wquant(y[d == 0], wt[d == 0], taus[k])
  }

  ## same draw, propensity score held fixed at its full-sample estimate
  nsw_data$ps_fix <- ps_fix
  or.lm_fix <- lm(re78 ~ treat + age + educ + black + hisp + married + nodegree +
                    re74 + re75 + u74 + u75 + ps_fix,
                  data = nsw_data, weights = w)
  Boot_res_fix[i, 1] <- or.lm_fix$coefficients["treat"]
  wt_fix <- w * ifelse(d == 1, 1, ps_fix / (1 - ps_fix))
  Boot_res_fix[i, 2] <- sum(wt_fix * y * d) / sum(wt_fix * d) - sum(wt_fix * y * (1 - d)) / sum(wt_fix * (1 - d))
  for (k in 1:3){
    Boot_res_fix[i, 2 + k] <- wquant(y[d == 1], wt_fix[d == 1], taus[k]) - wquant(y[d == 0], wt_fix[d == 0], taus[k])
  }
}


###DP (Method III): predictive-to-posterior via Polya urn
al <- 1
N  <- 10 * n

## Get the based measure estimated parameter
or.lm <- lm(re78 ~ treat + age + educ + black + hisp + married + nodegree +
              re74 + re75 + u74 + u75, data = nsw_data)
pred    <- or.lm$fitted.values
est.sig <- summary(or.lm)$sigma

DP_res <- array(0, c(BB, 5))
colnames(DP_res) <- names(bench)

for (i in 1:BB){
  ind   <- numeric(N)
  y_new <- numeric(N)
  for (j in 1:N){
    if (runif(1) < (al + n) / (al + n + j - 1)){
      ind[j] <- sample(1:n, 1)
      if (runif(1) < n / (al + n)){
        y_new[j] <- nsw_data$re78[ind[j]]                          # observed unit
      } else {
        y_new[j] <- max(0, rnorm(1, pred[ind[j]], est.sig))       # base measure
      }
    } else {
      k <- sample(1:(j - 1), 1)
      ind[j]   <- ind[k]
      y_new[j] <- y_new[k]
    }
  }
  new_data <- nsw_data[ind, ]
  new_data$re78 <- y_new

  ps.glm_dp <- glm(treat ~ age + I(age^2) + educ + I(educ^2) + married + nodegree + black + hisp +
                     re74 + re75 + I(re74^2) + I(re75^2) + u74 + u75 + educ:re74,
                   data = new_data, family = quasibinomial)
  new_data$ps_dp <- pmin(pmax(ps.glm_dp$fitted.values, 0.01), 0.99)

  or.lm_dp <- lm(re78 ~ treat + age + educ + black + hisp + married + nodegree +
                   re74 + re75 + u74 + u75 + ps_dp, data = new_data)
  DP_res[i, 1] <- or.lm_dp$coefficients["treat"]

  wt <- ifelse(new_data$treat == 1, 1, new_data$ps_dp / (1 - new_data$ps_dp))
  d  <- new_data$treat
  y  <- new_data$re78
  
  ## IPW estimator for ATT
  DP_res[i, 2] <- sum(wt * y * d) / sum(wt * d) - sum(wt * y * (1 - d)) / sum(wt * (1 - d))
  for (k in 1:3){
    DP_res[i, 2 + k] <- wquant(y[d == 1], wt[d == 1], taus[k]) - wquant(y[d == 0], wt[d == 0], taus[k])
  }
}


###Frequentist method
Freq_boot <- array(0, c(BB, 5))
colnames(Freq_boot) <- names(bench)
for (i in 0:BB){
  if (i == 0) {idx <- 1:n}
    else {idx <- sample(1:n, n, replace = TRUE)}
  boot_data <- nsw_data[idx, ]

  ps.glm_f <- glm(treat ~ age + I(age^2) + educ + I(educ^2) + married + nodegree + black + hisp +
                    re74 + re75 + I(re74^2) + I(re75^2) + u74 + u75 + educ:re74,
                  data = boot_data, family = quasibinomial)
  boot_data$ps_f <- pmin(pmax(ps.glm_f$fitted.values, 0.01), 0.99)
  or.lm_f <- lm(re78 ~ treat + age + educ + black + hisp + married + nodegree +
                  re74 + re75 + u74 + u75 + ps_f, data = boot_data)

  wt <- ifelse(boot_data$treat == 1, 1, boot_data$ps_f / (1 - boot_data$ps_f))
  d  <- boot_data$treat
  y  <- boot_data$re78
  res_f <- c(or.lm_f$coefficients["treat"],
             sum(wt * y * d) / sum(wt * d) - sum(wt * y * (1 - d)) / sum(wt * (1 - d)),
             sapply(taus, function(t) wquant(y[d == 1], wt[d == 1], t) - wquant(y[d == 0], wt[d == 0], t)))
  if (i == 0) Freq_point <- res_f else Freq_boot[i, ] <- res_f
}


### Results
apply(Boot_res_bb, 2, mean)
apply(Boot_res_bb, 2, function(x) quantile(x, prob = 0.025))
apply(Boot_res_bb, 2, function(x) quantile(x, prob = 0.975))

apply(Boot_res_fix, 2, mean)
apply(Boot_res_fix, 2, function(x) quantile(x, prob = 0.025))
apply(Boot_res_fix, 2, function(x) quantile(x, prob = 0.975))

apply(DP_res, 2, mean)
apply(DP_res, 2, function(x) quantile(x, prob = 0.025))
apply(DP_res, 2, function(x) quantile(x, prob = 0.975))

Freq_point
apply(Freq_boot, 2, function(x) quantile(x, prob = 0.025))
apply(Freq_boot, 2, function(x) quantile(x, prob = 0.975))

c(BB = sd(Boot_res_bb[, 1]), BB_fix = sd(Boot_res_fix[, 1]), DP = sd(DP_res[, 1]))


