#!/usr/bin/env Rscript
# 03_regression_table2.R -- Table 2 regression models: OLS with VIF, logistic
# odds ratios, and Zou (2004) modified Poisson risk ratios with robust
# sandwich standard errors. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

vif_ols <- function(fit, data) {
  terms <- attr(terms(fit), "term.labels")
  out <- numeric(length(terms)); names(out) <- terms
  for (t in terms) {
    others <- setdiff(terms, t)
    f <- as.formula(paste(t, "~", paste(others, collapse = " + ")))
    r2 <- summary(lm(f, data = data))$r.squared
    out[t] <- 1 / (1 - r2)
  }
  out
}

modified_poisson <- function(data, formula) {
  fit <- glm(formula, data = data, family = poisson(link = "log"))
  X <- model.matrix(fit)
  mu <- fitted(fit)
  resid <- residuals(fit, type = "response")
  bread <- solve(t(X) %*% (X * mu))
  meat <- t(X) %*% (X * resid^2)
  vcov_robust <- bread %*% meat %*% bread
  b <- coef(fit); se <- sqrt(diag(vcov_robust))
  data.frame(term = names(b), estimate = b, robust_se = se,
             rr = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
             p_value = 2 * pnorm(-abs(b / se)), stringsAsFactors = FALSE)
}

run_regression <- function(d) {
  ols <- lm(y_continuous ~ age + sex + bmi + treatment + comorbidity, data = d)
  vif <- vif_ols(ols, d)
  logit <- glm(y_binary ~ age + sex + bmi + treatment + comorbidity,
               data = d, family = binomial())
  lb <- coef(logit); lse <- sqrt(diag(vcov(logit)))
  logistic <- data.frame(term = names(lb), or = exp(lb),
                         ci_low = exp(lb - 1.96 * lse), ci_high = exp(lb + 1.96 * lse),
                         p_value = 2 * pnorm(-abs(lb / lse)), stringsAsFactors = FALSE)
  poisson <- modified_poisson(d, y_binary ~ age + sex + bmi + treatment + comorbidity)
  list(ols = summary(ols)$coefficients, vif = vif, logistic = logistic, poisson = poisson)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_regression.csv"), stringsAsFactors = FALSE)
  r <- run_regression(d)
  cat("Table 2 regression models (synthetic_demo_only=TRUE)\n")
  cat(sprintf("OLS R2=%.4f n=%d\n", summary(lm(y_continuous ~ age + sex + bmi + treatment + comorbidity, data = d))$r.squared, nrow(d)))
  cat("VIF:\n"); print(round(r$vif, 3))
  cat("Logistic OR (95% CI):\n")
  print(transform(r$logistic, or = round(or, 3), ci_low = round(ci_low, 3),
                  ci_high = round(ci_high, 3), p_value = signif(p_value, 3)))
  cat("Modified Poisson RR with HC0 robust SE:\n")
  print(transform(r$poisson, estimate = round(estimate, 3), robust_se = round(robust_se, 3),
                  rr = round(rr, 3), ci_low = round(ci_low, 3),
                  ci_high = round(ci_high, 3), p_value = signif(p_value, 3)))
  cat(sprintf("MAX_VIF=%.4f RR_TREATMENT=%.4f\n", max(r$vif),
              r$poisson$rr[r$poisson$term == "treatment"]))
}

if (sys.nframe() == 0L) main()
