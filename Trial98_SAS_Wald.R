## Trial 98: individual and global SAS Wald p-values.
## Use the exported PROC ICPHREG estimates and covariance matrix.

sas.est <- read.csv("trial98_SAS_estimates.csv")
sas.cov <- read.csv("trial98_SAS_covariance.csv", row.names = 1)

covariate.names <- c("Treatment", "Age", "Village2", "Village3",
                     "Village4", "Village5", "Village6")
sas.est <- sas.est[match(covariate.names, sas.est$Parameter), ]
beta.sas <- sas.est$Estimate
se.sas <- sas.est$StdErr
V.sas <- as.matrix(sas.cov[covariate.names, covariate.names])

## Use the reported chi-square statistics for individual tests.
p.sas <- pchisq(as.numeric(sas.est$ChiSq), df = 1, lower.tail = FALSE)
## For the three nonsmall p-values, retain SAS's reported values
## rather than recalculating from chi-square statistics rounded to two decimals.
ind <- match(c("Age", "Village4", "Village6"), covariate.names)
p.sas[ind] <- as.numeric(sas.est$ProbChiSq[ind])

## Global Wald test for the seven regression coefficients.
p.global.sas <- pchisq(drop(t(beta.sas) %*% solve(V.sas, beta.sas)),
                       df = length(beta.sas), lower.tail = FALSE)

results <- data.frame(Covariate = covariate.names, Estimate = beta.sas,
                      SE = se.sas, P_value = p.sas)
print(results)
print(c(Global = p.global.sas))

write.csv(data.frame(Covariate = c(covariate.names, "Global"),
                     P_value = c(p.sas, p.global.sas)),
          "trial98_SAS_pvalues.csv", row.names = FALSE)
