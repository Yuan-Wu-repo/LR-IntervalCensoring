library(ICsurv)
library(interval)
library(survival)

data(Hemophilia)

data.set <- Hemophilia
data.set$L[data.set$d1 == 1] <- 0
data.set$R[data.set$d3 == 1] <- Inf

group <- rep("No", nrow(data.set))
group[data.set$Low == 1] <- "Low"
group[data.set$Medium == 1] <- "Medium"
group[data.set$High == 1] <- "High"
data.set$group <- group

################################################################################
#### Interval-censored nonparametric MLE
################################################################################
fit.ic <- icfit(Surv(L, R, type = "interval2") ~ group,
                data = data.set, control = icfitControl(maxit = 10^6))

print(ictest(Surv(L, R, type = "interval2") ~ group,
             data = data.set, control = icfitControl(maxit = 10^6),
             scores = "logrank1"))

################################################################################
#### Naive Kaplan-Meier
################################################################################
data.set$Time <- ifelse(data.set$d3 == 1, data.set$L, data.set$R)
data.set$Status <- as.integer(data.set$d3 == 0)

fit.km <- survfit(Surv(Time, Status) ~ group, data = data.set)
print(survdiff(Surv(Time, Status) ~ group, data = data.set))

save(data.set, fit.ic, fit.km, file = "Hemophilia_R_fits.RData")

## Prepare the input CSV for SAS PROC ICLIFETEST.
hemo <- data.frame(Left = data.set$L,
    Right = ifelse(is.infinite(data.set$R), NA, data.set$R),
    Group = data.set$group)
write.csv(hemo, "hemophilia_SAS_input.csv",
          row.names = FALSE, na = "")
