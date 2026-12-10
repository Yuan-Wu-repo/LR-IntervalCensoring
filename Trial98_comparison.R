## Trial 98 real-data comparison for the interval-censoring book chapter.
## Shared analysis blocks are identical to Trial98_analysis.R.
## Run from the repository directory containing the Excel file and functions.R.
## Output CSV files are written to the working directory.

library(MASS)
library(pracma)
library(splines)
library(survival)
library(ICsurv)
library(PenIC)
library(icenReg)
library(readxl)

source("functions.R")

set.seed(123456)

## Number of model-based bootstrap replicates used for the final analysis.
B.boot <- 1000

#######################################################################################
#### Trial 98 data: adjusted Cox PH model used in the PH diagnostic
#######################################################################################
dat <- read_excel("Trial98_interval_censored_451.xlsx", sheet = "Analysis_ready")

size <- nrow(dat)

## 0 = placebo, 1 = primaquine; Village 1 is the reference group.
Xp <- cbind(
    Treatment = dat$treatment_code,
    Age = (dat$age_years - mean(dat$age_years)) / sd(dat$age_years),
    Village2 = as.numeric(dat$village_group == 2),
    Village3 = as.numeric(dat$village_group == 3),
    Village4 = as.numeric(dat$village_group == 4),
    Village5 = as.numeric(dat$village_group == 5),
    Village6 = as.numeric(dat$village_group == 6)
)

covariate.names <- colnames(Xp)
n.variable <- ncol(Xp)

cat("\nTrial 98 analysis\n")
cat("n =", size, "\n")
cat("Covariates:", paste(covariate.names, collapse = ", "), "\n")

#######################################################################################
#### Zeng software
#######################################################################################
### Zeng software
zeng.exe <- tempfile("unireg_")
file.copy("unireg", zeng.exe, overwrite = TRUE)
Sys.chmod(zeng.exe, mode = "0755")

#######################################################################################
#### interval-censoring coding
#######################################################################################
## status = 1: infection time lies in (L_days, R_days]
## status = 0: right censored at L_days

delta1 <- rep(0, size)
delta2 <- as.numeric(dat$status)
delta3 <- 1 - delta2

Li <- as.numeric(dat$L_days)
Ri <- ifelse(delta2 == 1, as.numeric(dat$R_days), Li)

ctu <- rep(0, size)
ctv <- rep(0, size)

ctu[delta2 == 1] <- Li[delta2 == 1]
ctv[delta2 == 1] <- Ri[delta2 == 1]

ctv[delta3 == 1] <- Li[delta3 == 1]
ctu[delta3 == 1] <- ctv[delta3 == 1] - 0.001

z <- t(Xp)
oldz <- z

d1 <- delta1
d2 <- delta2
d3 <- delta3

n.spline <- floor(size^(1/3)) + 3
spline.ord <- 4

cat("Left/interval/right counts:", sum(delta1), sum(delta2), sum(delta3), "\n")
cat("n.spline =", n.spline, "\n")

#######################################################################################
#### proposed sieve MLE (UM)
#######################################################################################
knotb <- get_knots(ctu, ctv, delta1, delta2, delta3)

bspu <- t(splineDesign(knots = knotb, x = ctu, ord = spline.ord,
                       outer.ok = TRUE))
pre.ispu <- apply(bspu, 2, rev)
ispu <- apply(pre.ispu, 2, cumsum)
ispu <- apply(ispu, 2, rev)
ispu <- ispu[-1, , drop = FALSE]

bspv <- t(splineDesign(knots = knotb, x = ctv, ord = spline.ord,
                       outer.ok = TRUE))
pre.ispv <- apply(bspv, 2, rev)
ispv <- apply(pre.ispv, 2, cumsum)
ispv <- apply(ispv, 2, rev)
ispv <- ispv[-1, , drop = FALSE]

number.ones1 <- matrix(1, 1, sum(delta1))
number.ones2 <- matrix(1, 1, sum(delta2))
number.ones3 <- matrix(1, 1, sum(delta3))

z <- oldz
fixsubx <- matrix(0, 1, size)
n.total <- n.spline + n.variable

out.full <- optim(
    par = rep(0, n.total), fn = loglike, gr = gradient,
    method = "BFGS", control = list(reltol = 1e-20)
)

betaest <- out.full$par[(n.spline + 1):(n.spline + n.variable)]
names(betaest) <- covariate.names
loglikefull <- loglike(out.full$par)

## baseline survival estimate
t.max <- max(c(Li, Ri), na.rm = TRUE)
t.seq <- seq(0, t.max, length.out = max(225, ceiling(t.max) + 1))

bsp <- t(splineDesign(knots = knotb, x = t.seq, ord = spline.ord,
                      outer.ok = TRUE))
pre.isp <- apply(bsp, 2, rev)
isp <- apply(pre.isp, 2, cumsum)
isp <- apply(isp, 2, rev)
isp <- isp[-1, , drop = FALSE]

hazest <- c(matrix(exp(out.full$par[1:n.spline]), 1, n.spline) %*% isp)
surv.um <- exp(-hazest)

#######################################################################################
#### variance based on Huang et al. / Zhang et al. least-square approach
#######################################################################################
hat_O <- observ.beta(out.full$par) -
         observ.beta.lambda(out.full$par) %*%
         ginv(observ.lambda(out.full$par)) %*%
         t(observ.beta.lambda(out.full$par))

diag.inv <- apply(rbind(diag(ginv(hat_O)), rep(0, n.variable)), 2, max)
se <- sqrt(diag.inv / size)
names(se) <- covariate.names

p.wald1.local <- 2 * pnorm(abs(betaest / se), lower.tail = FALSE)
p.wald1.global <- pchisq(
    q = t(betaest) %*% hat_O %*% betaest * size,
    df = n.variable, lower.tail = FALSE
)
p.wald1 <- c(p.wald1.local, Any = p.wald1.global)

#######################################################################################
#### ICsurv estimation and Wald inference
#######################################################################################
fitsemi <- fast.PH.ICsurv.EM(
    d1, d2, d3, Li, Ri, Xp,
    n.int = n.spline - 3,
    order = spline.ord - 1,
    g0 = rep(1, n.spline),
    b0 = rep(0, n.variable),
    t.seq = t.seq,
    tol = 0.001
)

surv.ICsurv <- exp(-c(fitsemi$hz))
diagvar.b <- apply(rbind(diag(fitsemi$var.b), rep(0, n.variable)), 2, max)
se.ICsurv <- sqrt(diagvar.b)

p.wald2.local <- 2 * pnorm(abs(fitsemi$b / se.ICsurv), lower.tail = FALSE)
p.wald2.global <- pchisq(
    q = t(fitsemi$b) %*% ginv(fitsemi$var.b) %*% fitsemi$b,
    df = n.variable, lower.tail = FALSE
)
p.wald2 <- c(p.wald2.local, Any = p.wald2.global)

#######################################################################################
#### ordinary likelihood ratio tests: each coefficient and global null
#######################################################################################
loglikepart <- rep(NA_real_, n.variable)
out.reduced <- vector("list", n.variable)

for (jj in seq_len(n.variable)) {
    z <- oldz[-jj, , drop = FALSE]
    fixsubx <- matrix(0 * oldz[jj, ], 1, size)
    n.total <- n.spline + n.variable - 1

    ## For the nested reduced model, initialize nuisance parameters at the
    ## corresponding full-model MLE rather than at zero.
    par.start <- c(
        out.full$par[1:n.spline],
        betaest[-jj]
    )

    out.reduced[[jj]] <- optim(
        par = par.start, fn = loglike, gr = gradient,
        method = "BFGS", control = list(reltol = 1e-20)
    )
    loglikepart[jj] <- loglike(out.reduced[[jj]]$par)
}

z <- oldz
fixsubx <- matrix(0, 1, n.variable) %*% oldz
n.total <- n.spline
out.null <- optim(
    par = out.full$par[1:n.spline], fn = loglike, gr = gradient,
    method = "BFGS", control = list(reltol = 1e-20)
)
loglikenull <- loglike(out.null$par)

lr.obs <- c(
    -2 * (loglikefull - loglikepart),
    Any = -2 * (loglikefull - loglikenull)
)
names(lr.obs) <- c(covariate.names, "Any")

p.lrt <- c(
    pchisq(lr.obs[seq_len(n.variable)], df = 1, lower.tail = FALSE),
    pchisq(lr.obs[n.variable + 1], df = n.variable, lower.tail = FALSE)
)
names(p.lrt) <- c(covariate.names, "Any")

#######################################################################################
#### model-based bootstrap for the proposed LRT
#######################################################################################
## Use each participant's usable actual assessment times for bootstrap data generation.
assessment <- read_excel("Trial98_interval_censored_451.xlsx", sheet = "Assessment_schedule")
assessment <- assessment[assessment$usable_for_analysis == 1, ]
visit.schedule <- lapply(dat$studyid, function(id) {
    sort(assessment$study_day[assessment$studyid == id])
})

## save observed proposed-method data and spline construction
delta1.obs <- delta1
delta2.obs <- delta2
delta3.obs <- delta3
ctu.obs <- ctu
ctv.obs <- ctv
knotb.obs <- knotb
bspu.obs <- bspu
bspv.obs <- bspv
ispu.obs <- ispu
ispv.obs <- ispv

## The observed spline basis covers all usable assessment times.
## Use the corresponding reduced-model MLEs computed above to generate data
## under each individual null and the global null.
alpha.null <- vector("list", n.variable + 1)
beta.null <- vector("list", n.variable + 1)
for (jj in seq_len(n.variable)) {
    alpha.null[[jj]] <- out.reduced[[jj]]$par[1:n.spline]
    beta.tmp <- rep(0, n.variable)
    beta.tmp[-jj] <- out.reduced[[jj]]$par[(n.spline + 1):
                                         (n.spline + n.variable - 1)]
    beta.null[[jj]] <- beta.tmp
}
alpha.null[[n.variable + 1]] <- out.null$par[1:n.spline]
beta.null[[n.variable + 1]] <- rep(0, n.variable)

## Evaluate the fitted null cumulative hazard at every assessment day.
## Comparing an Exp(1) draw to these hazards locates the generated event
## in its new interval without numerically inverting the cumulative hazard.
visit.grid <- sort(unique(unlist(visit.schedule)))
bsp.visit <- t(splineDesign(knots = knotb.obs, x = visit.grid,
                           ord = spline.ord, outer.ok = TRUE))
isp.visit <- apply(bsp.visit, 2, rev)
isp.visit <- apply(isp.visit, 2, cumsum)
isp.visit <- apply(isp.visit, 2, rev)
isp.visit <- isp.visit[-1, , drop = FALSE]
visit.index <- lapply(visit.schedule, function(v) match(v[-1], visit.grid))

pvalue.boot <- rep(NA_real_, n.variable + 1)
n.boot.success <- rep(0, n.variable + 1)
names(pvalue.boot) <- names(n.boot.success) <- c(covariate.names, "Any")

for (jj in seq_len(n.variable + 1)) {
    cat("\nBootstrap test", jj, "of", n.variable + 1,
        "-", names(pvalue.boot)[jj], "\n")

    haz.visit <- c(matrix(exp(alpha.null[[jj]]), 1, n.spline) %*%
                   isp.visit)
    risk.null <- exp(crossprod(beta.null[[jj]], oldz))
    haz.null <- lapply(seq_len(size), function(ii) {
        haz.visit[visit.index[[ii]]] * risk.null[ii]
    })

    lr.boot <- rep(NA_real_, B.boot)

    for (bb in seq_len(B.boot)) {
        if (bb %% 100 == 0)
            cat("bootstrap replicate", bb, "of", B.boot, "\n")

        ## Generate one event under the fitted null for each participant,
        ## then determine the interval from the fixed full assessment schedule.
        event.threshold <- rexp(size)
        delta1 <- rep(0, size)
        delta2 <- rep(0, size)
        delta3 <- rep(0, size)
        ctu <- rep(0, size)
        ctv <- rep(0, size)

        for (ii in seq_len(size)) {
            visits <- visit.schedule[[ii]]
            hit <- which(haz.null[[ii]] >= event.threshold[ii])
            if (length(hit) > 0) {
                kk <- hit[1]
                ## First-visit infections are coded as (0, first visit],
                ## consistent with the observed Trial 98 data.
                delta2[ii] <- 1
                ctu[ii] <- visits[kk]
                ctv[ii] <- visits[kk + 1]
            } else {
                delta3[ii] <- 1
                ctv[ii] <- tail(visits, 1)
                ctu[ii] <- ctv[ii] - 0.001
            }
        }

        knotb <- get_knots(ctu, ctv, delta1, delta2, delta3)

        bspu <- t(splineDesign(knots = knotb, x = ctu, ord = spline.ord,
                               outer.ok = TRUE))
        pre.ispu <- apply(bspu, 2, rev)
        ispu <- apply(pre.ispu, 2, cumsum)
        ispu <- apply(ispu, 2, rev)
        ispu <- ispu[-1, , drop = FALSE]

        bspv <- t(splineDesign(knots = knotb, x = ctv, ord = spline.ord,
                               outer.ok = TRUE))
        pre.ispv <- apply(bspv, 2, rev)
        ispv <- apply(pre.ispv, 2, cumsum)
        ispv <- apply(ispv, 2, rev)
        ispv <- ispv[-1, , drop = FALSE]

        number.ones1 <- matrix(1, 1, sum(delta1))
        number.ones2 <- matrix(1, 1, sum(delta2))
        number.ones3 <- matrix(1, 1, sum(delta3))

        ## full fit
        z <- oldz
        fixsubx <- matrix(0, 1, size)
        n.total <- n.spline + n.variable
        out.boot.full <- optim(
            par = rep(0, n.total), fn = loglike, gr = gradient,
            method = "BFGS", control = list(reltol = 1e-20)
        )
        loglikefull.boot <- loglike(out.boot.full$par)
        beta.boot.full <- out.boot.full$par[(n.spline + 1):
                                            (n.spline + n.variable)]

        ## corresponding individual or global null fit
        if (jj <= n.variable) {
            z <- oldz[-jj, , drop = FALSE]
            fixsubx <- matrix(0 * oldz[jj, ], 1, size)
            n.total <- n.spline + n.variable - 1
            out.boot.null <- optim(
                par = c(out.boot.full$par[1:n.spline], beta.boot.full[-jj]),
                fn = loglike, gr = gradient,
                method = "BFGS", control = list(reltol = 1e-20)
            )
        } else {
            z <- oldz
            fixsubx <- matrix(0, 1, n.variable) %*% oldz
            n.total <- n.spline
            out.boot.null <- optim(
                par = out.boot.full$par[1:n.spline], fn = loglike, gr = gradient,
                method = "BFGS", control = list(reltol = 1e-20)
            )
        }
        loglikenull.boot <- loglike(out.boot.null$par)
        lr.boot[bb] <- -2 * (loglikefull.boot - loglikenull.boot)
    }

    lr.boot <- lr.boot[is.finite(lr.boot)]
    n.boot.success[jj] <- length(lr.boot)
    pvalue.boot[jj] <- mean(lr.boot >= lr.obs[jj])
}

## restore observed proposed-method data
delta1 <- delta1.obs
delta2 <- delta2.obs
delta3 <- delta3.obs
ctu <- ctu.obs
ctv <- ctv.obs
knotb <- knotb.obs
bspu <- bspu.obs
bspv <- bspv.obs
ispu <- ispu.obs
ispv <- ispv.obs
number.ones1 <- matrix(1, 1, sum(delta1))
number.ones2 <- matrix(1, 1, sum(delta2))
number.ones3 <- matrix(1, 1, sum(delta3))
z <- oldz
fixsubx <- matrix(0, 1, size)
n.total <- n.spline + n.variable

#######################################################################################
#### Lu et al. penalized estimator
#######################################################################################
qn.lu <- ceiling(size^(1/3)) - 2
order.lu <- 3
t.seq.lu <- seq(0.01, max(c(Li, Ri)), length.out = 100)

set.seed(123456)
g0.lu <- sort(runif(n.spline, -1, 1))
fit.lu <- suppressWarnings(PenIC::EM_fit(
    g0 = g0.lu, b0 = rep(0, n.variable),
    d1 = d1, d2 = d2, d3 = d3,
    Li = Li, Ri = Ri, Z = Xp,
    nsub = size, alpha = 0, qn = qn.lu,
    order = order.lu, t.seq = t.seq.lu,
    tol = 1e-5, itmax = 500, lamu = 1e5
))

beta.lu <- fit.lu$b
se.lu <- fit.lu$se
var.lu <- lu.var(fit.lu, d1, d2, d3, Li, Ri, Xp, qn.lu, order.lu)
p.lu <- c(
    2 * pnorm(abs(beta.lu / se.lu), lower.tail = FALSE),
    pchisq(
        q = t(beta.lu) %*% ginv(var.lu) %*% beta.lu,
        df = n.variable, lower.tail = FALSE
    )
)

## For alpha = 0, PenIC returns the log cumulative baseline hazard.
surv.lu <- exp(-exp(fit.lu$base))

names(beta.lu) <- names(se.lu) <- covariate.names
names(p.lu) <- c(covariate.names, "Any")

#######################################################################################
#### Zeng et al.
#######################################################################################
L.zeng <- Li
R.zeng <- Ri
R.zeng[d3 == 1] <- Inf
X.zeng <- Xp
colnames(X.zeng) <- paste0("Z", seq_len(n.variable))

dat.zeng <- data.frame(LeftTime = L.zeng, RightTime = R.zeng, X.zeng,
                       check.names = FALSE)
infile <- tempfile(fileext = ".txt")
outfile <- tempfile(fileext = ".txt")
write.table(dat.zeng, file = infile, sep = "\t", row.names = FALSE, quote = FALSE)

model.string <- paste0("(LeftTime,RightTime)=", paste(colnames(X.zeng), collapse = "+"))
args <- c("--in", shQuote(infile), "--out", shQuote(outfile),
          "--r", "0", "--model", shQuote(model.string),
          "--inf_char", "Inf", "--max_itr", "2000")
system2(zeng.exe, args = args, stdout = FALSE, stderr = FALSE)

## Regression coefficients and covariance matrix from the Zeng output.
x <- trimws(gsub("\\t", " ", readLines(outfile, warn = FALSE)))
x <- x[nchar(x) > 0]
hh <- grep("^Covariate", x, ignore.case = TRUE)[1]
header <- strsplit(x[hh], "[[:space:]]+")[[1]]
est.col <- which(tolower(header) == "estimate")

beta.zeng <- numeric(n.variable)
for (jj in seq_len(n.variable)) {
    ii <- grep(paste0("^Z", jj, "[[:space:]]+"), x)
    ii <- ii[ii > hh][1]
    beta.zeng[jj] <- as.numeric(strsplit(x[ii], "[[:space:]]+")[[1]][est.col])
}

iv <- grep("variance", x, ignore.case = TRUE)[1]
it <- grep("^Time[[:space:]]+Estimate", x, ignore.case = TRUE)
it <- it[it > iv][1]
rows <- list()
for (aa in x[(iv + 1):(it - 1)]) {
    num <- suppressWarnings(as.numeric(strsplit(aa, "[[:space:]]+")[[1]]))
    num <- num[is.finite(num)]
    if (length(num) >= n.variable)
        rows[[length(rows) + 1]] <- tail(num, n.variable)
}
vhat <- do.call(rbind, rows[seq_len(n.variable)])
vhat <- (vhat + t(vhat)) / 2
basehat <- read_zeng_base(outfile)
unlink(c(infile, outfile))

fit.zeng <- list(b = beta.zeng, var = vhat, base = basehat)
se.zeng <- sqrt(diag(fit.zeng$var))
p.zeng <- c(
    2 * pnorm(abs(beta.zeng / se.zeng), lower.tail = FALSE),
    pchisq(
        q = t(beta.zeng) %*% ginv(fit.zeng$var) %*% beta.zeng,
        df = n.variable, lower.tail = FALSE
    )
)

ind.zeng <- findInterval(t.seq, fit.zeng$base$time)
haz.zeng <- c(0, fit.zeng$base$cumhaz)[ind.zeng + 1]
surv.zeng <- exp(-haz.zeng)

names(beta.zeng) <- names(se.zeng) <- covariate.names
names(p.zeng) <- c(covariate.names, "Any")

#######################################################################################
#### icenReg: semiparametric Cox PH with bootstrap standard errors
#######################################################################################
trial.dat <- data.frame(
    Left = Li,
    Right = ifelse(delta3 == 1, Inf, Ri),
    Xp
)

ph.formula <- Surv(Left, Right, type = "interval2") ~
    Treatment + Age + Village2 + Village3 + Village4 + Village5 + Village6

set.seed(246810)
fit.icenReg <- icenReg::ic_sp(
    ph.formula, data = trial.dat, model = "ph", bs_samples = 500
)

beta.icenReg <- fit.icenReg$coefficients[covariate.names]
V.icenReg <- vcov(fit.icenReg)[covariate.names, covariate.names]
se.icenReg <- sqrt(diag(V.icenReg))
p.icenReg <- c(
    2 * pnorm(abs(beta.icenReg / se.icenReg), lower.tail = FALSE),
    Any = pchisq(t(beta.icenReg) %*% ginv(V.icenReg) %*% beta.icenReg,
                 df = n.variable, lower.tail = FALSE)
)

#######################################################################################
#### Weibull: convert survreg AFT coefficients to the Cox PH scale
#######################################################################################
fit.weibull <- survreg(ph.formula, data = trial.dat, dist = "weibull")

alpha <- coef(fit.weibull)[covariate.names]
sigma <- fit.weibull$scale
beta.weibull <- -alpha / sigma

## Delta method, including the uncertainty in log(sigma).
V.aft <- vcov(fit.weibull)
ind <- match(covariate.names, names(coef(fit.weibull)))
J <- matrix(0, n.variable, ncol(V.aft))
for (j in seq_len(n.variable)) {
    J[j, ind[j]] <- -1 / sigma
    J[j, ncol(V.aft)] <- alpha[j] / sigma
}
V.weibull <- J %*% V.aft %*% t(J)
se.weibull <- sqrt(diag(V.weibull))
p.weibull <- c(
    2 * pnorm(abs(beta.weibull / se.weibull), lower.tail = FALSE),
    Any = pchisq(t(beta.weibull) %*% ginv(V.weibull) %*% beta.weibull,
                 df = n.variable, lower.tail = FALSE)
)

#######################################################################################
#### Chapter tables: estimates, SEs, and local/global p-values
#######################################################################################
## The proposed bootstrap LRT uses the UM fit and has no separate beta or SE.

estimate.results <- rbind(
    UM = betaest,
    ICsurv = fitsemi$b,
    Zeng = beta.zeng,
    Lu = beta.lu,
    icenReg = beta.icenReg,
    Weibull = beta.weibull
)
se.results <- rbind(
    UM = se,
    ICsurv = se.ICsurv,
    Zeng = se.zeng,
    Lu = se.lu,
    icenReg = se.icenReg,
    Weibull = se.weibull
)
colnames(estimate.results) <- colnames(se.results) <- covariate.names

pvalue.results <- rbind(
    `Bootstrap LRT` = pvalue.boot,
    `UM Wald` = p.wald1,
    `ICsurv Wald` = p.wald2,
    `Zeng Wald` = p.zeng,
    `Lu Wald` = p.lu,
    `icenReg Wald` = p.icenReg,
    `Weibull Wald` = p.weibull
)
colnames(pvalue.results) <- c(covariate.names, "Any")

cat("\nCoefficient estimates\n")
print(estimate.results)
cat("\nStandard errors\n")
print(se.results)
cat("\nP-values (including global tests)\n")
print(pvalue.results)

write.csv(data.frame(Method = rownames(estimate.results), estimate.results,
                     check.names = FALSE),
          "trial98_chapter_estimates.csv", row.names = FALSE)
write.csv(data.frame(Method = rownames(se.results), se.results,
                     check.names = FALSE),
          "trial98_chapter_SEs.csv", row.names = FALSE)
write.csv(data.frame(Method = rownames(pvalue.results), pvalue.results,
                     check.names = FALSE),
          "trial98_chapter_pvalues.csv", row.names = FALSE)

## One row per method and covariate, for direct use in the chapter.
comparison <- data.frame(
    Method = rep(rownames(estimate.results), each = n.variable),
    Covariate = rep(covariate.names, nrow(estimate.results)),
    Estimate = as.vector(t(estimate.results)),
    SE = as.vector(t(se.results)),
    P_value = as.vector(t(pvalue.results[-1, seq_len(n.variable)]))
)
write.csv(comparison, "trial98_chapter_comparison.csv", row.names = FALSE)

## SAS can use this CSV for PROC ICPHREG (missing Right = right censored).
write.csv(data.frame(Left = Li,
                     Right = ifelse(delta3 == 1, NA_real_, Ri), Xp),
          "trial98_SAS_input.csv", row.names = FALSE, na = "")

write.csv(data.frame(
    Covariate = c(covariate.names, "Any"),
    LR = as.numeric(lr.obs),
    Bootstrap_pvalue = as.numeric(pvalue.boot),
    Successful_bootstrap_fits = as.integer(n.boot.success)
), "trial98_chapter_bootstrap_details.csv", row.names = FALSE)

#######################################################################################
#### interval-censored proportional hazards diagnostic of Xu, Zeng, and Lin (2026)
#######################################################################################
B.ph <- 10000

## Use the authors' two C++ files in the working directory.
helper.names <- c("xu_unireg_indep.cpp", "xu_profile_dep_fast.cpp")
helper.urls <- c(
    "https://raw.githubusercontent.com/yangjc-xu/check-cox-int/main/application-code/unireg_indep.cpp",
    "https://raw.githubusercontent.com/yangjc-xu/check-cox-int/main/application-code/profile_dep_fast.cpp"
)
for (kk in seq_along(helper.names)) {
    if (!file.exists(helper.names[kk]))
        download.file(helper.urls[kk], helper.names[kk], mode = "wb")
}
Rcpp::sourceCpp(helper.names[1])
Rcpp::sourceCpp(helper.names[2])

n.ph <- nrow(Xp)
L.ph <- Li
R.ph <- Ri
R.ph[delta3 == 1] <- Inf
X.ph <- Xp

simpdat.ph <- data.frame(
    Subject_ID = seq_len(n.ph),
    Left_Time = L.ph,
    Right_Time = R.ph,
    R_star = ifelse(is.infinite(R.ph), L.ph, R.ph),
    new_ID = seq_len(n.ph)
)
simpdat.ph <- simpdat.ph[order(simpdat.ph$R_star, decreasing = TRUE), ]
simpdat.ph <- as.matrix(simpdat.ph)

Time.ph <- unique(c(
    simpdat.ph[simpdat.ph[,2] != 0, 2],
    simpdat.ph[is.finite(simpdat.ph[,3]), 3]
))
Time.ph <- sort(Time.ph, decreasing = TRUE)

cat("\nFitting Trial 98 adjusted interval-censored Cox model for PH diagnostic\n")
fit.ph <- unireg_indep_EM(X.ph, simpdat.ph, 0.001, Time.ph)

p.ph <- ncol(X.ph)
beta.new.ph <- c(fit.ph$beta, 0)
time.grid.ph <- seq(0, max(Time.ph), length.out = 51)

set.seed(246810)
G.ph <- matrix(rnorm(B.ph * n.ph), nrow = B.ph, ncol = n.ph)

ph.process <- vector("list", p.ph)
names(ph.process) <- colnames(X.ph)
ph.results <- data.frame(
    Covariate = colnames(X.ph),
    Supremum = NA_real_,
    Critical_value_0.05 = NA_real_,
    P_value = NA_real_
)

for (cov.index in seq_len(p.ph)) {
    cat("\nPH diagnostic for", colnames(X.ph)[cov.index], "\n")

    W.ph <- numeric(length(time.grid.ph))
    W.sim.ph <- matrix(0, nrow = B.ph, ncol = length(time.grid.ph))

    X.base.ph <- X.ph[rep(seq_len(n.ph), each = length(Time.ph)), , drop = FALSE]
    X.cov.repeat <- rep(X.ph[, cov.index], each = length(Time.ph))
    Time.repeat.ph <- rep(Time.ph, times = n.ph)

    for (ii in seq_along(time.grid.ph)) {
        if (ii %% 10 == 0 || ii == 1 || ii == length(time.grid.ph))
            cat("time-grid point", ii, "of", length(time.grid.ph), "\n")

        X.extra.ph <- ifelse(Time.repeat.ph <= time.grid.ph[ii], X.cov.repeat, 0)
        X.dep.ph <- cbind(X.base.ph, X.extra.ph)

        res.ph <- get_W(
            beta.new.ph, X.dep.ph, X.ph, fit.ph$lambda,
            simpdat.ph, 0.001, Time.ph, 1
        )

        W.ph[ii] <- res.ph$W / sqrt(n.ph)

        sum.unit.ph <- as.vector(
            res.ph$Dpl[, p.ph + 1] -
            res.ph$Info[p.ph + 1, 1:p.ph, drop = FALSE] %*%
            solve(fit.ph$I1[1:p.ph, 1:p.ph, drop = FALSE]) %*%
            t(fit.ph$eff_score)
        )

        W.sim.ph[, ii] <- as.vector(G.ph %*% sum.unit.ph) / sqrt(n.ph)
    }

    sup.obs.ph <- max(abs(W.ph))
    sup.sim.ph <- apply(abs(W.sim.ph), 1, max)
    pvalue.ph <- mean(sup.sim.ph >= sup.obs.ph)
    critical.ph <- unname(quantile(sup.sim.ph, probs = 0.95))

    ph.results$Supremum[cov.index] <- sup.obs.ph
    ph.results$Critical_value_0.05[cov.index] <- critical.ph
    ph.results$P_value[cov.index] <- pvalue.ph

    ph.process[[cov.index]] <- list(
        time = time.grid.ph,
        W = W.ph,
        W_sim = W.sim.ph,
        sup_obs = sup.obs.ph,
        sup_sim = sup.sim.ph,
        critical_value_0.05 = critical.ph,
        pvalue = pvalue.ph
    )
}

cat("\nTrial98: Xu-Zeng-Lin interval-censored PH diagnostic\n")
print(ph.results)

write.csv(ph.results, "trial98_PH_diagnostic.csv", row.names = FALSE)

pdf("trial98_PH_diagnostic.pdf", width = 7, height = 5)
for (cov.index in seq_len(p.ph)) {
    tmp <- ph.process[[cov.index]]
    plot(tmp$time, tmp$W, type = "l", lwd = 2,
         xlab = "Time (days)", ylab = "Cumulative statistic",
         main = paste("PH diagnostic:", colnames(X.ph)[cov.index]))
    abline(h = 0, lty = 3)
    abline(h = c(-tmp$critical_value_0.05, tmp$critical_value_0.05), lty = 2)
}
dev.off()

save(ph.results, ph.process, fit.ph, Time.ph, X.ph,
     file = "trial98_PH_diagnostic.RData")

ph.check <- list(results = ph.results, process = ph.process, fit = fit.ph)
#######################################################################################

unlink(zeng.exe)

cat("\nTrial 98 chapter analysis completed. Results saved in ", getwd(), "\n")
