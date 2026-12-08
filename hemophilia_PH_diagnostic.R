library(ICsurv)

data(Hemophilia)

## Xu, Zeng, and Lin (2026) interval-censored Cox PH diagnostic
B.ph <- 10000
n.grid <- 51
set.seed(246810)

if (!requireNamespace("Rcpp", quietly = TRUE))
  stop("Package 'Rcpp' is required.")
if (!requireNamespace("RcppArmadillo", quietly = TRUE))
  stop("Package 'RcppArmadillo' is required.")

## Published implementation of Xu, Zeng, and Lin (2026)
helper.names <- c("xu_unireg_indep.cpp", "xu_profile_dep_fast.cpp")
helper.urls <- c(
  "https://raw.githubusercontent.com/yangjc-xu/check-cox-int/main/application-code/unireg_indep.cpp",
  "https://raw.githubusercontent.com/yangjc-xu/check-cox-int/main/application-code/profile_dep_fast.cpp"
)

for (k in seq_along(helper.names)) {
  if (!file.exists(helper.names[k]))
    download.file(helper.urls[k], helper.names[k], mode = "wb", quiet = TRUE)
}

Rcpp::sourceCpp(helper.names[1])
Rcpp::sourceCpp(helper.names[2])

## Convert the Hemophilia data to the (L,R] representation used by the diagnostic
n <- nrow(Hemophilia)
L <- Hemophilia$L
R <- Hemophilia$R
L[Hemophilia$d1 == 1] <- 0
R[Hemophilia$d3 == 1] <- Inf

X <- cbind(
  Low = Hemophilia$Low,
  Medium = Hemophilia$Medium,
  High = Hemophilia$High
)

simpdat <- data.frame(
  Subject_ID = seq_len(n),
  Left_Time = L,
  Right_Time = R,
  R_star = ifelse(is.infinite(R), L, R),
  new_ID = seq_len(n)
)
simpdat <- as.matrix(simpdat[order(simpdat$R_star, decreasing = TRUE), ])

Time <- unique(c(
  simpdat[simpdat[, 2] != 0, 2],
  simpdat[is.finite(simpdat[, 3]), 3]
))
Time <- sort(Time, decreasing = TRUE)

## Fit the interval-censored Cox model
fit.ph <- unireg_indep_EM(X, simpdat, 0.001, Time)

p <- ncol(X)
beta.new <- c(fit.ph$beta, 0)
time.grid <- seq(0, max(Time), length.out = n.grid)

## Use the same Gaussian multipliers over the full time grid
G <- matrix(rnorm(B.ph * n), nrow = B.ph, ncol = n)

ph.results <- data.frame(
  Covariate = colnames(X),
  Supremum = NA_real_,
  Critical_value_0.05 = NA_real_,
  P_value = NA_real_
)

X.base <- X[rep(seq_len(n), each = length(Time)), , drop = FALSE]
Time.repeat <- rep(Time, times = n)

for (j in seq_len(p)) {
  W <- numeric(length(time.grid))
  W.sim <- matrix(0, nrow = B.ph, ncol = length(time.grid))
  X.cov.repeat <- rep(X[, j], each = length(Time))

  for (i in seq_along(time.grid)) {
    X.extra <- ifelse(Time.repeat <= time.grid[i], X.cov.repeat, 0)
    X.dep <- cbind(X.base, X.extra)

    res <- get_W(
      beta.new, X.dep, X, fit.ph$lambda,
      simpdat, 0.001, Time, 1
    )

    W[i] <- res$W / sqrt(n)

    sum.unit <- as.vector(
      res$Dpl[, p + 1] -
        res$Info[p + 1, 1:p, drop = FALSE] %*%
        solve(fit.ph$I1[1:p, 1:p, drop = FALSE]) %*%
        t(fit.ph$eff_score)
    )

    W.sim[, i] <- as.vector(G %*% sum.unit) / sqrt(n)
  }

  sup.obs <- max(abs(W))
  sup.sim <- apply(abs(W.sim), 1, max)

  ph.results$Supremum[j] <- sup.obs
  ph.results$Critical_value_0.05[j] <- unname(quantile(sup.sim, 0.95))
  ph.results$P_value[j] <- mean(sup.sim >= sup.obs)
}

cat("\nHemophilia data: Xu-Zeng-Lin interval-censored PH diagnostic\n")
print(ph.results)

write.csv(ph.results, "hemophilia_PH_diagnostic.csv", row.names = FALSE)
