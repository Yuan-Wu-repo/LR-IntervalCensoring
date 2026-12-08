library(MASS)
library(pracma)
library(splines)
library(survival)
library(ICsurv)
library(PenIC)

source("functions.R")

set.seed(123456)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript simulation_estimation.R <sample_size>")
}

size <- as.integer(args[1])
if (is.na(size) || !(size %in% c(50, 100, 200, 500))) {
  stop("sample_size must be one of 50, 100, 200, or 500")
}

n.variable <- 3
order.lu <- 3
spline.ord <- order.lu + 1

### final proposed-method spline dimension used in the submitted construction
n.spline <- floor(size^(1/3)) + 3

### Lu et al. spline dimension used by PenIC
qn.lu <- ceiling(size^(1/3)) - 2

run <- 1000
lambda <- 1

### maximum elapsed time allowed for a single Wang/ICsurv fit
ICsurv.timeout.seconds <- 120

### run ICsurv with an elapsed-time limit; the limit is always reset on exit
ICsurv.EM.timeout <- function(...) {
  setTimeLimit(elapsed = ICsurv.timeout.seconds, transient = TRUE)
  on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
  ICsurv.EM(...)
}

etamatrix <- matrix(NA_real_,(n.variable),run)
ICsurvmatrix <- matrix(NA_real_,(n.variable),run)
Lumatrix <- matrix(NA_real_,(n.variable),run)
Zengmatrix <- matrix(NA_real_,(n.variable),run)

### common grid for Figure 1
t.seq <- seq(0.1, 4.7, 0.1)
survmatrix.um <- matrix(NA_real_, length(t.seq), run)
survmatrix.ICsurv <- matrix(NA_real_, length(t.seq), run)
survmatrix.lu <- matrix(NA_real_, length(t.seq), run)
survmatrix.zeng <- matrix(NA_real_, length(t.seq), run)

sumpt1 <- 0
sumpt2 <- 0
sumpt3 <- 0
sumpt4 <- 0

fail.um <- 0
fail.ICsurv <- 0
timeout.ICsurv <- 0
fail.lu <- 0
fail.zeng <- 0

sumdelta1 <- 0
sumdelta2 <- 0
sumdelta3 <- 0

### Zeng software
zeng.exe <- tempfile("unireg_")
file.copy("unireg", zeng.exe, overwrite = TRUE)
Sys.chmod(zeng.exe, mode = "0755")

for (run_index in 1 : run)	{
  
  cat("\n", "\n", "\n", "run_index=",run_index) 
  
  
  z1<-runif(size, 0, 1)		  
  z2<-rnorm(size, 0, 1)
  z3<-rbinom(size,1,0.5)
  z<-rbind(z1,z2,z3)
  
  beta0<-matrix(c(-1, 0.5, 1.5), n.variable, 1)
  
  u<-runif(size, 0 ,1)
  
  # simulating proportional hazard survival data with exponential baseline survival function
  # \Lamda(t)=t^{1/2} S(t|z)=exp(-t^{1/2}exp(\beta z))
  t<-(log(u) * (-1 / lambda) * c(exp(-t(beta0) %*% z)))^2
  
  delta1 <- rep(0, size)		
  delta2 <- rep(0, size)
  delta3 <- rep(0, size)		  
  
  ctu <- rep(0, size)
  ctv <- rep(0 ,size)
  
  for (ind in 1 : size) {
    
    preuv <- rexp(2, 0.5)
    if (t[ind] <= 5) {
      if (t[ind] <= min(preuv)) {
        delta1[ind] <- 1
        ctu[ind] <- min(min(preuv), 5)
        ctv[ind] <- ctu[ind] + 10^(-8)
      } else {
        if (t[ind] > min(preuv) & t[ind] <= max(preuv)) {
          delta2[ind] <- 1
          ctu[ind] <- max(preuv[preuv < t[ind]])
          ctv[ind] <- min(min(preuv[preuv >= t[ind]]), 5)
        } else {										
          if (t[ind] > max(preuv)) {
            delta3[ind] <- 1
            ctv[ind] <- max(preuv)
            ctu[ind] <- ctv[ind] - 10^(-8)
          }
        }			
      }	
    } else {
      delta3[ind] <- 1
      ctv[ind] <- min(max(preuv), 5)
      ctu[ind] <- ctv[ind] - 10^(-8)
    }	
    
  }	
  
  sumdelta1 <- sumdelta1 + sum(delta1)
  sumdelta2 <- sumdelta2 + sum(delta2)
  sumdelta3 <- sumdelta3 + sum(delta3)

  t0 <- proc.time() 

  ####################### start the proposed unconstrained maximization method ####################
  ### final knot sequence for the proposed method
  knotb <- get_knots(ctu, ctv, delta1, delta2, delta3)
  
  ### bspline results		 
  bspu <- t(splineDesign(knots = knotb, x = ctu, ord = spline.ord, outer.ok = TRUE))
  ### from bspline to ispline  
  pre.ispu <- apply(bspu, 2, rev)
  
  ispu <- apply(pre.ispu, 2, cumsum)
  ispu <- apply(ispu, 2, rev)
  ispu <- ispu[-1, , drop = FALSE]
  
  ### bspline results
  bspv <- t(splineDesign(knots = knotb, x = ctv, ord = spline.ord, outer.ok = TRUE))
  ### from bspline to ispline  
  pre.ispv <- apply(bspv, 2, rev)
  
  ispv <- apply(pre.ispv, 2, cumsum)
  ispv <- apply(ispv, 2, rev)
  ispv <- ispv[-1, , drop = FALSE]
  
  ## create vecters of 1s with length of the numbers of left, interval and right censored###
  number.ones1 <- matrix(1, 1, sum(delta1))
  number.ones2 <- matrix(1, 1, sum(delta2))
  number.ones3 <- matrix(1, 1, sum(delta3))
  
  oldz <- z	  
  index <- 0			
  if (index == 0) {
    z <- oldz
    fixsubx <- matrix(0, 1, size)
    n.total <- n.spline + n.variable		 
  }	 
  
  ############## unconstrained R function for finding minimum point ##########
  out <- try(optim(par = rep(0, (n.variable + n.spline)), fn = loglike, gr = gradient,
                   method = "BFGS", control = list(reltol = 1e-20)), silent = TRUE)
  
  #processing time for the proposed unconstrained optimization 
  pt1 <- proc.time() - t0
  
  if (!inherits(out, "try-error") && all(is.finite(out$par)) && is.finite(out$value)) {
    etamatrix[,run_index] <- out$par[(n.spline+1):(n.spline+n.variable)]

    ### baseline survival estimation for Figure 1
    valid <- which(t.seq >= min(knotb) & t.seq <= max(knotb))
    if (length(valid) > 0) {
      bsp <- t(splineDesign(knots = knotb, x = t.seq[valid],
                            ord = spline.ord, outer.ok = TRUE))
      pre.isp <- apply(bsp, 2, rev)
      isp <- apply(pre.isp, 2, cumsum)
      isp <- apply(isp, 2, rev)
      isp <- isp[-1, , drop = FALSE]

      ### final I-spline construction drops the first cumulative component
      hazest <- c(matrix(exp(out$par[1:n.spline]), 1, n.spline) %*% isp)
      survmatrix.um[valid,run_index] <- exp(-hazest)
    }

    sumpt1 <- sumpt1 + pt1
  } else {
    fail.um <- fail.um + 1
  }
  #############################################################################
  
  #############################################################################
  ######### estimation using ICsurv package (Wang et al.) ####################
  t0 <- proc.time()
  
  d1<-rep(0, size)
  d2<-rep(0, size)
  d3<-rep(0, size)
  d1[delta1 == 1] <- 1
  d2[delta2 == 1] <- 1
  d3[delta3 == 1] <- 1
  
  Li <- rep(0, size)
  Ri <- rep(0, size)
  Li[delta1 == 1] <- 0
  Li[delta2 == 1] <- ctu[delta2 == 1]
  Li[delta3 == 1] <- ctv[delta3 == 1]
  Ri[delta1 == 1] <- ctu[delta1 == 1]
  Ri[delta2 == 1] <- ctv[delta2 == 1]
  Ri[delta3 == 1] <- 0
  
  Xp <- t(z)	
  
  fitsemi <- try(ICsurv.EM.timeout(d1, d2, d3, Li, Ri, Xp,
                                   n.int = n.spline-3, order = spline.ord-1,
                                   g0 = rep(1,n.spline), b0 = rep(0,n.variable),
                                   t.seq = t.seq, tol = 0.001), silent = TRUE)
  
  # processing time for the ICsurv EM algorithm 
  pt2 <- proc.time() - t0
  
  if (!inherits(fitsemi, "try-error") && all(is.finite(fitsemi$b))) {
    ICsurvmatrix[,run_index] <- fitsemi$b		
    if (!is.null(fitsemi$hz) && length(fitsemi$hz) == length(t.seq) &&
        all(is.finite(fitsemi$hz))) {
      survmatrix.ICsurv[,run_index] <- exp(-c(fitsemi$hz))
    }
    sumpt2 <- sumpt2 + pt2
  } else {
    fail.ICsurv <- fail.ICsurv + 1
    if (inherits(fitsemi, "try-error") &&
        grepl("time limit|elapsed", as.character(fitsemi), ignore.case = TRUE)) {
      timeout.ICsurv <- timeout.ICsurv + 1
      cat("\nICsurv timeout at run_index =", run_index,
          "after", ICsurv.timeout.seconds, "seconds\n")
    }
  }
  #############################################################################
  
  #############################################################################
  ######################### Lu et al. #########################################
  t0 <- proc.time()
  
  L <- rep(NA_real_, size)
  R <- rep(NA_real_, size)
  L[delta1 == 1] <- 0
  R[delta1 == 1] <- ctu[delta1 == 1]
  L[delta2 == 1] <- ctu[delta2 == 1]
  R[delta2 == 1] <- ctv[delta2 == 1]
  L[delta3 == 1] <- ctv[delta3 == 1]
  R[delta3 == 1] <- Inf
  
  Z.lu <- cbind(z1, z2, z3)
  b0.lu <- rep(0, n.variable)
  g0.lu <- sort(runif(n.spline, -1, 1))
  t.seq.lu <- seq(0.01, 5, length.out = 100)
  
  fit.lu <- try(PenIC::EM_fit(g0 = g0.lu, b0 = b0.lu,
                              d1 = delta1, d2 = delta2, d3 = delta3,
                              Li = L, Ri = R, Z = Z.lu, nsub = size,
                              alpha = 0, qn = qn.lu, order = order.lu,
                              t.seq = t.seq.lu, tol = 1e-5, itmax = 500,
                              lamu = 1e5), silent = TRUE)
  
  # processing time for Lu et al.
  pt3 <- proc.time() - t0
  
  if (!inherits(fit.lu, "try-error") && all(is.finite(fit.lu$b))) {
    Lumatrix[,run_index] <- fit.lu$b

    ### baseline survival estimation for Figure 1
    ### Lu is reconstructed using PenIC's own knot sequence, not UM's knots
    if (!is.null(fit.lu$g) && length(fit.lu$g) == n.spline &&
        all(is.finite(fit.lu$g))) {
      knotb.lu <- get_knots_alternative(ctu, ctv, delta1, delta2, delta3)
      valid.lu <- which(t.seq >= min(knotb.lu) & t.seq <= max(knotb.lu))
      if (length(valid.lu) > 0) {
        bsp.lu <- t(splineDesign(knots = knotb.lu, x = t.seq[valid.lu],
                                 ord = spline.ord, outer.ok = TRUE))
        loghaz.lu <- c(matrix(fit.lu$g, 1, n.spline) %*% bsp.lu)
        hazest.lu <- exp(loghaz.lu)
        survmatrix.lu[valid.lu,run_index] <- exp(-hazest.lu)
      }
    }

    sumpt3 <- sumpt3 + pt3
  } else {
    fail.lu <- fail.lu + 1
  }
  #############################################################################
  
  #############################################################################
  ######################### Zeng et al. #######################################
  t0 <- proc.time()
  
  fit.zeng <- try(fit_zeng(L, R, z1, z2, z3, zeng.exe), silent = TRUE)
  
  # processing time for Zeng et al.
  pt4 <- proc.time() - t0
  
  if (!inherits(fit.zeng, "try-error") && all(is.finite(fit.zeng$b))) {
    Zengmatrix[,run_index] <- fit.zeng$b

    ### baseline survival estimation for Figure 1
    ### unireg reports the cumulative baseline hazard in its Time/Estimate table
    if (!is.null(fit.zeng$base) && nrow(fit.zeng$base) > 0 &&
        all(is.finite(fit.zeng$base$time)) && all(is.finite(fit.zeng$base$cumhaz))) {
      ind.zeng <- findInterval(t.seq, fit.zeng$base$time)
      haz.zeng <- rep(0, length(t.seq))
      positive.zeng <- which(ind.zeng > 0)
      if (length(positive.zeng) > 0)
        haz.zeng[positive.zeng] <- fit.zeng$base$cumhaz[ind.zeng[positive.zeng]]
      survmatrix.zeng[,run_index] <- exp(-haz.zeng)
    }

    sumpt4 <- sumpt4 + pt4
  } else {
    fail.zeng <- fail.zeng + 1
  }
  #############################################################################
}

###################################################################################################
############################### results ###########################################################

etamean <- rowMeans(etamatrix, na.rm = TRUE)
ICmean <- rowMeans(ICsurvmatrix, na.rm = TRUE)
Lumean <- rowMeans(Lumatrix, na.rm = TRUE)
Zengmean <- rowMeans(Zengmatrix, na.rm = TRUE)

bias <- rbind(
  UM = etamean - c(beta0),
  EM = ICmean - c(beta0),
  Lu = Lumean - c(beta0),
  Zeng = Zengmean - c(beta0)
)
colnames(bias) <- c("beta1", "beta2", "beta3")

SD <- rbind(
  UM = apply(etamatrix, 1, sd, na.rm = TRUE),
  EM = apply(ICsurvmatrix, 1, sd, na.rm = TRUE),
  Lu = apply(Lumatrix, 1, sd, na.rm = TRUE),
  Zeng = apply(Zengmatrix, 1, sd, na.rm = TRUE)
)
colnames(SD) <- c("beta1", "beta2", "beta3")

MSE <- rbind(
  UM = rowMeans((etamatrix - c(beta0))^2, na.rm = TRUE),
  EM = rowMeans((ICsurvmatrix - c(beta0))^2, na.rm = TRUE),
  Lu = rowMeans((Lumatrix - c(beta0))^2, na.rm = TRUE),
  Zeng = rowMeans((Zengmatrix - c(beta0))^2, na.rm = TRUE)
)
colnames(MSE) <- c("beta1", "beta2", "beta3")

time <- c(
  UM = sumpt1["elapsed"]/(run-fail.um),
  EM = sumpt2["elapsed"]/(run-fail.ICsurv),
  Lu = sumpt3["elapsed"]/(run-fail.lu),
  Zeng = sumpt4["elapsed"]/(run-fail.zeng)
)

failure.rate <- c(
  UM = fail.um/run,
  EM = fail.ICsurv/run,
  Lu = fail.lu/run,
  Zeng = fail.zeng/run
)

censoring.rate <- c(
  Left = sumdelta1/(run*size),
  Interval = sumdelta2/(run*size),
  Right = sumdelta3/(run*size)
)

cat("\n\nSample size:", size, "\n")
cat("\nBias:\n")
print(bias)

cat("\nSD:\n")
print(SD)

cat("\nMSE:\n")
print(MSE)

cat("\nAverage computing time among successful fits (seconds):\n")
print(time)

cat("\nFailure rates:\n")
print(failure.rate)

cat("\nICsurv timeout count:", timeout.ICsurv, "of", run, "\n")
cat("ICsurv timeout rate:", timeout.ICsurv/run, "\n")

cat("\nCensoring rates:\n")
print(censoring.rate)

###################################################################################################
############################### Figure 1: baseline survival #######################################

surv.true <- exp(-t.seq^(1/2))
meansurv.um <- rowMeans(survmatrix.um, na.rm = TRUE)
meansurv.ICsurv <- rowMeans(survmatrix.ICsurv, na.rm = TRUE)
meansurv.lu <- rowMeans(survmatrix.lu, na.rm = TRUE)
meansurv.zeng <- rowMeans(survmatrix.zeng, na.rm = TRUE)

### common grid points with estimates available from all four methods
common.figure <- is.finite(meansurv.um) & is.finite(meansurv.ICsurv) &
                 is.finite(meansurv.lu) & is.finite(meansurv.zeng)

ISE.mean <- c(
  UM = trapz(t.seq[common.figure],
             (meansurv.um[common.figure] - surv.true[common.figure])^2),
  ICsurv = trapz(t.seq[common.figure],
                 (meansurv.ICsurv[common.figure] - surv.true[common.figure])^2),
  Lu = trapz(t.seq[common.figure],
             (meansurv.lu[common.figure] - surv.true[common.figure])^2),
  Zeng = trapz(t.seq[common.figure],
               (meansurv.zeng[common.figure] - surv.true[common.figure])^2)
)

cat("\nIntegrated squared error of the mean baseline survival curve:\n")
print(ISE.mean)

pdf(paste0("Figure1_survival_n", size, ".pdf"), width = 6, height = 5)
plot(c(-0.2, 5), c(-0.05, 1.05), type = "n", xlab = " ", ylab = " ")
lines(t.seq, surv.true, lty = 1, col = "black", lwd = 2)
lines(t.seq, meansurv.um, lty = 2, col = "red", lwd = 2)
lines(t.seq, meansurv.ICsurv, lty = 4, col = "darkgreen", lwd = 2)
lines(t.seq, meansurv.lu, lty = 3, col = "blue", lwd = 2)
lines(t.seq, meansurv.zeng, lty = 5, col = "purple", lwd = 2)
legend("topright", c("True", "UM", "ICsurv EM", "Lu", "Zeng"),
       lty = c(1, 2, 4, 3, 5),
       col = c("black", "red", "darkgreen", "blue", "purple"),
       lwd = 2, bty = "n")
dev.off()


###################################################################################################
############################### save final estimation outputs #####################################

### Table 1 row block for this sample size
### Baseline survival ISE is available for all four methods.
Table1.size <- data.frame(
  SampleSize = rep(size, 4),
  Method = c("UM", "ICsurv EM", "Lu", "Zeng"),
  Bias_beta1 = c(bias["UM","beta1"], bias["EM","beta1"], bias["Lu","beta1"], bias["Zeng","beta1"]),
  Bias_beta2 = c(bias["UM","beta2"], bias["EM","beta2"], bias["Lu","beta2"], bias["Zeng","beta2"]),
  Bias_beta3 = c(bias["UM","beta3"], bias["EM","beta3"], bias["Lu","beta3"], bias["Zeng","beta3"]),
  SD_beta1 = c(SD["UM","beta1"], SD["EM","beta1"], SD["Lu","beta1"], SD["Zeng","beta1"]),
  SD_beta2 = c(SD["UM","beta2"], SD["EM","beta2"], SD["Lu","beta2"], SD["Zeng","beta2"]),
  SD_beta3 = c(SD["UM","beta3"], SD["EM","beta3"], SD["Lu","beta3"], SD["Zeng","beta3"]),
  MSE_beta1 = c(MSE["UM","beta1"], MSE["EM","beta1"], MSE["Lu","beta1"], MSE["Zeng","beta1"]),
  MSE_beta2 = c(MSE["UM","beta2"], MSE["EM","beta2"], MSE["Lu","beta2"], MSE["Zeng","beta2"]),
  MSE_beta3 = c(MSE["UM","beta3"], MSE["EM","beta3"], MSE["Lu","beta3"], MSE["Zeng","beta3"]),
  Time_seconds = as.numeric(time),
  FailureRate = as.numeric(failure.rate),
  BaselineSurvival_ISE = c(ISE.mean["UM"], ISE.mean["ICsurv"], ISE.mean["Lu"], ISE.mean["Zeng"])
)

write.csv(
  Table1.size,
  file = paste0("Table1_n", size, ".csv"),
  row.names = FALSE
)

### Save ICsurv timeout information separately for diagnosis
ICsurv.timeout.output <- data.frame(
  SampleSize = size,
  TimeoutSeconds = ICsurv.timeout.seconds,
  TimeoutCount = timeout.ICsurv,
  TimeoutRate = timeout.ICsurv/run
)

write.csv(
  ICsurv.timeout.output,
  file = paste0("ICsurv_timeout_n", size, ".csv"),
  row.names = FALSE
)

### Save censoring rates separately because they are common to all methods
censoring.output <- data.frame(
  SampleSize = size,
  Left = unname(censoring.rate["Left"]),
  Interval = unname(censoring.rate["Interval"]),
  Right = unname(censoring.rate["Right"])
)

write.csv(
  censoring.output,
  file = paste0("Censoring_n", size, ".csv"),
  row.names = FALSE
)

### Save mean curves; these four files will later be combined into the final 4-panel ggplot
Figure1.curves <- data.frame(
  SampleSize = size,
  Time = t.seq,
  True = surv.true,
  UM = meansurv.um,
  ICsurv = meansurv.ICsurv,
  Lu = meansurv.lu,
  Zeng = meansurv.zeng
)

write.csv(
  Figure1.curves,
  file = paste0("Figure1_curves_n", size, ".csv"),
  row.names = FALSE
)

cat("\nSaved:\n")
cat(paste0("  Table1_n", size, ".csv\n"))
cat(paste0("  ICsurv_timeout_n", size, ".csv\n"))
cat(paste0("  Censoring_n", size, ".csv\n"))
cat(paste0("  Figure1_curves_n", size, ".csv\n"))
cat(paste0("  Figure1_survival_n", size, ".pdf\n"))
