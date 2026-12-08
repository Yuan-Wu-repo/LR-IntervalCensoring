library(MASS)
library(pracma)
library(splines)
library(survival)
library(ICsurv)
library(PenIC)

source("functions.R")

n.variable <- 3

args <- commandArgs(trailingOnly = TRUE)
size <- as.numeric(args[1])
setting <- args[2]
chunk_id <- as.numeric(args[3])

if (!(size %in% c(50, 100, 200, 500))) {
  stop("size must be 50, 100, 200, or 500")
}
if (!(setting %in% c("type1", "power"))) {
  stop("setting must be type1 or power")
}
if (!(chunk_id %in% 1:4)) {
  stop("chunk_id must be 1, 2, 3, or 4")
}

set.seed(123456 + 100000 * size + 10000 * (setting == "power") + chunk_id)

qn.lu <- ceiling(size^(1/3)) - 2
order.lu <- 3
spline.ord <- order.lu + 1
n.spline <- floor(size^(1/3)) + 3
run <- 500
B.boot <- 100
lambda<- 1

etamatrix <- matrix(0,(n.variable+n.spline),run)
sematrix <- matrix(0, n.variable, run)
icsurvse <- matrix(0, n.variable, run)

cover.wald1 <- 0
cover.wald2 <- 0
cover.wald3 <- 0
cover.wald.whole <- 0

cover.icsurv1 <- 0
cover.icsurv2 <- 0
cover.icsurv3 <- 0
cover.icsurv.whole <- 0

n.um <- 0

cover.lr.boot1 <- 0
cover.lr.boot2 <- 0
cover.lr.boot3 <- 0
cover.lr.boot.whole <- 0
n.boot1 <- 0
n.boot2 <- 0
n.boot3 <- 0
n.boot.whole <- 0

cover.lu1 <- 0
cover.lu2 <- 0
cover.lu3 <- 0
cover.lu.whole <- 0
n.lu <- 0

cover.zeng1 <- 0
cover.zeng2 <- 0
cover.zeng3 <- 0
cover.zeng.whole <- 0
n.zeng <- 0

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
	
	if (setting == "type1")
		beta0 <- matrix(c(0, 0, 0), n.variable, 1)
	else
		beta0 <- matrix(c(-1.0, 0.5, 1.5), n.variable, 1)

	u<-runif(size, 0 ,1)

	# simulating proportional hazard survival data with exponential baseline survival function
	# \Lamda(t)=t^{1/2} S(t)=exp(-t^{1/2}exp(\beta z))
	t<-(log(u) * (-1 / lambda) * c(exp(-t(beta0) %*% z)))^2
	
	delta1 <- rep(0, size)		
	delta2 <- rep(0, size)
	delta3 <- rep(0, size)		  

	ctu <- rep(0, size)
	ctv <- rep(0 ,size)
	visit.u <- rep(0, size)
	visit.v <- rep(0, size)

	for (ind in 1 : size) {
		preuv <- rexp(2, 0.5)
		visit.u[ind] <- min(min(preuv), 5)
		visit.v[ind] <- min(max(preuv), 5)
		if (t[ind] < 5) {
			if (t[ind] <= min(preuv)) {
				delta1[ind] <- 1
				ctu[ind] <- min(min(preuv), 5)
				ctv[ind] <- ctu[ind] + 10^(-8)
			} else {
				if (t[ind] > min(preuv) & t[ind] <= max(preuv)) {
					delta2[ind] <- 1
					ctu[ind] <- max(preuv[preuv < t[ind]])
					ctv[ind] <- min(min(preuv[preuv >= t[ind]]), 5)
					if (ctv[ind] - ctu[ind] < 0.05) {
						if (ctv[ind] > 0.05)
							ctu[ind] <- ctv[ind] - 0.05
						else 
							ctv[ind] <- ctv[ind] + 0.05
					}					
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
	#### start sieve interval censoring method #############
	knotb <- get_knots(ctu, ctv, delta1, delta2, delta3)

	### bspline results for the proposed spline construction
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

	############################################################################
	############## unconstrained R function for finding minimum point ##########
	############################################################################		
	out <- optim(par = rep(0, (n.variable + n.spline)), fn = loglike, gr = gradient, method = "BFGS", control = list(reltol = 1e-20))
	eta.full <- out$par
	if (all(is.finite(out$par)) && is.finite(out$value))
		n.um <- n.um + 1
	etamatrix[,run_index]<-out$par
			
	###############################################################################################################
	#### variance based on theory from Huang et al. (2008) or Zhang et al. (2010)'s least square approach ##########
	hat_O <- observ.beta(out$par) - observ.beta.lambda(out$par) %*% ginv(observ.lambda(out$par)) %*% t(observ.beta.lambda(out$par))

	### to avoid diag(ginv(hat_O)) has negative components, when it is negative let it be 0
	diag.inv <- apply(rbind(diag(ginv(hat_O)), rep(0, n.variable)), 2, max)
	se<-sqrt(diag.inv / size)	
	sematrix[, run_index] <- se

	if ((etamatrix[(n.spline + 1), run_index] + qnorm(0.975, 0, 1) * sematrix[1, run_index] >= 0)&
		(etamatrix[(n.spline + 1), run_index] - qnorm(0.975, 0, 1) * sematrix[1, run_index] <= 0))
		cover.wald1 <- cover.wald1 + 1	

	if ((etamatrix[(n.spline + 2), run_index] + qnorm(0.975, 0, 1) * sematrix[2, run_index] >= 0)&
		(etamatrix[(n.spline + 2), run_index] - qnorm(0.975, 0, 1) * sematrix[2, run_index] <= 0))
		cover.wald2 <- cover.wald2 + 1	
		
	if ((etamatrix[(n.spline + 3), run_index] + qnorm(0.975, 0, 1) * sematrix[3, run_index] >= 0)&
		(etamatrix[(n.spline + 3), run_index] - qnorm(0.975, 0, 1) * sematrix[3, run_index] <= 0))
		cover.wald3 <- cover.wald3 + 1	
		
	## wald test for beta=0
	if(pchisq(q = t(etamatrix[(n.spline + 1) : (n.spline + 3), run_index]) %*% hat_O %*% 
				  etamatrix[(n.spline + 1) : (n.spline + 3), run_index] * size, df = 3, lower.tail = FALSE) > 0.05)
		cover.wald.whole <- cover.wald.whole + 1  	

	#### end for wald test based sieve interval censoring variance method 1 (Huang et al. 2008 or Zhang et al 2010) #############

	############## starting using ICsurv package for variance estimation ##################################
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

	Li.basis <- Li
	Ri.basis <- Ri
	Li.basis[d1 == 1] <- Ri[d1 == 1]
	Ri.basis[d3 == 1] <- Li[d3 == 1]

	isLi <- t(splineDesign(knots = knotb, x = Li.basis, ord = spline.ord, outer.ok = TRUE))
	isLi <- apply(isLi, 2, rev)
	isLi <- apply(isLi, 2, cumsum)
	isLi <- apply(isLi, 2, rev)
	isLi <- isLi[-1, , drop = FALSE]

	bLi <- t(isLi)
	bLi[bLi == 0] <- 10^(-10)

	isRi <- t(splineDesign(knots = knotb, x = Ri.basis, ord = spline.ord, outer.ok = TRUE))
	isRi <- apply(isRi, 2, rev)
	isRi <- apply(isRi, 2, cumsum)
	isRi <- apply(isRi, 2, rev)
	isRi <- isRi[-1, , drop = FALSE]

	bRi <- t(isRi)
	bRi[bRi == 0] <- 10^(-10)

	b1 <- etamatrix[(n.spline + 1) : (n.spline + n.variable), run_index]

	g1 <- exp(etamatrix[1 : n.spline, run_index])

	v <- fast.PH.Louis.ICsurv(b1, g1, bLi, bRi, d1, d2, d3, Xp)
	A <- v[1 : n.variable, 1 : n.variable]
	B <- v[1 : n.variable, (n.variable + 1) : (n.variable + n.spline)]
	C <- v[(n.variable + 1) : (n.variable + n.spline), 1 : n.variable]
	D <- v[(n.variable + 1) : (n.variable + n.spline), (n.variable + 1) : (n.variable + n.spline)]
	var.b = ginv(A - B %*% ginv(D) %*% C)

	### to avoid diag(fitnaive$var) has negative components, when it is negative let it be 0
	icsurvdiag <- apply(rbind(diag(var.b), rep(0, n.variable)), 2, max)
	icsurvse[, run_index] <- sqrt(icsurvdiag)

	if ((etamatrix[(n.spline + 1), run_index] + qnorm(0.975, 0, 1) * icsurvse[1, run_index] >= 0)&
		(etamatrix[(n.spline + 1), run_index] - qnorm(0.975, 0, 1) * icsurvse[1, run_index] <= 0))
		cover.icsurv1 <- cover.icsurv1 + 1	

	if ((etamatrix[(n.spline + 2), run_index] + qnorm(0.975, 0, 1) * icsurvse[2, run_index] >= 0)&
		(etamatrix[(n.spline + 2), run_index] - qnorm(0.975, 0, 1) * icsurvse[2, run_index] <= 0))
		cover.icsurv2 <- cover.icsurv2 + 1	
		
	if ((etamatrix[(n.spline + 3), run_index] + qnorm(0.975, 0, 1) * icsurvse[3, run_index] >= 0)&
		(etamatrix[(n.spline + 3), run_index] - qnorm(0.975, 0, 1) * icsurvse[3, run_index] <= 0))
		cover.icsurv3 <- cover.icsurv3 + 1	

	## wald test for beta=0
	if(pchisq(q = t(etamatrix[(n.spline + 1) : (n.spline + 3), run_index]) %*% (A - B %*% ginv(D) %*% C) %*% 
				  etamatrix[(n.spline + 1) : (n.spline + 3), run_index], df = 3, lower.tail = FALSE) > 0.05)
		cover.icsurv.whole <- cover.icsurv.whole + 1  	
	######### end for wald test approach with icsurv package variance #################################################


	######################### likelihood ratio approach for sieve estimation ###############################
	## save the observed data and matched spline construction for bootstrap calibration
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

	## loglikelihood for full model
	z <- oldz
	fixsubx <- matrix(0, 1, size)
	n.total <- n.spline + n.variable
	loglikefull <- loglike(eta.full)
	 
	index <- 1
  if (index != 0) {
	 z <- oldz[-index,]
	 fixsubx <- matrix(c(0*oldz[index,]), 1, size)
	 n.total <- n.spline + n.variable -1			 
  }	 

	out <- optim(par = rep(0, (n.variable + n.spline -1)), fn = loglike, gr = gradient, method = "BFGS", control = list(reltol = 1e-20))
	eta.part1 <- out$par

	## loglikelihood for model for test beta1
	loglikepart1 <- loglike(out$par)

	index <- 2
  if (index != 0) {
	 z <- oldz[-index,]
	 fixsubx <- matrix(c(0*oldz[index,]), 1, size)
	 n.total <- n.spline + n.variable -1			 
  }	 

	out <- optim(par = rep(0, (n.variable + n.spline -1)), fn = loglike, gr = gradient, method = "BFGS", control = list(reltol = 1e-20))
	eta.part2 <- out$par

	## loglikelihood for model for test beta2
	loglikepart2 <- loglike(out$par)

	index <- 3
  if (index != 0) {
	 z <- oldz[-index,]
	 fixsubx <- matrix(c(0*oldz[index,]), 1, size)
	 n.total <- n.spline + n.variable -1			 
  }	 

	out <- optim(par = rep(0, (n.variable + n.spline -1)), fn = loglike, gr = gradient, method = "BFGS", control = list(reltol = 1e-20))
	eta.part3 <- out$par

	## loglikelihood for model for test beta3
	loglikepart3 <- loglike(out$par)

	# loglikelihood for model all regression coefficients equal to 0
	fixsubx <- matrix(0, 1, 3) %*% oldz
	n.total <- n.spline		 
			
	out <- optim(par = rep(0, n.spline), fn = loglike, gr = gradient, method = "BFGS", control = list(reltol = 1e-20))
	eta.null <- out$par

	loglikenull <- loglike(out$par)

	######################### model-based bootstrap calibration of LRT #################################################
	lr.obs <- c(-2 * (loglikefull - loglikepart1),
		-2 * (loglikefull - loglikepart2),
		-2 * (loglikefull - loglikepart3),
		-2 * (loglikefull - loglikenull))

	## fit the bootstrap-generating null models over the full inspection-time support
	knotb.gen <- get_knots_bootstrap(visit.u, visit.v)
	ctu.gen <- ctu.obs
	ctv.gen <- ctv.obs
	ctv.gen[delta1.obs == 1] <- ctu.obs[delta1.obs == 1]
	ctu.gen[delta3.obs == 1] <- ctv.obs[delta3.obs == 1]

	bspu <- t(splineDesign(knots = knotb.gen, x = ctu.gen, ord = spline.ord, outer.ok = TRUE))
	pre.ispu <- apply(bspu, 2, rev)
	ispu <- apply(pre.ispu, 2, cumsum)
	ispu <- apply(ispu, 2, rev)
	ispu <- ispu[-1, , drop = FALSE]

	bspv <- t(splineDesign(knots = knotb.gen, x = ctv.gen, ord = spline.ord, outer.ok = TRUE))
	pre.ispv <- apply(bspv, 2, rev)
	ispv <- apply(pre.ispv, 2, cumsum)
	ispv <- apply(ispv, 2, rev)
	ispv <- ispv[-1, , drop = FALSE]

	delta1 <- delta1.obs
	delta2 <- delta2.obs
	delta3 <- delta3.obs
	number.ones1 <- matrix(1, 1, sum(delta1))
	number.ones2 <- matrix(1, 1, sum(delta2))
	number.ones3 <- matrix(1, 1, sum(delta3))

	z <- oldz[-1,]
	fixsubx <- matrix(c(0*oldz[1,]), 1, size)
	n.total <- n.spline + n.variable - 1
	out.gen1 <- optim(par = rep(0, n.spline + n.variable - 1), fn = loglike, gr = gradient,
		method = "BFGS", control = list(reltol = 1e-20))

	z <- oldz[-2,]
	fixsubx <- matrix(c(0*oldz[2,]), 1, size)
	n.total <- n.spline + n.variable - 1
	out.gen2 <- optim(par = rep(0, n.spline + n.variable - 1), fn = loglike, gr = gradient,
		method = "BFGS", control = list(reltol = 1e-20))

	z <- oldz[-3,]
	fixsubx <- matrix(c(0*oldz[3,]), 1, size)
	n.total <- n.spline + n.variable - 1
	out.gen3 <- optim(par = rep(0, n.spline + n.variable - 1), fn = loglike, gr = gradient,
		method = "BFGS", control = list(reltol = 1e-20))

	z <- oldz
	fixsubx <- matrix(0, 1, 3) %*% oldz
	n.total <- n.spline
	out.gen0 <- optim(par = rep(0, n.spline), fn = loglike, gr = gradient,
		method = "BFGS", control = list(reltol = 1e-20))

	alpha.null <- list(out.gen1$par[1:n.spline], out.gen2$par[1:n.spline],
		out.gen3$par[1:n.spline], out.gen0$par[1:n.spline])
	beta.null <- list(c(0, out.gen1$par[(n.spline + 1):(n.spline + 2)]),
		c(out.gen2$par[n.spline + 1], 0, out.gen2$par[n.spline + 2]),
		c(out.gen3$par[(n.spline + 1):(n.spline + 2)], 0),
		c(0, 0, 0))

	p.boot <- vector("list", 4)
	for (jj in 1:4)
		p.boot[[jj]] <- bootstrap.prob(visit.u, visit.v, alpha.null[[jj]], beta.null[[jj]],
			oldz, knotb.gen, spline.ord)

	pvalue.boot <- rep(NA_real_, 4)

	for (jj in 1:4) {
		lr.boot <- rep(NA_real_, B.boot)

		for (bb in 1:B.boot) {
			u.boot <- runif(size)
			delta1 <- as.numeric(u.boot <= p.boot[[jj]][,1])
			delta2 <- as.numeric(u.boot > p.boot[[jj]][,1] &
				u.boot <= p.boot[[jj]][,1] + p.boot[[jj]][,2])
			delta3 <- 1 - delta1 - delta2

			ctu <- rep(0, size)
			ctv <- rep(0, size)
			ctu[delta1 == 1] <- visit.u[delta1 == 1]
			ctv[delta1 == 1] <- ctu[delta1 == 1] + 10^(-8)
			ctu[delta2 == 1] <- visit.u[delta2 == 1]
			ctv[delta2 == 1] <- visit.v[delta2 == 1]
			ctv[delta3 == 1] <- visit.v[delta3 == 1]
			ctu[delta3 == 1] <- ctv[delta3 == 1] - 10^(-8)

			for (ind in which(delta2 == 1 & ctv - ctu < 0.05)) {
				if (ctv[ind] > 0.05)
					ctu[ind] <- ctv[ind] - 0.05
				else
					ctv[ind] <- ctv[ind] + 0.05
			}

			knotb <- get_knots(ctu, ctv, delta1, delta2, delta3)

			bspu <- t(splineDesign(knots = knotb, x = ctu, ord = spline.ord, outer.ok = TRUE))
			pre.ispu <- apply(bspu, 2, rev)
			ispu <- apply(pre.ispu, 2, cumsum)
			ispu <- apply(ispu, 2, rev)
			ispu <- ispu[-1, , drop = FALSE]

			bspv <- t(splineDesign(knots = knotb, x = ctv, ord = spline.ord, outer.ok = TRUE))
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
			out.boot.full <- try(optim(par = rep(0, n.variable + n.spline), fn = loglike, gr = gradient,
				method = "BFGS", control = list(reltol = 1e-20)), silent = TRUE)

			if (!inherits(out.boot.full, "try-error") && all(is.finite(out.boot.full$par))) {
				loglikefull.boot <- loglike(out.boot.full$par)

				if (jj <= 3) {
					z <- oldz[-jj,]
					fixsubx <- matrix(c(0*oldz[jj,]), 1, size)
					n.total <- n.spline + n.variable - 1
					out.boot.null <- try(optim(par = rep(0, n.spline + n.variable - 1), fn = loglike, gr = gradient,
						method = "BFGS", control = list(reltol = 1e-20)), silent = TRUE)
				} else {
					z <- oldz
					fixsubx <- matrix(0, 1, 3) %*% oldz
					n.total <- n.spline
					out.boot.null <- try(optim(par = rep(0, n.spline), fn = loglike, gr = gradient,
						method = "BFGS", control = list(reltol = 1e-20)), silent = TRUE)
				}

				if (!inherits(out.boot.null, "try-error") && all(is.finite(out.boot.null$par))) {
					loglikenull.boot <- loglike(out.boot.null$par)
					lr.boot[bb] <- -2 * (loglikefull.boot - loglikenull.boot)
				}
			}
		}

		lr.boot <- lr.boot[is.finite(lr.boot)]
		if (length(lr.boot) > 0)
			pvalue.boot[jj] <- sum(lr.boot >= lr.obs[jj])/length(lr.boot)
	}

	if (is.finite(pvalue.boot[1])) {
		n.boot1 <- n.boot1 + 1
		if (pvalue.boot[1] >= 0.05) cover.lr.boot1 <- cover.lr.boot1 + 1
	}
	if (is.finite(pvalue.boot[2])) {
		n.boot2 <- n.boot2 + 1
		if (pvalue.boot[2] >= 0.05) cover.lr.boot2 <- cover.lr.boot2 + 1
	}
	if (is.finite(pvalue.boot[3])) {
		n.boot3 <- n.boot3 + 1
		if (pvalue.boot[3] >= 0.05) cover.lr.boot3 <- cover.lr.boot3 + 1
	}
	if (is.finite(pvalue.boot[4])) {
		n.boot.whole <- n.boot.whole + 1
		if (pvalue.boot[4] >= 0.05) cover.lr.boot.whole <- cover.lr.boot.whole + 1
	}

	## restore the observed data before Lu and Zeng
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
	######### end for model-based bootstrap calibration of LRT ##########################################################

	######################### Lu et al. penalized Wald test ############################################################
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

	fit.lu <- try(PenIC::EM_fit(g0 = g0.lu, b0 = b0.lu, d1 = delta1, d2 = delta2, d3 = delta3,
		Li = L, Ri = R, Z = Z.lu, nsub = size, alpha = 0, qn = qn.lu, order = order.lu,
		t.seq = t.seq.lu, tol = 1e-5, itmax = 500, lamu = 1e5), silent = TRUE)

	if (!inherits(fit.lu, "try-error") && all(is.finite(c(fit.lu$b, fit.lu$se)))) {
		var.lu <- try(lu.var(fit.lu, delta1, delta2, delta3, L, R, Z.lu, qn.lu, order.lu), silent = TRUE)

		if (!inherits(var.lu, "try-error") && all(is.finite(var.lu))) {
			n.lu <- n.lu + 1

			if ((fit.lu$b[1] + qnorm(0.975, 0, 1) * fit.lu$se[1] >= 0)&
				(fit.lu$b[1] - qnorm(0.975, 0, 1) * fit.lu$se[1] <= 0))
				cover.lu1 <- cover.lu1 + 1

			if ((fit.lu$b[2] + qnorm(0.975, 0, 1) * fit.lu$se[2] >= 0)&
				(fit.lu$b[2] - qnorm(0.975, 0, 1) * fit.lu$se[2] <= 0))
				cover.lu2 <- cover.lu2 + 1

			if ((fit.lu$b[3] + qnorm(0.975, 0, 1) * fit.lu$se[3] >= 0)&
				(fit.lu$b[3] - qnorm(0.975, 0, 1) * fit.lu$se[3] <= 0))
				cover.lu3 <- cover.lu3 + 1

			if(pchisq(q = t(fit.lu$b) %*% ginv(var.lu) %*% fit.lu$b, df = 3, lower.tail = FALSE) > 0.05)
				cover.lu.whole <- cover.lu.whole + 1
		}
	}
	######### end for Lu et al. penalized Wald test ####################################################################

	######################### Zeng et al. Wald test ####################################################################
	fit.zeng <- fit_zeng(L, R, z1, z2, z3, zeng.exe)

	if (all(is.finite(fit.zeng$b)) && all(is.finite(fit.zeng$var)) && all(diag(fit.zeng$var) > 0)) {
		zengse <- sqrt(diag(fit.zeng$var))
		n.zeng <- n.zeng + 1

		if ((fit.zeng$b[1] + qnorm(0.975, 0, 1) * zengse[1] >= 0)&
			(fit.zeng$b[1] - qnorm(0.975, 0, 1) * zengse[1] <= 0))
			cover.zeng1 <- cover.zeng1 + 1

		if ((fit.zeng$b[2] + qnorm(0.975, 0, 1) * zengse[2] >= 0)&
			(fit.zeng$b[2] - qnorm(0.975, 0, 1) * zengse[2] <= 0))
			cover.zeng2 <- cover.zeng2 + 1

		if ((fit.zeng$b[3] + qnorm(0.975, 0, 1) * zengse[3] >= 0)&
			(fit.zeng$b[3] - qnorm(0.975, 0, 1) * zengse[3] <= 0))
			cover.zeng3 <- cover.zeng3 + 1

		if(pchisq(q = t(fit.zeng$b) %*% ginv(fit.zeng$var) %*% fit.zeng$b, df = 3, lower.tail = FALSE) > 0.05)
			cover.zeng.whole <- cover.zeng.whole + 1
	}
	######### end for Zeng et al. Wald test ############################################################################
			
}

eta.mean<-c(rowMeans(exp(etamatrix[1:n.spline,])),rowMeans(etamatrix[(n.spline+1):(n.spline+n.variable),]))
eta.mean

se.mean <- rowMeans(sematrix)
se.mean

se.ICsurv.mean <- rowMeans(icsurvse)
se.ICsurv.mean

c(sd(etamatrix[(n.spline + 1),]),
  sd(etamatrix[(n.spline + 2),]),
  sd(etamatrix[(n.spline + 3),]))
  
result <- rbind(
	LRT = c((n.boot1 - cover.lr.boot1)/n.boot1, (n.boot2 - cover.lr.boot2)/n.boot2,
		(n.boot3 - cover.lr.boot3)/n.boot3, (n.boot.whole - cover.lr.boot.whole)/n.boot.whole),
	"UM Wald" = c((run - cover.wald1)/run, (run - cover.wald2)/run, (run - cover.wald3)/run, (run - cover.wald.whole)/run),
	ICsurv = c((run - cover.icsurv1)/run, (run - cover.icsurv2)/run, (run - cover.icsurv3)/run, (run - cover.icsurv.whole)/run),
	Lu = c((n.lu - cover.lu1)/n.lu, (n.lu - cover.lu2)/n.lu, (n.lu - cover.lu3)/n.lu, (n.lu - cover.lu.whole)/n.lu),
	Zeng = c((n.zeng - cover.zeng1)/n.zeng, (n.zeng - cover.zeng2)/n.zeng, (n.zeng - cover.zeng3)/n.zeng, (n.zeng - cover.zeng.whole)/n.zeng)
)
colnames(result) <- c("beta1", "beta2", "beta3", "global")

if (setting == "type1") {
	cat("\nType I error rates:\n")
} else {
	cat("\nPower:\n")
}  

print(result)

cat("\nSuccessful fits:\n")
cat("UM:", n.um, "/", run, "\n")
cat("LRT:", n.boot1, n.boot2, n.boot3, n.boot.whole, "/", run, "\n")
cat("Lu:", n.lu, "/", run, "\n")
cat("Zeng:", n.zeng, "/", run, "\n")

## save chunk-level results, including rejection counts and successful-fit denominators
reject.counts <- rbind(
	LRT = c(n.boot1 - cover.lr.boot1, n.boot2 - cover.lr.boot2,
		n.boot3 - cover.lr.boot3, n.boot.whole - cover.lr.boot.whole),
	"UM Wald" = c(run - cover.wald1, run - cover.wald2, run - cover.wald3, run - cover.wald.whole),
	ICsurv = c(run - cover.icsurv1, run - cover.icsurv2, run - cover.icsurv3, run - cover.icsurv.whole),
	Lu = c(n.lu - cover.lu1, n.lu - cover.lu2, n.lu - cover.lu3, n.lu - cover.lu.whole),
	Zeng = c(n.zeng - cover.zeng1, n.zeng - cover.zeng2, n.zeng - cover.zeng3, n.zeng - cover.zeng.whole)
)

denominators <- rbind(
	LRT = c(n.boot1, n.boot2, n.boot3, n.boot.whole),
	"UM Wald" = rep(run, 4),
	ICsurv = rep(run, 4),
	Lu = rep(n.lu, 4),
	Zeng = rep(n.zeng, 4)
)

result.save <- data.frame(
	method = rownames(result),
	beta1 = result[, "beta1"], beta2 = result[, "beta2"], beta3 = result[, "beta3"], global = result[, "global"],
	reject_beta1 = reject.counts[, 1], reject_beta2 = reject.counts[, 2],
	reject_beta3 = reject.counts[, 3], reject_global = reject.counts[, 4],
	n_beta1 = denominators[, 1], n_beta2 = denominators[, 2],
	n_beta3 = denominators[, 3], n_global = denominators[, 4],
	row.names = NULL
)

output.file <- paste0("bootstrap_", setting, "_n", size, "_chunk", chunk_id, ".csv")
write.csv(result.save, output.file, row.names = FALSE)
cat("\nSaved:", output.file, "\n")

