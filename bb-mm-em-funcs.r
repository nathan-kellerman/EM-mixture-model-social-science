## contains functions required to run the EM algorithm and recover...
## ...Beta-binomial mixture model parameters.

library(VGAM)

## helper function for EM if nu is not learned

nu.to.matrix <- function(nu, K, Q){
  if (length(nu) == 1){
  return(matrix(nu, nrow = K, ncol = Q))
  }
  if (is.matrix(nu) && all(dim(nu) == c(K, Q))) {
    return(nu)
  }
  stop("nu must be either a scalar or a KxQ matrix")
}

## finds mean parameter for beta binomial distribution
beta.binom.p.finder.newton <- function(gamma, x, n, nu, p_init,
                                  maxits = 50, tol = 1e-8, eps = 1e-6) {
  # gamma:= M x K responsibilities
  # x,n:=  M x Q counts/trials
  # rho:=  scalar over-dispersion in [0,1)  (fixed across k,q)
  #### function returns K x Q matrix of updated p's

  M <- nrow(x)
  K <- ncol(gamma)
  Q <- ncol(x)

  nu.mat <- nu.to.matrix(nu, K, Q)

  ## make sure p is valid
  p <- pmin(pmax(p_init, eps), 1 - eps)

  for (it in 1:maxits) {
    ## one Newton step for each K,Q
    p_old <- p
    for (k in 1:K) {
      gw <- gamma[, k] ## gamma for towns, by cluster
      if (sum(gw) < 1e-8) next

      for (q in 1:Q) {
        xi <- x[, q] ## x_i from NK derivation sheet
        ni <- n[, q] ## n_i from NK derivation sheet
        pq <- min(max(p[k, q], eps), 1 - eps) ## mu_k from NK derivation sheet
        nu.kq <- nu.mat[k,q]

        a1 <- xi + (nu.kq * pq) ## a_{1i} from NK derivation sheet
        b1 <- ni - xi + (nu.kq * (1 - pq)) ## b_{1i} from NK derivation sheet
        a0 <- nu.kq * pq
        b0 <- nu.kq * (1 - pq)

        ## derivatives, as calculated
        first.derivative <- nu.kq * sum(gw * ((digamma(a1) - digamma(b1) - digamma(a0) + digamma(b0))), na.rm = TRUE)
        second.derivative <- nu.kq^2 * sum(gw * ((trigamma(a1) + trigamma(b1) - trigamma(a0) - trigamma(b0))), na.rm = TRUE)

        ## skip the iteration if div by 0, or if infinite second derivative
        if (!is.finite(first.derivative) || !is.finite(second.derivative) || second.derivative == 0) next
        step <- first.derivative  / second.derivative ## newton step (f prime / f double prime)
        step <- max(min(step, 0.25), -0.25) ## make step more stable
        if (!is.finite(step)) next
        pq_new <- pq - step
        if (!is.finite(pq_new)) next
        p[k, q] <- min(max(pq_new, eps), 1 - eps)
      }
    }
    ## when to break out of loop?
    delta <- max(abs(p - p_old), na.rm = TRUE)
    scale <- 1 + max(abs(p_old), na.rm = TRUE)

    if (!is.finite(delta) || !is.finite(scale)) break
    if (delta < tol * scale) break
  }
  return(p) ## updated ps
}

## finds dispersion parameter for beta binomial distribution
beta.binom.nu.finder.newton <- function(gamma, x, n, p, nu_init,
                                  maxits = 50, tol = 1e-8, eps = 1e-6,
                                  nu.min = 1e-4, nu.max = 1e6){
  # gamma := M x K responsibilities
  # x,n   := M x Q counts/trials
  # p     := K x Q means
  # nu_init := scalar OR K x Q starting values
  #### function returns K x Q matrix of updated nu's

  M <- nrow(x)
  K <- ncol(gamma)
  Q <- ncol(x)

  nu <- pmin(pmax(nu.to.matrix(nu_init, K, Q), nu.min), nu.max)
  p <- pmin(pmax(p, eps), 1 - eps)

  for (it in 1:maxits) {
    nu_old <- nu

    for (k in 1:K) {
      gw <- gamma[, k]

      for (q in 1:Q) {
        xi <- x[, q]
        ni <- n[, q]
        pq <- p[k, q]
        nu.kq <- min(max(nu[k, q], nu.min), nu.max)

        a1 <- xi + pq * nu.kq
        b1 <- ni - xi + (1 - pq) * nu.kq
        a0 <- pq * nu.kq
        b0 <- (1 - pq) * nu.kq

        ## first derivative wrt nu_{kq}
        first.derivative <- sum(
          gw * (
            pq * digamma(a1) -
            (pq-1) * digamma(b1) -
            digamma(ni + nu.kq) -
            pq * digamma(a0) +
            (pq - 1) * digamma(b0) + digamma(nu.kq)
          ),
          na.rm = TRUE
        )

        ## second derivative wrt nu_{kq}
        second.derivative <- sum(
          gw * (
            pq^2 * trigamma(a1) - 
            pq^2 * trigamma(a0) - 
            trigamma(ni + nu.kq) +
            (pq - 1)*(1 - pq)*trigamma(b0) - 
            (pq - 1) * (1 - pq) * trigamma(b1) + trigamma(nu.kq)
          ),
          na.rm = TRUE
        )

        if (!is.finite(first.derivative) || !is.finite(second.derivative) || second.derivative == 0) next

        step <- first.derivative / second.derivative
        step <- max(min(step, 1.0), -1.0)
        if (!is.finite(step)) next

        nu_new <- nu.kq - step
        if (!is.finite(nu_new)) next

        nu[k, q] <- min(max(nu_new, nu.min), nu.max)
      }
    }

    delta <- max(abs(nu - nu_old), na.rm = TRUE)
    scale <- 1 + max(abs(nu_old), na.rm = TRUE)

    if (!is.finite(delta) || !is.finite(scale)) break
    if (delta < tol * scale) break
  }
  return(nu)
}


## computes likelihood of the data for each observation, in matrix form
lk.matrix.Q.log <- function(x, n, p, nu, lk.type){
  ## x:= M x Q counts (data itself)
  ## n := M x Q trials (NK left constant in simmed data)
  ## p := K x Q probabilities (latent group by question)
  ## lk.type := "binomial" or "beta-binomial" (default BB)

  #rho <- 1 / (1 + nu) ## transform
  
  M <- nrow(x) ## number of towns
  Q <- ncol(x) # number of Qs
  K <- nrow(p) ## number of latent groups

  nu.mat <- nu.to.matrix(nu, K, Q)
  
  p <- pmax(pmin(p, 1 - 1e-8), 1e-8) ## avoiding -inf
  
  lk <- matrix(0, nrow=M, ncol=K) ## M x K matrix of likelihoods (in log space)
  
  for (q in seq_len(Q)){
    probs.q <- p[,q]
    xq <- x[,q]
    nq <- n[,q]
    ## binomial likelihood
    if (lk.type == "binomial"){
      lk.q <- sapply(probs.q, function(pr) dbinom(x = xq,
                                                  size = nq,
                                                  prob = pr,
                                                  log = TRUE))
    }
    
    ## beta binomial likelihood
    if (lk.type == "beta-binomial"){    
      lk.q <- sapply(seq_len(K), function(k) {
        rho.kq <- 1 / (1 + nu.mat[k,q])
        dbetabinom(x = xq, size = nq,prob = probs.q[k], rho = rho.kq,
                                                  log = TRUE)
      })
    }

    lk <- lk + lk.q
  }

  return(lk)
}

## logsum exp (row sums in log space)
logsumexp <- function(A){
  amax <- apply(A, 1, max)
  log(rowSums(exp(sweep(A, 1, amax, "-")))) + amax
}

## compute log likelihood, namely l(\theta)
compute.llk.Q.log <- function(L,w){
  log.w <- log(pmax(w, 1e-200))
  mixture <- logsumexp(sweep(L,2,log.w, "+")) ## fancy matrix stuff
  llk.sum <- sum(mixture)
  return(llk.sum)
}

## running through our EM
em.iteration.Q.log <- function(w, p, x, n, nu, lk.type = "beta-binomial",
                              learn.nu = FALSE,
                              nu.maxits = 50,
                              nu.tol = 1e-8,
                              nu.min = 1e-4,
                              nu.max = 1e6){
  
  M <- nrow(x)
  K <- length(w)
  Q <- ncol(x)
  
  ## E-Step (finding gamma)
  log.w <- log(pmax(w, 1e-200))
  L <- lk.matrix.Q.log(x, n, p, nu, lk.type = lk.type)
  numerator.log <- sweep(L, 2, log.w, "+") ## fancy matrix stuff
  denominator.log <- logsumexp(numerator.log)
  gamma <- exp(sweep(numerator.log, 1, denominator.log, "-"))
  
  ## M-Step (updating parameters)
  N.k <- colSums(gamma) # number of data points assigned to cluster K
  new.weights <- N.k / M # our derived pi hat

  ## finding binomial derived p-hat, to start our newton steps at

  new.x.binom <- t(gamma) %*% x # numerator of derived p hat 
  new.n.binom <- t(gamma) %*% n # denominator of derived p hat
  new.p.binom <- new.x.binom / new.n.binom # full derived expression for p hat
  new.p.binom <- pmax(pmin(new.p.binom, 1 - 1e-8), 1e-8) ## keeps probs strict

  if (lk.type == "beta-binomial") {
    ## learning nu (bad if/else structure here...)
    if (learn.nu){
      nu.current <- nu.to.matrix(nu, K, Q)
    } else {
      nu.current <- nu
    }

    new.p <- beta.binom.p.finder.newton(gamma, x, n, nu.current, p_init = new.p.binom)

    if (learn.nu){
      new.nu <- beta.binom.nu.finder.newton(gamma = gamma, x = x, n=n, p = new.p, nu_init = nu.current,
                                    maxits = nu.maxits, tol = nu.tol,
                                    nu.min = nu.min, nu.max = nu.max
        )

    } else {
      new.nu <- nu
    }
  }  else {
  new.p <- new.p.binom
  new.nu <- nu
  }

  info.list <- list(w = new.weights, p = new.p, gamma = gamma, nu = new.nu, L = L)
  return(info.list)
}

## running through our EM, using the above functions
mm.em.Q.log.bb <- function(x, n, K, w.start, p.start, nu,
                        tolerance = 1e-5,
                        maxiterations = 200,
                        lk.type = "beta-binomial",
                        learn.nu = FALSE,
                        nu.maxits = 50,
                        nu.tol = 1e-8,
                        nu.min = 1e-4,
                        nu.max = 1e6,
                        verbose = FALSE){
  
  ## initialize our model somewhere (these predictions should be good enough)
  w <- w.start
  p <- pmax(pmin(p.start, 1 - 1e-3), 1e-3)

  ## are we learning nu?

  if (learn.nu){
    nu.current <- nu.to.matrix(nu, K, ncol(x))
  } else {
    nu.current <- nu
  }
  
  ## initial llk
  L.0 <- lk.matrix.Q.log(x, n, p, nu.current, lk.type = lk.type)
  llk <- compute.llk.Q.log(L.0, w)
  llks <- c(llk)
  
  for (iteration in 1:maxiterations){
    step <- em.iteration.Q.log(w = w,
                              p = p,
                              x = x,
                              n = n,
                              nu = nu.current,
                              lk.type = lk.type,
                              learn.nu = learn.nu,
                              nu.maxits = nu.maxits,
                              nu.tol = nu.tol,
                              nu.min = nu.min,
                              nu.max = nu.max) # one EM step
    w <- step$w # replace current parameters with M step updates
    p <- step$p # replace current parameters with M step updates
    nu.current <- step$nu
    
    L.new <- lk.matrix.Q.log(x, n, p, nu.current, lk.type = lk.type) # uses updated p
    llk.new <- compute.llk.Q.log(L.new, w)
    llks <- c(llks, llk.new)
    
    delta <- llk.new - llk

    ## verbose commands

    if (verbose) {
      cat("Iteration", iteration,
          "| llk =", round(llk.new, 6),
          "| delta =", round(delta, 8),
          "| min(w) =", round(min(w), 6),
          "| max(w) =", round(max(w), 6),
          "\n")

    if (learn.nu) {
      cat("   nu range: [",
          round(min(nu.current), 6), ", ",
          round(max(nu.current), 6), "]\n", sep = "")

    }
  }


    if (is.na(delta) || is.nan(delta)) break ## fix underflow issues
    if (abs(delta) < tolerance){
      if (verbose) cat("Stopping: convergence reached (|delta| < tolerance)\n")
      break
      } 

    llk <- llk.new
  }

  best.llk <- max(llks, na.rm = TRUE)

  info.list.final <- list(weights = w,
                          probs = p,
                          nu = nu.current,
                          llk = llks,
                          max_llk = best.llk,
                          gamma = step$gamma,
                          iterations = iteration,
                          max_its_allowed = maxiterations,
                          learn.nu = learn.nu)
  return(info.list.final)
}
