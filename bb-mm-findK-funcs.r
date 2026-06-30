## contains functions required to determine optimal...
## ...K with BIC/AIC heuristics.



elbow.finder <- function(K, criterion){
  ## Heuristic for finding the optimal K of an elbow plot.
  ## Finds largest perp distance between connecting line and points on an elbow plot.
  ## Inputs:
    ## K:= vector of different K values
    ## criterion:= vector of different criterion values (either AIC or BIC)
  ## Output:
    ## The optimal K with this criterion


  if (length(K) != length(criterion)) {
    stop("K and criterion must have the same length.")
  }
  if (length(K) < 3) {
    stop("Need at least three K values.")
  }
  if (any(duplicated(K))) {
    stop("K values must be distinct.")
  }

  ## order just in case
  ordered <- order(K)
  K <- K[ordered]
  criterion <- criterion[ordered]

  ## draw line from first to last point
  first.K <- K[1]
  first.criterion <- criterion[1]
  last.K <- K[length(K)]
  last.criterion <- criterion[length(K)]

  ## distance between first and last
  d.Ks <- last.K - first.K
  d.criterions <- last.criterion - first.criterion
  denom <- sqrt(d.Ks^2 + d.criterions^2)

  if (denom == 0) {
  stop("First and last points are identical; elbow is undefined.")
  }

  distance <- abs(d.criterions*K - d.Ks*criterion + last.K*first.criterion - last.criterion*first.K) / denom

  ## find max distance (excluding endpoints to be careful)
  max.dist.index <- which.max(distance[-c(1, length(distance))]) + 1

  best.K <- K[max.dist.index]

  return(best.K)
}

change.in.improvement.finder <- function(K, crit) {
  ## Heuristic for finding the optimal K of an elbow plot.
  ## Finds the largest drop on an elbow, this is where optimal K is.
  ## Inputs:
    ## K:= vector of different K values
    ## crit:= vector of different criterion values (either AIC or BIC)
  ## Output:
    ## The optimal K with this criterion
  
  if (length(K) != length(crit)) {
  stop("K and crit must have the same length.")
  }
  if (length(K) < 3) {
    stop("Need at least three K values.")
  }
  if (any(duplicated(K))) {
    stop("K values must be distinct.")
  }
  
  ## order just in case
  ordered <- order(K)
  K <- K[ordered]
  crit <- crit[ordered]
  
  if (length(K) < 3) {
    stop("Need at least three K values.")
  }
  
  ## successive improvements
  improvements <- crit[-length(crit)] - crit[-1]
  
  ## drop in improvements
  improvement.change <- improvements[-length(improvements)] - improvements[-1]
  
  ## largest drop in gain
  best.index <- which.max(improvement.change)
  
  ## this corresponds to K[best.index + 1]
  best.K <- K[best.index + 1]
  
  return(best.K)
}

successive.improvement.finder <- function(K, crit, eps = 2) {
  ## Heuristic for finding the optimal K from an AIC/BIC curve.
  ## Chooses the first K where the improvement from increasing K becomes smaller than eps.
  ## Inputs:
    ## K := vector of different K values
    ## crit := vector of criterion values (either AIC or BIC)
    ## eps := minimum improvement required to justify increasing K
  ## Output:
    ## The selected optimal K
  ## NB: not ideal, since relies on choosing eps 

  if (length(K) != length(crit)) {
    stop("K and crit must have the same length.")
  }
  if (length(K) < 2) {
    stop("Need at least two K values.")
  }
  if (any(duplicated(K))) {
    stop("K values must be distinct.")
  }

  ## order just in case
  ordered <- order(K)
  K <- K[ordered]
  crit <- crit[ordered]

  ## improvement from K[j] to K[j+1]
  improvements <- crit[-length(crit)] - crit[-1]

  ## first place where gain becomes too small
  best.index <- which(improvements < eps)[1]

  ## if gain never becomes small, fall back to argmin
  if (is.na(best.index)) {
    best.K <- K[which.min(crit)]
  } else {
    ## choose the larger K at the point where extra improvement became small
    best.K <- K[best.index + 1]
  }

  return(best.K)
}


fit.finder.Q.bb <- function(X.mat, N.mat, K.range, nu, eps = 2, learn.nu = FALSE){
## Finding optimal fit of K for EM calls
## Outputs:
  ## K.range := range of Ks tested (should be evenly spaced)
  ## AIC.storage := storage of all AICs, per K
  ## BIC.storage := storage of all BICs, per K
  ## best.K.BIC.elbow := BIC elbow heuristic, using max perp distance to choose a K
  ## best.K.AIC.elbow := AIC elbow heuristic, using max perp distance to choose a K
  ## best.K.BIC.min.improve := BIC elbow heuristic, chooses the first difference in BIC(K_i) which is epsilonically small 
  ## best.K.AIC.min.improve := AIC elbow heuristic, chooses the first difference in AIC(K_i) which is epsilonically small 
  ## best.K.BIC.change.improve := BIC elbow heuristic, chooses the largest drop in criterion values 
  ## best.K.AIC.change.improve := AIC elbow heuristic, chooses the largest drop in criterion values 
  ## argmin.K.BIC := K with overall smallest BIC value
  ## argmin.K.AIC := K with overall smallest AIC value

  x <- as.matrix(X.mat)
  n <- as.matrix(N.mat)
  Q <- dim(x)[2]
  M <- dim(x)[1]

  K.range <- sort(unique(K.range))
  
  AIC.storage <- rep(NA, length(K.range))
  BIC.storage <- rep(NA, length(K.range))
  for (j in seq_along(K.range)) {

    K <- K.range[j]
    
    #w.start <- runif(K)
    #w.start.real <- w.start / sum(w.start)
    w.start.real <- rep(1 / K, K)
    
    p.mle <- colSums(x) / colSums(n) ## MLE per question
    p.start.real <- matrix(
      pmin(pmax( outer(rep(1, K), p.mle) + rnorm(K*Q, 0, 0.05), 1e-3), 1 - 1e-3),
      nrow=K, byrow=TRUE)
    
    model.fit.Q.log <- mm.em.Q.log.bb(x, n, K,
                   w.start = w.start.real,
                   p.start = p.start.real,
                   nu = nu,
                   learn.nu = learn.nu,
                   tolerance = 1e-5,
                   maxiterations = 200,
                   lk.type = "beta-binomial",
                   nu.maxits = 50,
                   nu.tol = 1e-8,
                   nu.min = 1e-4,
                   nu.max = 1e6)

    if (learn.nu){
      num.free.parameters <- (K - 1) + (K*Q) + (K*Q) ## additional nu
      } else {
        num.free.parameters <- (K - 1) + (K*Q) ## additional nu
    }
    
    ## NB: EM convergence is not strict with newton step, so sometimes better to look at max here
    final.llk <- tail(model.fit.Q.log$llk, 1)
    #final.llk <- max(model.fit.Q.log$llk, na.rm = TRUE)

    AIC <- 2*num.free.parameters - 2*final.llk
    BIC <- num.free.parameters*log(M*Q) - 2*final.llk
    
    BIC.storage[j] <- BIC
    AIC.storage[j] <- AIC
  }

  best.K.BIC.elbow <- elbow.finder(K.range, BIC.storage)
  best.K.AIC.elbow <- elbow.finder(K.range, AIC.storage)
  best.K.BIC.min.improve <- successive.improvement.finder(K.range, BIC.storage, eps = eps)
  best.K.AIC.min.improve <- successive.improvement.finder(K.range, AIC.storage, eps = eps)
  best.K.BIC.change.improve <- change.in.improvement.finder(K.range, BIC.storage)
  best.K.AIC.change.improve <- change.in.improvement.finder(K.range, AIC.storage)
  argmin.K.BIC <- K.range[which.min(BIC.storage)]
  argmin.K.AIC <- K.range[which.min(AIC.storage)]

  fit.list.full <- list(
    K.range = K.range,
    AICs = AIC.storage,
    BICs = BIC.storage,
    best.K.BIC.elbow = best.K.BIC.elbow,
    best.K.AIC.elbow = best.K.AIC.elbow,
    best.K.BIC.min.improve = best.K.BIC.min.improve,
    best.K.AIC.min.improve = best.K.AIC.min.improve,
    best.K.BIC.change.improve = best.K.BIC.change.improve,
    best.K.AIC.change.improve = best.K.AIC.change.improve,
    argmin.K.BIC = argmin.K.BIC,
    argmin.K.AIC = argmin.K.AIC
    )
  
  return(fit.list.full)

  }
