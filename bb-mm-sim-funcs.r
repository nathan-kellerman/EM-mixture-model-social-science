## contains functions required to simulate aggregated count data...
## ...with both a strict mixture model and a  a hierarchical strict mixture model...
## with town specific Dirichlet priors. 



latent.dirichlet.mm.sim.q <- function(M,N,K,Q, alpha.vec, nu)
{
  
  ## M:= number of towns
  ## N:= number of voters per town
  ## K:= number of mixture components
  ## Q:= total number of questions
  ## alpha:= Dirichlet parameters (vector length K)
  ## nu:= (0,infinity) parameter for dispersion of beta binomial (smaller number is more dispersed)
  
  ## draw M samples from Dirichlet, output is M x K matrix (mixture weights per row)

  mix <- rdiric(M, alpha.vec)
  
  ## less fine grain control over ps, all uniform
  P <- matrix(runif(K*Q,0.2,0.8),nrow=K,ncol=Q) ## 0.1 to 0.9 (check that eigenvalues are not too close to zero) -- avoid colinearity (>.1)
  
  ## holds number of successes for each row
  d <- matrix(0,nrow=M,ncol=Q)

  ## holds truths for z
  z <- integer(M)
  
  for(i in 1:M)
  {
    ## each town has an underlying latent structure 
    z[i] <- sample.int(K,size = 1,prob=mix[i,])

    for(q in 1:Q)
    {
      d[i,q] <- sum(rbetabinom(size=N,n=1,prob=P[z[i],q], rho = 1/(1+nu))) 
    }
  }
  
  return(list(data = d,mix.weights.per.town = mix, p = P, z.true = z))
}


strict.mm.sim.q <- function(M,N,K,Q, alpha.vec, nu)
{
  
  # set.seed(2025) # for NK test, not in actual sim study
  
  ## M:= number of towns
  ## N:= number of voters per town
  ## K:= number of mixture components
  ## Q:= total number of questions
  ## nu:= (0,infinity) parameter for dispersion of beta binomial (smaller number is more dispersed)

  ## draw 1 sample from Dirichlet, output is 1 x K matrix (global mix weights)

  w <- as.numeric(rdiric(1, alpha.vec))
  
  ## less fine grain control over ps, all uniform
  P <- matrix(runif(K*Q,0.2,0.8),nrow=K,ncol=Q) ## 0.1 to 0.9 (check that eigenvalues are not too close to zero) -- avoid colinearity (>.1)
  
  ## holds number of successes for each row
  d <- matrix(0,nrow=M,ncol=Q) 

  ## holds truths for z

  z <- integer(M) ## storage vec
  
  for(i in 1:M)
  {
    z[i] <- sample.int(K,size = 1,prob=w)

    for(q in 1:Q)
    {
      d[i,q] <- sum(rbetabinom(size=N,n=1,prob=P[z[i],q], rho = 1/(1+nu))) 
    }
  }
  
  return(list(data = d, global.mix.weights = w, p = P, z.true = z))

}
