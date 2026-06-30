relabel_mixture_fit <- function(P_hat, P_true, w_hat, gamma_hat)
{

	## NB: may have to install clue for LSAP (Hungarian)
	## Inputs:
		## P_hat := EM learned probs per cluster per question (K x Q matrix)
		## P_true := ground truth simulation study result of above (K x Q matrix)
		## w_hat := EM learned global weights (length K)
		## gamma_hat := EM learned responsibilities (M x K matrix)
		## LSAP := TRUE if want to use linear sum assignment (hungarian algo) solver
	## Outputs:
		## cost:= K x K cost matrix between fitted clusters (rows) and true clusters (cols)
		## pi := pi(a) is true cluster matched to fitted cluster a
		## inv_pi := ordered indexing of pi
		## P_hat_permute := learned matrix as above, with rows permuted
		## w_hat_permute := learned vector as above, permuted
		## gamma_hat_permute := learned matrix as above, with cols permuted
		## z_hat_permute:= learned hard assignments of gamma, permuted by aligned gamma
 
  K <- nrow(P_hat)
  
  ## cost[a,b] = distance between fitted cluster a and true cluster b
  cost <- matrix(0, nrow = K, ncol = K)
  for (a in 1:K) {
    for (b in 1:K) {
      cost[a, b] <- sum((P_hat[a, ] - P_true[b, ])^2)
    }
  }

  ## assignment[a] = chosen true cluster for fitted cluster a
  assignment <- clue::solve_LSAP(cost)
  pi_assign <- as.integer(assignment)

  ## inv_pi[k] := fitted cluster corresponding to true cluster k
  inv_pi <- order(pi_assign)

  ## re-order inputs
  P_hat_align <- P_hat[inv_pi, , drop = FALSE]
  w_hat_align <- w_hat[inv_pi]
  gamma_hat_align <- gamma_hat[,inv_pi , drop = FALSE]
  z_hat <- max.col(gamma_hat_align) 

  out_list <- list(
    cost = cost,
    pi = pi_assign,
    inv_pi = inv_pi,
    P_hat_permute = P_hat_align,
    w_hat_permute = w_hat_align,
    gamma_hat_permute = gamma_hat_align,
    z_hat_permute = z_hat
    )
  
  return(out_list)
}

## function for diagnostics

matched_diagnostics <- function(w_hat_align, w_true,
                                P_hat_align, P_true,
                                gamma_hat_align, z_true)
{

  ## NB: computes diagnostics between all of input vectors
  ## NB: pretty self-explanatory, we use L1, L2, Frobenius norm, mean abs error, etc. 

  ## basic checks
  if (length(w_hat_align) != length(w_true)) {
    stop("w_hat_align and w_true must have the same length.")
  }
  
  if (!all(dim(P_hat_align) == dim(P_true))) {
    stop("P_hat_align and P_true must have the same dimensions.")
  }
  
  if (nrow(gamma_hat_align) != length(z_true)) {
    stop("nrow(gamma_hat_align) must equal length(z_true).")
  }
  
  if (ncol(gamma_hat_align) != nrow(P_true)) {
    stop("ncol(gamma_hat_align) must equal number of clusters K.")
  }
  
  ## hard labels from aligned gamma
  z_hat <- max.col(gamma_hat_align)
  
  ## weights diagnostics
  w_diff <- w_hat_align - w_true
  w_L1 <- sum(abs(w_diff))
  w_L2 <- sqrt(sum(w_diff^2))
  
  ## P matrix diagnostics
  P_diff <- P_hat_align - P_true
  P_frob <- sqrt(sum(P_diff^2))
  P_MAE <- mean(abs(P_diff))
  
  ## gamma diagnostics
  z_acc <- mean(z_hat == z_true)
  
  true_prob <- gamma_hat_align[cbind(1:length(z_true), z_true)]
  gamma_trueprob <- mean(true_prob)
  
  out_list <- list(
    w_L1 = w_L1,
    w_L2 = w_L2,
    P_frob = P_frob,
    P_MAE = P_MAE,
    z_acc = z_acc,
    gamma_trueprob = gamma_trueprob,
    z_hat = z_hat,
    true_prob = true_prob
  )
  
  return(out_list)
}
