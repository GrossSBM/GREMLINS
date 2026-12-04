
#initialization provides a first classification and corresponding tau
#method can be random, CAH, given in which case add given classif

varEMMBM <- function(dataR6,classifInit,tauInit = NULL, maxiterVE = NULL,maxiterVEM = NULL)
  #data :  coll_interaction type object
  #classif  : liste de classifications (Z) au sein des groupes fonctionnels fg (de longueur Q )

{
  #checking the dimensions of matrices and extracting number of indiviuals
  #for a given q functional groups, gives the list of matrix in row or in columns where it plays a role



  namesFG <- dataR6$namesFG
  where_q <- dataR6$where
  n_q <- dataR6$v_NQ
  cardE <- dataR6$cardE
  matE <- dataR6$Ecode ### a remettre en public?????
  #list_Mat <- dataR6$mats
  list_MaskNA <- lapply(dataR6$mats,function(m){1 * (1 - is.na(m))})
  list_Mat <- lapply(dataR6$mats,function(m){m[is.na(m)] = 0; m})

  v_distrib <- dataR6$v_distrib

  #const_lik_poisson <- vapply(1:cardE, function(e){if (v_distrib[e] == 'poisson') {return(sum(lfactorial(c(list_Mat[[e]]))))} else {return(0)}},1)
  #const_lik_poisson <- sum(const_lik_poisson)

  #some constants
  eps <- 2*.Machine$double.eps
  valStopCrit <- 1e-6



  ##  initialisation
  v_K <- calcVK(classifInit)
  tau <- tauInit
  if (is.null(tau)) {
    tau <-  lapply(1:dataR6$Q,function(j){
      mat <- matrix(eps,n_q[j],v_K[j],byrow = TRUE)
      mat[cbind(1:n_q[j],classifInit[[j]])] <- 1 - eps
      #normalize tau
      mat <- mat/rowSums(mat)
      return(mat)
    })
  }



  #for computations when SBM putting 0 on the diagonal
  #indSBM <- which(matE[,2] < 1)
  #for (i in indSBM) {diag(list_Mat[[i]])  <- 0}


  #entering VEM
  if (is.null(maxiterVE)) { maxiterVE = 100}
  if (is.null(maxiterVEM)) { maxiterVEM  =  100}
  maxiter <- maxiterVEM
  stopcrit <- 0
  iterVEM <- 0

  vJ  <- numeric(maxiter)

  #for stopping criterion
  list_theta <- lapply(1:cardE,function(e)
  {
    gr <- matE[e,1]
    gc <- matE[e,2]
    if (gc < 1) gc <- gr
    if (v_distrib[e] == 'gaussian') {return(list(mean = matrix(Inf,v_K[gr],v_K[gc]), var = matrix(Inf,v_K[gr],v_K[gc])))}
    if (v_distrib[e] == 'ZIgaussian') {
      return(list(mean = matrix(Inf,v_K[gr],v_K[gc]), var = matrix(Inf,v_K[gr],v_K[gc]),p0 = matrix(Inf,v_K[gr],v_K[gc])))}
    if (v_distrib[e] %in% c('bernoulli','poisson','laplace')) { return(matrix(Inf,v_K[gr],v_K[gc]))}
  }
  )




  ## Transforms of the data which do not change during the VEM, computed once
  ## (see prepareDataVEM) instead of at each VE iteration
  dataE <- lapply(1:cardE, function(e) prepareDataVEM(list_Mat[[e]], list_MaskNA[[e]], v_distrib[e]))

  ## For each functional group q, the terms of the VE step: one per network
  ## where q is involved, with the data oriented so that q is in rows
  termsVE <- lapply(1:dataR6$Q, function(q) {
    w_q <- where_q[[q]]
    lapply(seq_len(nrow(w_q)), function(k) {
      e <- w_q[k, 1]
      side <- w_q[k, 2]
      second_index <- matE[e, ifelse(side == 1, 2, 1)]
      colLBM <- (second_index >= 1) & (side == 2) # q in columns of an incidence matrix
      list(e = e, distrib = v_distrib[e],
           qprime = if (second_index < 1) q else second_index,
           transposeTheta = colLBM,
           data = if (colLBM) lapply(dataE[[e]], t) else dataE[[e]],
           # directed sbm: q also plays a role in columns
           dataT = if (second_index < 0) lapply(dataE[[e]], t) else NULL)
    })
  })


  ######################
  # Algo begins
  #####################
  no.convergence = 0;
  while (iterVEM < maxiter & stopcrit == 0)
  {
    iterVEM <- iterVEM + 1


    #--------------------------------   M step
    list_theta_old <- list_theta

    list_pi = lapply(tau,colMeans)
    list_theta  = lapply(1:cardE,function(e){
      gr <- matE[e,1]
      gc <- matE[e,2]
      if (gc < 1) {  #for sbm sym or notsym
         gc <- gr
      }
      d <- dataE[[e]]
      # sum over the pairs (i,j) of tau_iq tau_jl X_ij
      sumTau <- function(X) crossprod(crossprod(X, tau[[gr]]), tau[[gc]])
      Denom <- sumTau(list_MaskNA[[e]])

      switch(v_distrib[e],
        bernoulli = , poisson = {list_theta_e <- sumTau(d$don) / Denom},
        laplace = {list_theta_e <- sumTau(d$absdon) / Denom},
        gaussian = {
          list_theta_e <- list()
          list_theta_e$mean <- sumTau(d$don) / Denom
          A <- sumTau(d$don2) / Denom
          list_theta_e$var <-  A - list_theta_e$mean^2
        },
        ZIgaussian = {
          list_theta_e <- list()
          DenomNZ <- sumTau(d$NZ)
          list_theta_e$mean <- sumTau(d$NZdon) / DenomNZ
          A <- sumTau(d$NZdon2) / DenomNZ
          list_theta_e$var <-  A - list_theta_e$mean^2
          list_theta_e$p0 <- 1 - DenomNZ / Denom
        })
      return(list_theta_e)})

    #prevent the values from being too close from 0 or 1 for pi, and from the bounds of the support for the others
    list_pi <- lapply(list_pi,readjustPi,eps)
    list_theta <- lapply(1:cardE,function(e){readjustTheta(list_theta[[e]],eps,v_distrib[e])})



    #stop criterion
    if (distListTheta(list_theta,list_theta_old) < valStopCrit) stopcrit <- 1


    #--------------------------------   VE step : boucle
    iterVE <- 0
    stopVE <- 0

    while ((iterVE < maxiterVE) & (stopVE == 0))
    {
      #VE step

      tau_old <- tau #useful ?

        for (q in 1:dataR6$Q)
          {
          if (v_K[q] == 1) { tau[[q]] = matrix(1,ncol  = 1,nrow = n_q[q])
          }else{
          L <- 0
          for (term in termsVE[[q]]) {
            theta <- list_theta[[term$e]]
            if (term$transposeTheta) theta <- transposeTheta(theta)
            L <- L + likVE(term$data, theta, tau[[term$qprime]], term$distrib)
            if (!is.null(term$dataT)) {
              L <- L + likVE(term$dataT, transposeTheta(theta), tau[[term$qprime]], term$distrib)
            }
          }

          B <- L + rep(log(list_pi[[q]]), each = n_q[q])
          B <- B - rowMeans(B)
          B[B > 709] = 709


          temp <- exp(B)
          temp2 <- temp/rowSums(temp)
          temp2[temp2 < eps] <- eps
          temp2[temp2 > (1 - eps)] <- 1 - eps
          temp2 <- temp2/rowSums(temp2)


          tau[[q]] <- temp2


        }

      }
      iterVE <- iterVE + 1
      if (distTau(tau,tau_old) < valStopCrit)   stopVE <- 1

      if (iterVE == maxiterVE) {no.convergence = no.convergence + 1}; # warning(paste("Maximum number of VE iterations reached for model with v_K=", v_K,sep = ' ' ))}

    }#-------------------- END of VE Step


    #computing lik
    pseudolik <- compLikICLInt(tau,list_theta,list_pi,matE,list_Mat, list_MaskNA ,n_q,v_K,v_distrib)
    vJ[iterVEM] <- pseudolik$condLik + pseudolik$margLik + pseudolik$entr
  } # ------------ end of EM var

  # convergence
  if (iterVEM == maxiterVEM) {no.convergence = no.convergence + 1}


  #computing ICL
  #likICL <- compLikICLInt(tau,list_theta,list_pi,matE,list_Mat,list_MaskNA,n_q,v_K,v_distrib)
  likICL  <-  pseudolik
  ICL <-  likICL$condLik + likICL$margLik - 1/2 * likICL$pen



  paramEstim   <- MBMfit$new(v_K = v_K, v_distrib = v_distrib, list_pi = list_pi,list_theta = list_theta);
  names(paramEstim$list_pi) = namesFG

  names_mat <- sapply(1:nrow(dataR6$E),function(e){paste(namesFG[dataR6$E[e,1]],namesFG[dataR6$E[e,2]],sep = '')})
  names(paramEstim$list_theta) = names_mat

  paramEstim$tau <- tau
  names(paramEstim$tau) = namesFG

  vJ <- vJ[1:iterVEM]
  #if (iterVEM == maxiter) { warning(paste("Maximum number of VEM iterations reached for model with v_K=", v_K,sep = ' ' ))}
  return( list(paramEstim = paramEstim,ICL = ICL,vJ = vJ, convergence = (no.convergence == 0)))
}



## Transforms of an interaction matrix used by the VEM, by distribution.
## don: the data, NA replaced by 0; maskNA: 1 if observed, 0 if missing
prepareDataVEM <- function(don, maskNA, distrib)
{
  switch(distrib,
    bernoulli = list(don = don, Unmdon = (1 - don) * maskNA),
    poisson = list(don = don, Unit = maskNA),
    laplace = list(absdon = abs(don), Unit = maskNA),
    gaussian = list(don = don, don2 = don^2, Unit = maskNA),
    ZIgaussian = {
      NZ <- 1 * (don != 0)
      list(NZ = NZ, Z = (don == 0) * maskNA, NZdon = NZ * don, NZdon2 = NZ * don^2)
    })
}

transposeTheta <- function(theta)
{
  if (is.list(theta)) lapply(theta, t) else t(theta)
}

## Contribution of a network to the VE step of the functional group in rows
## of the data d (from prepareDataVEM), the group in columns having the
## variational probabilities tauCol
likVE <- function(d, theta, tauCol, distrib)
{
  switch(distrib,
    bernoulli = d$don %*% tcrossprod(tauCol, log(theta)) + d$Unmdon %*% tcrossprod(tauCol, log(1 - theta)),
    poisson = -d$Unit %*% tcrossprod(tauCol, theta) + d$don %*% tcrossprod(tauCol, log(theta)),
    laplace = -d$Unit %*% tcrossprod(tauCol, log(2 * theta)) - d$absdon %*% tcrossprod(tauCol, 1/theta),
    gaussian = -0.5 * d$Unit %*% tcrossprod(tauCol, log(2 * pi * theta$var) + theta$mean^2/theta$var) -
      0.5 * d$don2 %*% tcrossprod(tauCol, 1/theta$var) + d$don %*% tcrossprod(tauCol, theta$mean/theta$var),
    ZIgaussian = -0.5 * d$NZ %*% tcrossprod(tauCol, log(2 * pi * theta$var) + theta$mean^2/theta$var) -
      0.5 * d$NZdon2 %*% tcrossprod(tauCol, 1/theta$var) + d$NZdon %*% tcrossprod(tauCol, theta$mean/theta$var) +
      d$Z %*% tcrossprod(tauCol, log(theta$p0)) + d$NZ %*% tcrossprod(tauCol, log(1 - theta$p0)))
}
