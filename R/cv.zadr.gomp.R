cv.zadr.gomp <- function(y, x, sig = 0.05, nfolds = 10, folds = NULL, ncores = 1) {

  x <- as.matrix(x)
  y <- as.matrix(y)
  force(sig)
  n <- dim(y)[1]   ;   D <- dim(y)[2]
  if ( is.null(folds) ) {
    id <- numeric(n[i])
    sel1 <- which( Rfast::rowsums(y > 0) == D )
    id[sel1] <- 1
    folds <- Compositional::makefolds(id, nfolds = 10, stratified = TRUE)
  }
  nfolds <- length(folds)
  apa <- proc.time()

  kldfun <- function(ytest, est) {
    kl <- ytest * log(ytest / est)
    kl[ is.infinite(kl) ] <- NA
    sum(kl, na.rm = TRUE) / dim(ytest)[1]
  }

  predfun <- function(res, be, xtest, ytrain, ntest) {
    if ( length(res) == 0 ) {
      est <- Compositional::frechet(ytrain, 1)
      est <- matrix(est, nrow = ntest, ncol = D, byrow = TRUE)
    } else {
      est <- cbind(1, exp( cbind(1, xtest[, res, drop = FALSE]) %*% be ) )
      est <- est / Rfast::rowsums(est)
    }
    est
  }

  runfold <- function(i) {
    xtest <- x[ folds[[ i ]], , drop = FALSE]
    ytest <- y[ folds[[ i ]], , drop = FALSE]
    xtrain <- x[ -folds[[ i ]], , drop = FALSE]
    ytrain <- y[ -folds[[ i ]], , drop = FALSE]
    mod <- CompositionalOMP::zadr.gomp(ytrain, xtrain, sig = sig, model = TRUE)
    ntest <- dim(ytest)[1]
    ## p-value
    est <- predfun(mod$pvalue.res[-1, 1], mod$mod$be, xtest, ytrain, ntest)
    kla <- kldfun(ytest, est)
    ## eBIC
    est <- predfun(mod$ebic.res[-1, 1], mod$mod.ebic$be, xtest, ytrain, ntest)
    klb <- kldfun(ytest, est)
    c(kla, klb)
  }

  if ( ncores <= 1 ) {
    kula <- lapply(1:nfolds, runfold)
  } else {
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit( parallel::stopCluster(cl), add = TRUE )
    parallel::clusterExport(cl, varlist = c("x", "y", "sig", "folds", "D", "kldfun", "predfun"),
                            envir = environment())
    kula <- parallel::parLapply(cl, 1:nfolds, runfold)
  }
  kula <- do.call(rbind, kula)
  colnames(kula) <- c("p-value", "eBIC")

  kl <- Rfast::colmeans(kula)
  names(kl) <- c("p-value", "eBIC")
  apa <- proc.time() - apa

  list(runtime = apa, perf = kl)
}
