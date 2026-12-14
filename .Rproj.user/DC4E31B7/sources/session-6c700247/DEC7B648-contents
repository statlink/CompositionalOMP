zadr.gomp <- function(y, x, sig = 0.05, model = FALSE) {

  runtime <- proc.time()

  mx <- Rfast::colmeans(x)
  sx <- Rfast::colVars(x, std = TRUE)
  x <- Rfast::standardise(x)
  y <- as.matrix(y)
  d <- dim(y)[2] - 1
  dm <- dim(x)   ;   n <- dm[1]
  p <- dm[2]     ;   ind <- 1:p

  ## zero patterns: each observation lives on the sub-simplex of its non-zero parts
  pos <- y > 0
  ly <- matrix(0, n, d + 1)
  ly[pos] <- log( y[pos] )

  ## score residuals of the ZADR log-likelihood w.r.t. the d linear predictors.
  ## The full-simplex means are renormalised over the non-zero parts of each
  ## observation; the residuals are zero for the zero components.
  ## With no zeros these are exactly the Dirichlet score residuals.
  score.res <- function(mu, phi) {
    mt <- mu * pos
    mt <- mt / Rfast::rowsums(mt)
    h <- matrix(0, n, d + 1)
    h[pos] <- ly[pos] - digamma( phi * mt[pos] )
    hbar <- Rfast::rowsums(mt * h)
    phi * mt[, -1, drop = FALSE] * (h[, -1, drop = FALSE] - hbar)
  }

  pick <- function(res, ii, xs = NULL) {
    r <- Rfast::eachcol.apply(x, res[, 1], indices = ii)^2
    for ( j in seq_len(d)[-1] )  r <- r + Rfast::eachcol.apply(x, res[, j], indices = ii)^2
    o <- order(r, decreasing = TRUE)
    cand <- ii[o][ r[o] > 0 ]
    if ( is.null(xs) )  return( list(sel = cand[1], drop = NULL) )
    qrs <- qr(xs)
    drop <- NULL
    for ( k in cand ) {
      e <- qr.resid( qrs, x[, k] )
      if ( sum(e^2) / (n - 1) > 1e-6 )  return( list(sel = k, drop = drop) )
      drop <- c(drop, k)
    }
    list(sel = NA, drop = drop)
  }

  fit <- function(cols) {
    xs <- x[, cols, drop = FALSE]
    m <- tryCatch( CompositionalZADR::zadr.irls(y, xs, xnew = xs), error = function(e) NULL )
    if ( is.null(m) || !is.finite(m$loglik) )  NULL  else  m
  }

  ## intercept-only ZADR model
  mod <- CompositionalZADR::zad.mle(y)
  lik <- mod$loglik
  mu0 <- matrix(mod$mu, n, d + 1, byrow = TRUE)
  sel <- pick( score.res(mu0, mod$phi), ind )$sel
  sela <- NULL

  if ( is.na(sel) ) {
    rho <- c(0, 1)
  } else {
    m <- fit(sel)
    if ( is.null(m) ) {
      rho <- c(0, 1)
    } else {
      mod <- m
      lik[2] <- mod$loglik
      rho <- c(0, pchisq( 2 * (lik[2] - lik[1]), d, lower.tail = FALSE ) )
    }
  }

  i <- 2
  while ( rho[i] < sig  &  length(sela) < p - 1  &  i < n ) {
    i <- i + 1
    sela <- c(sela, sel)
    ind[sela] <- 0

    res <- score.res(mod$est, mod$phi)
    pk <- pick( res, ind[ind > 0], x[, sela, drop = FALSE] )
    ind[pk$drop] <- 0   ## collinear with the selected set now, so also later (the span only grows)
    sel <- pk$sel

    if ( is.na(sel) ) {
      rho[i] <- 1
    } else {
      m <- fit( c(sela, sel) )
      if ( is.null(m) ) {
        rho[i] <- 1
      } else {
        mod <- m
        lik[i] <- mod$loglik
        rho[i] <- pchisq( 2 * (lik[i] - lik[i - 1]), d, lower.tail = FALSE )
      }
    }
  }

  len <- length(sela)
  pvalue.res <- cbind( c(0, sela), lik[1:(len + 1)], c(NA, rho[seq_len(len) + 1]) )
  colnames(pvalue.res) <- c("Selected", "log-lik", "p-value")

  ebic.res <- NULL
  if ( len > 0 ) {
    k <- 0:len
    if ( n > p ) {
      gam <- 0
    } else  gam <- min( 1, 1 - log(n) / (2 * log(p)) + 0.05 )
    ebic <- -2 * pvalue.res[, 2] + k * d * log(n) + 2 * gam * lchoose(p, k)
    khat <- which.min(ebic)
    ebic.res <- cbind( pvalue.res[1:khat, , drop = FALSE], eBIC = ebic[1:khat] )
  }

  mod <- mod.ebic <- NULL
  sela.ebic <- ebic.res[-1, 1]
  if ( model  &  len > 0 )  {
    mod <- CompositionalZADR::zadr.irls(y, x[, sela, drop = FALSE])
    mod$be[-1, ] <- mod$be[-1, , drop = FALSE] / sx[sela]
    mod$be[1, ] <- mod$be[1, ] - Rfast::colsums( mx[sela] * mod$be[-1, , drop = FALSE] )
    if ( length(sela.ebic) == len ) {
      mod.ebic <- mod
    } else if ( length(sela.ebic) > 0 ) {
      mod.ebic <- CompositionalZADR::zadr.irls(y, x[, sela.ebic, drop = FALSE])
      mod.ebic$be[-1, ] <- mod.ebic$be[-1, , drop = FALSE] / sx[sela.ebic]
      mod.ebic$be[1, ] <- mod.ebic$be[1, ] - Rfast::colsums( mx[sela.ebic] * mod.ebic$be[-1, , drop = FALSE] )
    }
  }

  runtime <- proc.time() - runtime

  list(runtime = runtime, pvalue.res = pvalue.res, mod = mod, ebic.res = ebic.res, mod.ebic = mod.ebic)
}
