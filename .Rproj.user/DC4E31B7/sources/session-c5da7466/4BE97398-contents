esag.mle2 <- function(y, full = FALSE, tol = 1e-06) {
  ## y is the spherical data, a matrix with unit vectors
  n <- dim(y)[1]
  I3 <- diag(3)
  z <- t(y)
  nc <- n/2

  mag <- function(param, z, nc, I3) {
    k <- exp( param[1] )
    theta <- param[2]   ;   phi <- param[3]
    gam1 <- param[4]    ;   gam2 <- param[5]
    mu <- c( cos(theta), sin(theta) * cos(phi), sin(theta) * sin(phi) )
    heta <- sqrt(gam1^2 + gam2^2 + 1) - 1
    x1b <- c( -sin(theta), cos(theta) * cos(phi), cos(theta) * sin(phi) )
    x2b <- c( 0, -sin(phi), cos(phi) )
    T1 <- tcrossprod( x1b )
    T2 <- tcrossprod( x2b )
    T12 <- tcrossprod( x1b, x2b )
    vinv <- I3 + gam1 * ( T1 - T2 ) + gam2 * ( T12 + t(T12) ) + heta * ( T1 + T2 )
    g2 <- k * colSums( mu * z )
    g1 <- colSums( z * crossprod(vinv, z) )
    a <- g2 / sqrt(g1)
    a2 <- a^2
    M2 <- ( 1 + a2 ) * pnorm(a) + a * dnorm(a)
    - 0.5 * sum(a2) + nc * k^2 + 1.5 * sum( log(g1) ) - sum( log(M2) )
  }

  suppressWarnings({
    mod <- Rfast::iag.mle(y)
    m <- mod$mesi[1, ]
    k <- sqrt( sum(m^2) )
    ini <- c( log(k), acos( m[1] / k ), atan2( m[3], m[2] ), 0, 0 )
    da <- nlm(mag, ini, z = z, nc = nc, I3 = I3, iterlim = 5000)
    lik1 <-  -da$minimum
    da <- optim(da$estimate, mag, z = z, nc = nc, I3 = I3, control = list(maxit = 10000), method = "BFGS" )
    lik2 <-  -da$value
    while ( lik2 - lik1 > tol) {
      lik1 <- lik2
      da <- optim(da$par, mag, z = z, nc = nc, I3 = I3, control = list(maxit = 10000) )
      lik2 <-  -da$value
    }
  })

  k <- exp( da$par[1] )
  theta <- da$par[2]  ;   phi <- da$par[3]
  gam1 <- da$par[4]   ;   gam2 <- da$par[5]
  mu <- c( cos(theta), sin(theta) * cos(phi), sin(theta) * sin(phi) )
  res <- list( mu = mu, k = k, gam = c(gam1, gam2), loglik = lik2 - n * log(2 * pi),
               iag.loglik = mod$param[2] )

  if ( full ) {
    heta <- sqrt(gam1^2 + gam2^2 + 1) - 1
    res$vinv <- vinvfun(theta, phi, gam1, gam2, I3)
    res$rho <- heta + 1 - 0.5 * sqrt( (2 * heta + 2 )^ 2 - 4 )
    res$psi <- ( 0.5 * atan2(gam2, gam1) ) %% pi
  }
  res
}
