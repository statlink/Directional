### MLE of two ESAG distributions with the same mean direction, but different k, rho and psi
### mean vectors k1 * mu and k2 * mu, where mu lies on the sphere (sum(mu^2) = 1)
### param = ( theta, phi, log(k1), gam11, gam12, log(k2), gam21, gam22 ), all unrestricted
### mu = ( cos(theta), sin(theta) * cos(phi), sin(theta) * sin(phi) )
### (rho, psi) are estimated via the unrestricted gam = 0.5 * (1/rho - rho) * ( cos(2 * psi), sin(2 * psi) )
esag2.mle <- function(y1, y2, tol = 1e-06) {
  ## y1 and y2 are the two spherical samples, matrices with unit vectors
  n1 <- dim(y1)[1]   ;   n2 <- dim(y2)[1]
  I3 <- diag(3)
  z1 <- t(y1)   ;   z2 <- t(y2)

  ## negative log-likelihood of one ESAG, without the constant n * log(2 * pi)
  mag <- function(theta, phi, par, z, I3) {
    k <- exp( par[1] )
    mu <- c( cos(theta), sin(theta) * cos(phi), sin(theta) * sin(phi) )
    gam1 <- par[2]
    gam2 <- par[3]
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
    - 0.5 * sum(a2) + 0.5 * dim(z)[2] * k^2 + 1.5 * sum( log(g1) ) - sum( log(M2) )
  }

  ## product of the two likelihoods = sum of the two negative log-likelihoods
  mag2 <- function(param, z1, z2, I3) {
    mag(param[1], param[2], param[3:5], z1, I3) + mag(param[1], param[2], param[6:8], z2, I3)
  }

  fit <- function(mu, k1, k2) {
    ini <- c( acos( max( -1, min(1, mu[1]) ) ), atan2( mu[3], mu[2] ), log(k1), 0, 0, log(k2), 0, 0 )
    da <- nlm(mag2, ini, z1 = z1, z2 = z2, I3 = I3, iterlim = 5000)
    lik1 <-  -da$minimum
    da <- optim(da$estimate, mag2, z1 = z1, z2 = z2, I3 = I3, control = list(maxit = 10000), method = "BFGS" )
    lik2 <-  -da$value
    while ( lik2 - lik1 > tol) {
      lik1 <- lik2
      da <- optim(da$par, mag2, z1 = z1, z2 = z2, I3 = I3, control = list(maxit = 10000) )
      lik2 <-  -da$value
    }
    da
  }

  suppressWarnings({
    m1 <- Rfast::iag.mle(y1)$mesi[1, ]
    m2 <- Rfast::iag.mle(y2)$mesi[1, ]
    k1 <- sqrt( sum(m1^2) )   ;   k2 <- sqrt( sum(m2^2) )
    m <- n1 * k1 * m1 + n2 * k2 * m2
    ## three starting values for mu: the weighted direction and that of each sample
    starts <- list( m / sqrt( sum(m^2) ), m1 / k1, m2 / k2 )
    mods <- lapply( starts, function(mu)  fit(mu, k1, k2) )
  })
  da <- mods[[ which.min( sapply(mods, function(x) x$value) ) ]]

  theta <- da$par[1]   ;   phi <- da$par[2]
  mu <- c( cos(theta), sin(theta) * cos(phi), sin(theta) * sin(phi) )
  k <- exp( da$par[c(3, 6)] )
  gam <- rbind( da$par[4:5], da$par[7:8] )
  heta <- sqrt( rowSums(gam^2) + 1 ) - 1
  rho <- heta + 1 - sqrt( rowSums(gam^2) )
  psi <- ( 0.5 * atan2( gam[, 2], gam[, 1] ) ) %% pi
  logliks <-  - c( mag(theta, phi, da$par[3:5], z1, I3) + n1 * log(2 * pi),
                   mag(theta, phi, da$par[6:8], z2, I3) + n2 * log(2 * pi) )
  names(k) <- names(rho) <- names(psi) <- rownames(gam) <- c("sample 1", "sample 2")

  list( mu = mu, k = k, rho = rho, psi = psi, gam = gam, loglik = sum(logliks) )
}
