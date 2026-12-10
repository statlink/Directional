vec <- function(x, n = 1, deg = 90) {
  ## x is a vector (normalised inside), n the number of vectors to generate,
  ## deg the angle, in degrees, between x and the generated vectors
  x <- as.vector(x)
  x <- x / sqrt( sum(x^2) )
  p <- length(x)
  deg <- abs(deg) %% 360
  if ( deg > 180 )  deg <- 360 - deg
  theta <- deg * pi / 180
  z <- matrix( rnorm(n * p), n, p )
  pr <- as.vector( z %*% x )             ## projections of z on x
  u <- z - outer(pr, x)                  ## remove the component along x
  u <- u / sqrt( rowSums(u^2) )
  mat <- cos(theta) * matrix(x, n, p, byrow = TRUE) + sin(theta) * u
  crit <- acos( pmin(1, pmax(-1, as.vector(mat %*% x))) ) * 180 / pi
  list( crit = crit, mat = mat )
}

