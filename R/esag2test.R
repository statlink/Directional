esag2test <- function(y1, y2, tol = 1e-6) {

  lik0 <- Directional::esag2.mle(y1, y2, tol = 1e-6)$loglik
  lik1 <- Directional::esag.mle(y1, tol = 1e-6)$loglik + Directional::esag.mle(y2, tol = 1e-6)$loglik
  stat <- 2 * lik1 - 2 * lik0
  pvalue <- pchisq(stat, 2, lower.tail = FALSE)

  statistic <- stat  ;   names(statistic) <- "Test statistic"
  parameter <- dim(y1)[2] - 1    ;   names(parameter) <- "df"
  alternative <- "The 2 mean directions differ"
  method <- "Mean direction testing using the ESAG distribution"
  data.name <- c("data ", " groups")
  result <- list( statistic = statistic, parameter = parameter, p.value = pvalue,
                  alternative = alternative, method = method, data.name = data.name )
  class(result) <- "htest"
  return(result)
}









