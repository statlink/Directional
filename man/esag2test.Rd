\name{Two sample location test for spherical data}
\alias{esag2test}
\alias{esag2.mle}

\title{
Two sample location test for spherical data
}

\description{
Two sample location test for spherical data.
}

\usage{
esag2test(y1, y2)
esag2.mle(y1, y2, tol = 1e-6)
}

\arguments{
\item{y1}{
A matrix with the data in Euclidean coordinates, i.e. unit vectors.
}
\item{y2}{
A matrix with the data in Euclidean coordinates, i.e. unit vectors.
}
\item{tol}{
The tolerance value at which to terminate the iterations.
}
}

\details{
A log-likelihood ratio based test for the equality of two mean directions, assuming
that the data in each group follow the ellipticall symmetric angular Gaussian (ESAG)
distribution.

The function esag2.mle estimate the common mean direction of the two groups assuming
unequal concentration parameters. This function is used the compute the log-likelihood
under the null hypothesis.
}

\value{
The result of the esag2test() function is an "htest"class object. It returns
a list including:
\item{statistic}{
The test statistic value.
}
\item{parameter}{
The degree(s) of freedom of the test.
}
\item{p.value}{
The p-value of the test.
}
\item{alternative}{
A character with the alternative hypothesis.
}
\item{method}{
A character with the test used.
}
\item{data.name}{
A character vector with two elements.
}

The result of the esag2.mle() is a list including:
\item{mu}{
The common mean direction parameter, for both samples, under the null hypothesis.
}
\item{k}{
The concentration parameter (assuming the ESAG distribution) of both groups,
asusming a common mean direction.
}
\item{rho}{
The eigenvalue parameter (assuming the ESAG distribution) of both groups,
asusming a common mean direction.
}
\item{psi}{
The \eqn{\psi} angle (assuming the ESAG distribution) of both groups,
asusming a common mean direction.
}
\item{gamma}{
The \eqn{\gamma} vector (assuming the ESAG distribution) of both groups,
asusming a common mean direction.
}
\item{loglik}{
The log-likelihood of the whole sample, asusming a common mean direction.
}
}

\references{
Tsagris M., Papastamoulis P. and Kato S. (2025). Directional data analysis
using the spherical Cauchy and the Poisson kernel-based distribution.
Statistics and Computing, 35:51.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}
%\note{
%%  ~~further notes~~
%}

\seealso{
\code{\link{spcauchy2test}, \link{het.aov}
}
}

\examples{
m <- colMeans( as.matrix( iris[, 1:3] ) )
m <- m / sqrt(sum(m^2) )
y1 <- resag(40, 3 * m, c(2, -1) )
y2 <- resag(50, 3 * m, c(-1, 2) )
esag2test(y1, y2)
}


