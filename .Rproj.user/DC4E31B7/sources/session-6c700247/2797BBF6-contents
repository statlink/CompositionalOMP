\name{zadr.gomp}
\alias{zadr.gomp}
\title{
The CR-OMP algorithm using zero adjusted Dirichlet regression
}

\description{
The CR-OMP algorithm using zero adjusted regression.
}

\usage{
zadr.gomp(y, x, sig = 0.05, model = FALSE)
}

\arguments{
\item{y}{
The compositional responses, with zero values.
}
\item{x}{
A matrix with continuous data, where the rows denote the observations and the columns are the variables.
}
\item{sig}{
The significance level to terminate the algorithm, default value is 0.05.
}
\item{model}{
Do you want to return the regression model with the finally selected variables?
}
}

\value{
A list including:
\item{runtime}{
The runtime of the algorithm.
}
\item{pvalue.res}{
A matrix with three columns, the selected variable(s), the log-likelihood
and the p-value(s).
}
\item{ebic.res}{
The same matrix as above but includes only the variables selected using the
extended BIC (eBIC) of Chen and Chen (2012) as an extra filter. The 4rth column
contains the eBIC.
}
}

\references{
Pati Y. C., Rezaiifar R. and Krishnaprasad P. S. (1993). Orthogonal matching pursuit: Recursive function approximation with applications to wavelet decomposition. In Signals, Systems and Computers. 1993 Conference Record of The Twenty-Seventh Asilomar Conference on. IEEE.

Davis G. (1994). Adaptive Nonlinear Approximations. PhD thesis.
http://www.geoffdavis.net/papers/dissertation.pdf

Mallat S. G. and Zhang Z. (1993). Matching pursuits with time-frequency dictionaries. IEEE Transactions on signal processing, 41(12), 3397--3415.
https://www.di.ens.fr/~mallat/papiers/MallatPursuit93.pdf

Tsagris M., Papadovasilakis Z., Lakiotaki K. and Tsamardinos I. (2018). Efficient feature selection on gene expression data: Which algorithm to use? BioRxiv.

Tsagris M., Papadovasilakis Z., Lakiotaki K. and Tsamardinos I. (2022).
The \eqn{\gamma}-OMP algorithm for feature selection with application to gene expression data.
IEEE/ACM Transactions on Computational Biology and Bioinformatics, 19(2): 1214--1224.

Chen J. and Chen Z. (2012). Extended BIC for small-n-large-P sparse GLM.
Statistica Sinica, 22(2): 555--574.

Tsagris M. and Stewart C. (2018). A Dirichlet regression model for compositional data with zeros.
Lobachevskii Journal of Mathematics,39(3): 398--412.
}

\author{
Michail Tsagris

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}
%\note{
%%  ~~further notes~~
%}

\seealso{
\code{\link{cv.zadr.gomp}, \link{areg.gomp} }
}

\examples{
y <- as.matrix(iris[, 1:4])
y[sample(1:150, 15) ] <- 0
y <- y / rowSums(y)
x <- matrix(rnorm(150 * 50), ncol = 50)
mod <- zadr.gomp(y, x)
}

