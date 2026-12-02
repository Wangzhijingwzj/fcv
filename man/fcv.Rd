\name{fcv}
\alias{fcv}
\title{Select a Community Number or Latent Rank by Fission Cross-Validation}
\description{
Selects the number of communities or the latent rank for an undirected
binary network. 
}
\usage{
fcv(A, model = c("sbm", "rdpg", "lem"), Kmax, eps = 0.05, N = 5L,
    delta = NULL, alpha = 4, tol = 1e-6, maxit = 500L)
}
\arguments{
  \item{A}{Symmetric 0/1 adjacency matrix with at least two nodes, zero
    diagonal, and no missing values.}
  \item{model}{Use \code{"sbm"} for the community count in a stochastic
    block model, \code{"rdpg"} for the rank of the edge probability matrix
    in a random dot product graph, or \code{"lem"} for the rank of the
    edge log odds matrix in a latent eigenmodel.}
  \item{Kmax}{Largest candidate. Candidates run from 1 through \code{Kmax},
    which must be smaller than the number of nodes.}
  \item{eps}{Probability of flipping an unordered node pair in a fission,
    strictly between 0 and 0.5.}
  \item{N}{Positive integer number of independent fissions.}
  \item{delta}{Lower probability bound for SBM log loss or RDPG squared
    error. The upper bound is \code{1 - delta}. Defaults are
    \code{nrow(A)^-3} for SBM and zero for RDPG. Values must be below
    0.5 and positive for SBM or nonnegative for RDPG. Leave \code{NULL}
    for LEM.}
  \item{alpha}{Positive bound on the absolute fitted log odds for LEM.}
  \item{tol}{Positive stopping tolerance for the LEM solver, applied to the
    relative change in the training log likelihood.}
  \item{maxit}{Maximum iterations per LEM candidate and fission.}
}
\details{
Each fission votes for the candidate with the lowest loss. The most
frequent choice wins. Ties at either step favor the smaller candidate.
\code{SSE} sums squared prediction errors. \code{Dev} is the Bernoulli
negative log likelihood without a factor of two. SBM and LEM return both
criteria, and RDPG returns \code{SSE}.
}
\value{
A named list with the following entries.
\item{selected}{One final selection per loss.}
\item{split_selected}{Winning candidates, with one row per fission and
  one column per loss.}
\item{loss}{One matrix per loss, with fissions in rows and candidate
  values in columns.}
\item{diagnostics}{Included for the LEM. The \code{iter} and
  \code{clipped} matrices give, for each fission and rank, the number of
  iterations and the share of off-diagonal entries clipped in the last
  iteration. An iteration count below \code{maxit} means the tolerance
  was reached.}
}
\examples{
set.seed(1)
z <- rep(1:3, each = 50)
P <- ifelse(outer(z, z, "=="), 0.5, 0.1)
A <- matrix(0, 150, 150)
A[upper.tri(A)] <- rbinom(150 * 149 / 2, 1, P[upper.tri(P)])
A <- A + t(A)
fcv(A, "sbm", Kmax = 6)$selected
}
\keyword{models}
