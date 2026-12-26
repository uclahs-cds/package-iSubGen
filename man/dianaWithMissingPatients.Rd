\name{dianaWithMissingPatients}
\alias{dianaWithMissingPatients}
\title{Divisive hierarchical clustering with missing patients}
\description{Cluster patients from a distance matrix while excluding patients with missing pairwise distances}
\usage{
dianaWithMissingPatients(dist, k);
}
\arguments{
  \item{dist}{distance matrix or \code{dist} object comparing patients}
  \item{k}{number of clusters to cut the dendrogram into}
}
\value{
  A numeric vector of cluster assignments of length equal to the number of patients, with \code{NA} for patients excluded due to missing distances or when fewer than \code{k} non-missing patients remain.
}
\author{Natalie Fox}
\examples{
mat <- rbind(
  c(0, 0, 0),
  c(0.1, 0.1, 0.1),
  c(NA, NA, NA),
  c(10, 10, 10),
  c(10.1, 10.1, 10.1)
  );
dianaWithMissingPatients(dist(mat), k = 2);
}
