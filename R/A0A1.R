#' Recurrence classification for a pair of samples
#'
#' @description Classifies a recurrent sample as a recrudescence or a completely
#'   new infection. Provides optional conditional probabilities
#'   \ifelse{html}{\out{A<sub>0</sub>}}{\eqn{A_0}},
#'   \ifelse{html}{\out{A<sub>1</sub>}}{\eqn{A_1}} for downstream analysis.
#'
#' @param smpx,smpy lists containing genetic data for D0 and DR samples. Each
#'   element of the list corresponds to a locus.
#' @param nx,ny complexity of infection for D0 and DR samples.
#' @param afreq a list of population allele frequencies. Each element of the
#'   list corresponds to a locus.
#' @param pdetx,pdety detection probabilities for D0 and DR samples. If a single
#'   value for a sample is provided, the same probability for each locus is
#'   assumed.
#' @param rbg background relatedness. Pairwise infection relatedness level in
#'   population.
#' @param iminor a vector of length 2 indicating indices of minor strains in two
#'   samples. 1 refers to a possibly recrudescent strain, 0 to unknown (any
#'   strain can be minor).
#' @param pfalse adjustment for possible false positive alleles allowing for
#'   missingness when the number of unique alleles at a locus is greater than or
#'   equal to COI. Usually a small value.
#' @param aflog log of population allele frequencies.
#' @param lgam,lnum \code{lgamma(1:x)} and \code{log(1:x)} where \code{x} is
#'   large enough to accommodate \code{nx, ny}.
#' @param bcoef binomial coefficients, a lower triangular matrix.
#' @param ld leading dimension for \code{bcoef}.
#'
#' @return A named list of length 2 containing:
#'   * Recurrence classification (1 for recrudescence, 0 for no recrudescence, NA if there are any zero allele frequencies for present alleles);
#'   * \ifelse{html}{\out{log(A<sub>0</sub>), log(A<sub>1</sub>)}}{\eqn{log(A_0), log(A_1)}}
#'
#' @examples
#'
#' @export
#' @useDynLib asterTES
#'
A0A1 <- function(smpx, smpy, nx, ny, afreq, pdetx, pdety, rbg, pfalse = 1e-3,
                 iminor =  c(1, 1), aflog = NULL, lgam = NULL, lnum = NULL,
                 bcoef = NULL, ld = NULL) {

  nloc <- length(afreq)
  if (length(pdetx) == 1) {
    pdetx <- rep(pdetx, nloc)
  }
  if (length(pdety) == 1) {
    pdety <- rep(pdety, nloc)
  }
  if (length(pdetx) < nloc || length(pdety) < nloc) {
    stop("length of pdet doesn't match the number of loci")
  }

  a0a1 <- .Call("A0A1", smpx, smpy, nx, ny, afreq, aflog, pdetx, pdety, rbg,
                pfalse, iminor, lgam, lnum, bcoef, ld, PACKAGE = "asterTES")
  return(list(recrud = a0a1[1] < a0a1[2], cond_prob = a0a1))
}

#' \ifelse{html}{\out{A<sub>0</sub>}}{\eqn{A_0}},
#' \ifelse{html}{\out{A<sub>1</sub>}}{\eqn{A_1}} for a locus
#'
#' @description Calculates conditional probabilities
#'   \ifelse{html}{\out{P(U<sub>x, l</sub>, U<sub>y, l</sub> | R =
#'   0)}}{\eqn{P(U_{x, l}, U_{y, l} | R = 0)}} and
#'   \ifelse{html}{\out{P(U<sub>x,l</sub>, U<sub>y, l</sub> | R =
#'   1)}}{\eqn{P(U_{x, l}, U_{y, l} | R = 1)}} of detected unique alleles at a
#'   single locus for various missingness scenarios.
#'
#' @param Ux,Uy sets of unique alleles for D0 and DR samples at a given locus.
#'   Vectors of unique indices corresponding to ordered probabilities in
#'   \code{prob}.
#' @param prob a vector of population allele frequencies at a given locus.
#' @param plog \code{log(prob)}.
#' @param pdetx,pdety detection probabilities for D0 and DR samples.
#' @inheritParams A0A1
#'
#' @return \ifelse{html}{\out{log(A<sub>0</sub>),
#'   log(A<sub>1</sub>)}}{\eqn{log(A_0), log(A_1)}} for various combinations of
#'   missingness determined by \code{iminor}.
#'
#' @examples
#'
#' @export
#'
A0A1loc <- function(Ux, Uy, nx, ny, prob, pdetx, pdety, rbg, pfalse = 1e-3,
                    iminor = c(1, 1), plog = NULL, lgam = NULL, lnum = NULL,
                    bcoef = NULL, ld = NULL) {
  if (max(nx, length(Ux)) == 1) iminor[1] <- 1
  if (max(ny, length(Uy)) == 1) iminor[2] <- 1

  res <- .Call("A0A1locR", Ux, Uy, nx, ny, prob, plog, pdetx, pdety, rbg,
               pfalse, iminor, lgam, lnum, bcoef, ld, PACKAGE = "asterTES")
  types <- c("ee", "eg", "ge", "gg")
  if (all(iminor == c(1, 1))) {
    tp <- types[1]
  } else if (all(iminor == c(1, 0))) {
    tp <- types[c(1, 2)]
  } else if (all(iminor == c(0, 1))) {
    tp <- types[c(1, 3)]
  } else if (all(iminor == c(0, 0))) {
    tp <- types
  }
  names <- c(paste0("a0", tp), paste0("a1", tp))
  res <- matrix(res, ncol = 1, dimnames = list(names, NULL))
  return(res)
}

#' \ifelse{html}{\out{P<sub>xy</sub><sup>(1)</sup>(U<sub>x</sub>, U<sub>y</sub>,
#' n<sub>x</sub>, n<sub>y</sub>)}}{\eqn{P_{xy}^{(1)}(U_x, U_y, n_x, n_y)}}
#'
#' Calculates the value of a function.
#'
#' @inheritParams A0A1loc
#'
#' @return A value of the function.
#'
#' @examples
#'
#' @export
#'
Pxy1 <- function(Ux, Uy, nx, ny, prob, plog = NULL, bcoef = NULL, ld = NULL) {
  .Call("Pxy1R", Ux, Uy, nx, ny, prob, plog, bcoef, ld, PACKAGE = "asterTES")
}

#' \ifelse{html}{\out{P<sub>u</sub>(U, n)}}{\eqn{P_u(U, n)}}
#'
#' \code{Puie} uses an inclusion-exclusion approach, \code{Pums} uses multisets,
#' \code{Pugf0} uses a generating function approach, and \code{Pugf} is a
#' scalable numerically stable version of \code{Pugf0} that uses a precalculated
#' binomial coefficient table. \code{PuUn} uses \code{Pugf} after handling
#' special cases.
#'
#' @param U a set of indices of unique alleles in a sample at a locus. The
#'   indices should not be repeated.
#' @param n a number of strains to which alleles are allocated.
#' @inheritParams A0A1loc
#'
#' @return The value of the function.
#'
#' @examples
#'
#' @rdname PuUn
#' @export
#'
PuUn <- function(U, n, prob, bcoef = NULL, ld = NULL) {
  .Call("PuUnR", U, n, prob, bcoef, ld, PACKAGE = "asterTES")
}

#' @rdname PuUn
#' @export
#'
Pugf <- function(U, n, prob, bcoef = NULL, ld = NULL) {
  .Call("PugfR", U, n, prob, bcoef, ld, PACKAGE = "asterTES")
}

#' @rdname PuUn
#' @export
#'
Puie <- function(U, n, prob) {
  .Call("PuieR", U, n, prob, PACKAGE = "asterTES")
}

#' @rdname PuUn
#' @export
#'
Pums <- function(U, n, prob, plog = NULL, lgam = NULL, lnum = NULL) {
  .Call("PumsR", U, n, prob, plog, lgam, lnum, PACKAGE = "asterTES")
}

#' @rdname PuUn
#' @export
#'
Pugf0 <- function(U, n, prob, plog = NULL, lgam = NULL) {
  .Call("Pugf0R", U, n, prob, plog, lgam, PACKAGE = "asterTES")
}

#' Binomial coefficients with Pascal's rule
#'
#' @param n the largest value of \code{n} in \code{n choose k} for which the
#'   matrix is built
#'
#' @return A lower triangular column-major matrix with \code{n + 1} by \code{n +
#'   1} dimensions. The values start from 0.
#'
#' @examples
#'
#' @export
#'
pascal <- function(n) {
  res <- .Call("pascalR", n, PACKAGE = "asterTES")
  bcoef <- matrix(res, n + 1, dimnames = list(n = 0:n, k = 0:n))
  return(bcoef)
}
