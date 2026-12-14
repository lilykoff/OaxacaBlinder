#' Hadamard matrix of a given order
#'
#' Internal. Builds a Hadamard matrix (entries +1/-1, \code{H \%*\% t(H) == n * I})
#' by the Sylvester construction when \code{n} is a power of 2, or by the Paley
#' type I construction when \code{n - 1} is a prime congruent to 3 mod 4
#' (orders 12, 20, 24, 44, 48, 60, ...).
#'
#' @param n Order; a multiple of 4.
#'
#' @return An \code{n} x \code{n} matrix of +1/-1, or an error if no
#'   construction is available for \code{n}.
hadamard_matrix <- function(n) {
  n <- as.integer(n)
  if (n < 4L || n %% 4L != 0L) {
    stop("Hadamard order should be a multiple of 4")
  }

  is_prime <- function(k) k > 1 && (k < 4 || all(k %% 2:floor(sqrt(k)) != 0))

  # Sylvester: powers of 2
  if (bitwAnd(n, n - 1L) == 0L) {
    H <- matrix(1, 1L, 1L)
    while (nrow(H) < n) H <- rbind(cbind(H, H), cbind(H, -H))
    return(H)
  }

  # Paley I: n = q + 1 with q prime, q = 3 (mod 4)
  q <- n - 1L
  if (is_prime(q) && q %% 4L == 3L) {
    squares <- unique((1:(q - 1L))^2 %% q)
    chi <- function(a) {
      r <- a %% q
      if (r == 0) 0 else if (r %in% squares) 1 else -1
    }
    Q <- outer(0:(q - 1L), 0:(q - 1L), Vectorize(function(i, j) chi(i - j)))
    S <- rbind(c(0, rep(1, q)), cbind(rep(-1, q), Q))
    return(S + diag(n))
  }

  stop("No Hadamard construction available for order ", n)
}

#' Smallest available Hadamard matrix that has a column per stratum
#'
#' Internal. BRR needs one column per stratum plus the all-ones first column,
#' so the order must be at least \code{n_strata + 1}.
#'
#' @param n_strata Number of strata.
#'
#' @return A Hadamard matrix.
hadamard_for_strata <- function(n_strata) {
  n <- 4L * as.integer(ceiling((n_strata + 1) / 4))
  repeat {
    H <- tryCatch(hadamard_matrix(n), error = function(e) NULL)
    if (!is.null(H)) return(H)
    n <- n + 4L
  }
}
