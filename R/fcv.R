fcv <- function(A, model = c("sbm", "rdpg", "lem"), Kmax, eps = 0.05,
                N = 5L, delta = NULL, alpha = 4, tol = 1e-6, maxit = 500L) {
  model <- match.arg(model)
  if (!is.matrix(A) || !(is.numeric(A) || is.logical(A)) || is.complex(A) ||
      nrow(A) != ncol(A) || nrow(A) < 2L) {
    stop("A must be a square numeric or logical matrix with at least two nodes.")
  }
  if (anyNA(A) || !all(A == 0 | A == 1) || any(diag(A) != 0) ||
      !isSymmetric(unname(A), tol = 0)) {
    stop("A must contain only 0 and 1, be symmetric, and have a zero diagonal.")
  }
  if (missing(Kmax)) stop("Supply Kmax, the largest candidate to compare.")
  Kmax <- fcv_integer(Kmax, "Kmax", nrow(A) - 1L)
  N <- fcv_integer(N, "N")
  if (!fcv_scalar(eps) || eps <= 0 || eps >= 0.5) {
    stop("eps must be strictly between 0 and 0.5.")
  }

  if (model == "lem") {
    if (!is.null(delta)) stop("The LEM uses alpha instead of delta.")
    if (!fcv_scalar(alpha) || alpha <= 0) stop("alpha must be positive.")
    if (!fcv_scalar(tol) || tol <= 0) stop("tol must be positive.")
    maxit <- fcv_integer(maxit, "maxit")
    fit <- fcv_lem(A, eps, Kmax, N, alpha, tol, maxit)
    loss <- fit$loss
  } else {
    is_sbm <- model == "sbm"
    if (is.null(delta)) delta <- if (is_sbm) nrow(A)^-3 else 0
    if (!fcv_scalar(delta) || delta < 0 || delta >= 0.5 || (is_sbm && delta == 0)) {
      stop(if (is_sbm) "SBM delta must be strictly between 0 and 0.5."
           else "RDPG delta must be at least 0 and strictly below 0.5.")
    }
    if (is_sbm) {
      fit <- fcv_sbm(A, eps, Kmax, N, delta)
      loss <- list(SSE = fit$loss$SSE, Dev = matrix(fit$loss$Dev[, , 1], N, Kmax))
    } else {
      loss <- list(SSE = fcv_rank(A, eps, Kmax, N, delta)$loss)
    }
  }

  labels <- list(split = seq_len(N), k = seq_len(Kmax))
  loss <- lapply(loss, function(x) {
    dimnames(x) <- labels
    x
  })
  votes <- do.call(cbind, lapply(loss, function(x) apply(x, 1L, which.min)))
  selected <- apply(votes, 2L, fcv_mode)
  result <- list(selected = selected, split_selected = votes, loss = loss)
  if (model == "lem") result$diagnostics <- fit[c("iter", "clipped")]
  result
}

fcv_scalar <- function(x) {
  is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
    length(x) == 1L && is.finite(x)
}

fcv_integer <- function(x, name, upper = .Machine$integer.max) {
  if (!fcv_scalar(x) || x < 1 || x > upper || x != floor(x)) {
    stop(name, " must be an integer between 1 and ", upper, ".")
  }
  as.integer(x)
}

