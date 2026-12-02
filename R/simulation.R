# Fission: flip each node pair with probability eps; A1 is the training network and At its debiased version.
fcv_fission <- function(A, eps, directed = FALSE) {
  A <- as.matrix(A)
  n <- nrow(A)
  stopifnot(n == ncol(A), all(A == 0 | A == 1), length(eps) == 1, eps > 0, eps < 0.5)
  if (directed) {
    W <- matrix(rbinom(n * n, 1, eps), n, n)
  } else {
    stopifnot(isSymmetric(unname(A)), all(diag(A) == 0))
    W <- matrix(0, n, n)
    W[upper.tri(W)] <- rbinom(n * (n - 1) / 2, 1, eps)
    W <- W + t(W)
  }
  A1 <- A + W - 2 * A * W
  At <- (A1 - eps) / (1 - 2 * eps)
  if (!directed) diag(At) <- 0
  list(A1 = A1, At = At)
}

fcv_cond_prob <- function(m, a, eps) {
  odds <- ((eps / (1 - eps))^c(-1, 1))[a + 1]
  m / (m + (1 - m) * odds)
}

fcv_loss <- function(a, p2, type = c("SSE", "Dev")) {
  type <- match.arg(type)
  if (type == "SSE") {
    sum((a - p2)^2)
  } else {
    -sum(a * log(p2) + (1 - a) * log1p(-p2))
  }
}

fcv_mode <- function(x) {
  tb <- table(x)
  if (length(tb) == 0) return(NA_integer_)
  as.integer(names(tb)[which.max(tb)])
}

fcv_top_eigen <- function(S, Kmax) {
  n <- nrow(S)
  e <- NULL
  if (Kmax < n - 1) {
    e <- tryCatch(suppressWarnings(RSpectra::eigs_sym(S, k = Kmax, which = "LM")),
                  error = function(err) NULL)
  }
  if (is.null(e) || length(e$values) < Kmax) e <- eigen(S, symmetric = TRUE)
  o <- order(abs(e$values), decreasing = TRUE)[seq_len(Kmax)]
  list(values = e$values[o], vectors = e$vectors[, o, drop = FALSE])
}

fcv_top_svd <- function(S, Kmax) {
  n <- nrow(S)
  e <- NULL
  if (Kmax < n - 1) {
    e <- tryCatch(suppressWarnings(RSpectra::svds(S, k = Kmax)), error = function(err) NULL)
  }
  if (is.null(e) || length(e$d) < Kmax) e <- svd(S, nu = Kmax, nv = Kmax)
  o <- order(e$d, decreasing = TRUE)[seq_len(Kmax)]
  list(d = e$d[o], u = e$u[, o, drop = FALSE], v = e$v[, o, drop = FALSE])
}

# SBM: select the number of communities.
fcv_sbm <- function(A, eps, Kmax, N = 5, delta = nrow(A)^-3) {
  A <- as.matrix(A)
  n <- nrow(A)
  stopifnot(Kmax >= 1, Kmax < n, N >= 1, length(delta) >= 1, all(delta > 0), all(delta < 0.5))
  if (is.null(names(delta))) names(delta) <- vapply(delta, format, "", digits = 3)
  nd <- length(delta)
  ut <- upper.tri(A)
  a <- A[ut]
  ri <- row(A)[ut]
  ci <- col(A)[ut]
  Lsse <- matrix(Inf, N, Kmax)
  Ldev <- array(Inf, c(N, Kmax, nd), dimnames = list(NULL, NULL, names(delta)))

  for (b in seq_len(N)) {
    fis <- fcv_fission(A, eps)
    code <- as.integer(2 * fis$A1[ut] + a)
    U <- fcv_top_eigen(fis$At, Kmax)$vectors

    for (k in seq_len(Kmax)) {
      if (k == 1) {
        cl <- rep(1L, n)
      } else {
        km <- tryCatch(
          suppressWarnings(kmeans(U[, 1:k, drop = FALSE], centers = k,
                                  nstart = 30, iter.max = 30)),
          error = function(e) NULL)
        if (is.null(km)) next
        cl <- km$cluster
      }

      Z <- matrix(0, n, k)
      Z[cbind(seq_len(n), cl)] <- 1
      nk <- colSums(Z)
      cnt <- outer(nk, nk) - diag(nk, k)
      B <- crossprod(Z, fis$At %*% Z) / pmax(cnt, 1)

      Nc <- array(tabulate(cl[ri] + k * (cl[ci] - 1L) + (k * k) * code, nbins = 4L * k * k),
                  c(k, k, 4L))

      Bc <- pmin(pmax(B, 0), 1)
      p0 <- fcv_cond_prob(Bc, 0, eps)
      p1 <- fcv_cond_prob(Bc, 1, eps)
      Lsse[b, k] <- sum(Nc[, , 1] * p0^2 + Nc[, , 2] * (1 - p0)^2 +
                        Nc[, , 3] * p1^2 + Nc[, , 4] * (1 - p1)^2)

      for (d in seq_len(nd)) {
        dl <- delta[[d]]
        Bc <- pmin(pmax(B, dl), 1 - dl)
        p0 <- fcv_cond_prob(Bc, 0, eps)
        p1 <- fcv_cond_prob(Bc, 1, eps)
        Ldev[b, k, d] <- -sum(Nc[, , 1] * log1p(-p0) + Nc[, , 2] * log(p0) +
                              Nc[, , 3] * log1p(-p1) + Nc[, , 4] * log(p1))
      }
    }
  }

  Kb <- list(SSE = apply(Lsse, 1, which.min),
             Dev = matrix(vapply(seq_len(nd), function(d)
                                   apply(matrix(Ldev[, , d], N, Kmax), 1, which.min), integer(N)),
                          N, nd, dimnames = list(NULL, names(delta))))
  list(K = list(SSE = fcv_mode(Kb$SSE), Dev = apply(Kb$Dev, 2, fcv_mode)),
       Kb = Kb, loss = list(SSE = Lsse, Dev = Ldev), delta = delta)
}

# RDPG: select the rank of the edge probability matrix.
fcv_rank <- function(A, eps, Kmax, N = 5, delta = 0, directed = FALSE) {
  A <- as.matrix(A)
  n <- nrow(A)
  stopifnot(Kmax >= 1, Kmax < n, N >= 1, length(delta) == 1, delta >= 0, delta < 0.5)
  ut <- if (directed) matrix(TRUE, n, n) else upper.tri(A)
  a <- A[ut]
  L <- matrix(0, N, Kmax)

  for (b in seq_len(N)) {
    fis <- fcv_fission(A, eps, directed)
    a1 <- fis$A1[ut]
    if (directed) {
      E <- fcv_top_svd(fis$At, Kmax)
      comp <- function(k) E$d[k] * tcrossprod(E$u[, k], E$v[, k])
    } else {
      E <- fcv_top_eigen(fis$At, Kmax)
      comp <- function(k) E$values[k] * tcrossprod(E$vectors[, k])
    }
    M <- matrix(0, n, n)

    for (k in seq_len(Kmax)) {
      M <- M + comp(k)
      m <- pmin(pmax(M[ut], delta), 1 - delta)
      L[b, k] <- fcv_loss(a, fcv_cond_prob(m, a1, eps), "SSE")
    }
  }

  Kb <- apply(L, 1, which.min)
  list(K = fcv_mode(Kb), Kb = Kb, loss = L)
}

lem_fit <- function(Y, e, k, alpha = 4, theta0, miss = NULL, tol = 1e-6, maxit = 500) {
  n <- nrow(Y)
  stopifnot(e >= 0, e < 0.5, k >= 1, k <= n, alpha > 0, maxit >= 1)
  y0 <- 1 - Y
  c4 <- 4 * (1 - 2 * e)
  dg <- seq(1, n * n, by = n + 1)
  drop <- c(dg, miss)
  loglik <- function(d) {
    L <- log(abs(d))
    (sum(L) - sum(L[drop])) / 2
  }
  Theta <- pmin(pmax(theta0, -alpha), alpha)
  s <- plogis(Theta)
  d <- e + (1 - 2 * e) * s - y0
  ll <- loglik(d)
  trace <- ll
  converged <- FALSE
  clipped <- 0

  for (it in seq_len(maxit)) {
    G <- c4 * s * (1 - s) / d
    G[drop] <- 0
    E <- fcv_top_eigen(Theta + G, k)
    Theta <- tcrossprod(E$vectors * rep(E$values, each = n), E$vectors)
    out <- which(abs(Theta) > alpha)
    clipped <- (length(out) - sum(abs(Theta[dg]) > alpha)) / (n * (n - 1))
    Theta[out] <- alpha * sign(Theta[out])
    s <- plogis(Theta)
    d <- e + (1 - 2 * e) * s - y0
    ll_new <- loglik(d)
    trace <- c(trace, ll_new)
    done <- abs(ll_new - ll) <= tol * abs(ll)
    ll <- ll_new
    if (done) {
      converged <- TRUE
      break
    }
  }
  list(Theta = Theta, loglik = ll, iter = it, converged = converged, clipped = clipped,
       trace = trace)
}

# LEM: select the rank of the edge log odds matrix.
fcv_lem <- function(A, eps, Kmax, N = 5, alpha = 4, tol = 1e-6, maxit = 500) {
  A <- as.matrix(A)
  n <- nrow(A)
  stopifnot(Kmax >= 1, Kmax < n, N >= 1)
  ut <- upper.tri(A)
  a <- A[ut]
  lo <- plogis(-alpha)
  shift <- log((1 - eps) / eps)
  Lsse <- Ldev <- iter <- clip <- matrix(NA_real_, N, Kmax)
  time <- numeric(N)

  for (b in seq_len(N)) {
    t0 <- proc.time()[["elapsed"]]
    fis <- fcv_fission(A, eps)
    a1 <- fis$A1[ut]
    E <- fcv_top_eigen(fis$At, Kmax)
    M <- matrix(0, n, n)
    for (k in seq_len(Kmax)) {
      M <- M + E$values[k] * tcrossprod(E$vectors[, k])
      fit <- lem_fit(fis$A1, eps, k, alpha, qlogis(pmin(pmax(M, lo), 1 - lo)),
                     tol = tol, maxit = maxit)
      p2 <- plogis(fit$Theta[ut] + (2 * a1 - 1) * shift)
      Lsse[b, k] <- fcv_loss(a, p2, "SSE")
      Ldev[b, k] <- fcv_loss(a, p2, "Dev")
      iter[b, k] <- fit$iter
      clip[b, k] <- fit$clipped
    }
    time[b] <- proc.time()[["elapsed"]] - t0
  }

  Kb <- cbind(SSE = apply(Lsse, 1, which.min), Dev = apply(Ldev, 1, which.min))
  list(K = c(SSE = fcv_mode(Kb[, "SSE"]), Dev = fcv_mode(Kb[, "Dev"])), Kb = Kb,
       loss = list(SSE = Lsse, Dev = Ldev), iter = iter, clipped = clip, time = time)
}
