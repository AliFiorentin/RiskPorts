## =============================================================================
## 19_clima_diario.R -- daily weather series recovered from the call-level aggregates
##
## Each weather variable of baserisk1.dta is a function of the window from the day of
## arrival to the day of unberthing (both included): a sum for rainfall, a daily mean for
## the others. With C the cumulative series, a call gives C[b] - C[a-1] (sum) or that
## difference divided by the number of days (mean). The overlapping windows of the calls
## identify C, hence the daily values, wherever consecutive days are linked by windows.
## The system is solved by iteratively reweighted least squares (L1), so that the few
## windows with missing station days do not contaminate the others.
##
## Run from the repository root:  Rscript scripts/revision/19_clima_diario.R
## Output: data/clima_diario.csv, results/clima_diario_validacao.csv
## =============================================================================
lib <- Sys.getenv("R_LIBS_USER"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({library(haven); library(Matrix)})
set.seed(20260101)

d <- as.data.frame(read_dta("data/baserisk1.dta"))
A <- as.Date(d$chegada, "%d/%m/%Y"); B <- as.Date(d$desatrac, "%d/%m/%Y")
o <- as.Date("2017-06-01")            # a handful of calls have implausible arrival dates (2008, 2015)
ok <- !is.na(A) & !is.na(B) & A >= o & B >= A
a <- as.integer(A - o) + 1L; b <- as.integer(B - o) + 2L      # nodes: window = C[b] - C[a]
N <- max(b[ok])
SUMS <- c("mm_joiville", "mm_barra", "mm_itapoa_e")
VARS <- c(SUMS, "umid_joiville", "vmax_joiville", "umid_barra", "vmax_barra",
          "umid_itapoa", "vmax_itapoa", "hs_medEst")

comps <- function(i, j) {             # connected components of the window graph
  lab <- seq_len(N)
  repeat { m <- pmin(lab[i], lab[j]); new <- lab
    x <- tapply(c(m, m), c(i, j), min); k <- as.integer(names(x)); new[k] <- pmin(new[k], x)
    if (identical(new, lab)) return(lab); lab <- new }
}
solve_c <- function(i, j, y, w, iter = 15) {   # y = C[j] - C[i], measured with weight w
  lab <- comps(i, j); free <- which(seq_len(N) != lab)          # one grounded node per component
  M <- sparseMatrix(rep(seq_along(i), 2), c(j, i), x = c(w, -w), dims = c(length(i), N))[, free]
  rw <- rep(1, length(i)); C <- numeric(N)
  for (it in seq_len(iter)) {
    C[free] <- as.numeric(solve(crossprod(M * sqrt(rw)), crossprod(M, rw * w * y)))
    rw <- 1 / pmax(abs((C[j] - C[i] - y) * w), 1e-3)
  }
  list(C = C, lab = lab)
}

out <- data.frame(date = o + seq_len(N - 1) - 1); val <- list()
for (v in VARS) {
  k <- which(ok & !is.na(d[[v]])); i <- a[k]; j <- b[k]; L <- j - i
  sm <- v %in% SUMS; y <- if (sm) d[[v]][k] else d[[v]][k] * L; w <- if (sm) rep(1, length(k)) else 1 / L
  s <- solve_c(i, j, y, w)
  x <- diff(s$C); x[s$lab[-N] != s$lab[-1]] <- NA
  if (sm) x[x < 0 & x > -0.05] <- 0                             # rounding
  lim <- if (grepl("umid", v)) c(0, 100.01) else c(0, 400)
  x[!is.na(x) & (x < lim[1] | x > lim[2])] <- NA
  out[[v]] <- round(x, 4)
  ## validation: 10% of the distinct windows left out and predicted from the others
  key <- paste(i, j); h <- key %in% sample(unique(key), round(.1 * length(unique(key))))
  sh <- solve_c(i[!h], j[!h], y[!h], w[!h]); con <- h & sh$lab[i] == sh$lab[j]
  e <- ((sh$C[j] - sh$C[i] - y) * w)[con]; r <- ((s$C[j] - s$C[i] - y) * w)
  z <- (y * w)[con]; tol <- if (sm) 0.05 else 0.02
  val[[v]] <- data.frame(variable = v, windows = length(k), days_recovered_2018_21 = mean(!is.na(x[out$date >= "2018-01-01"])),
    fit_exact = mean(abs(r) < tol), holdout_n = sum(con), holdout_exact = mean(abs(e) < tol),
    holdout_median_abs_error = median(abs(e)), holdout_spearman = cor(z, z + e, method = "spearman"))
}
write.csv(out, "data/clima_diario.csv", row.names = FALSE)
V <- do.call(rbind, val); write.csv(V, "results/clima_diario_validacao.csv", row.names = FALSE)
print(format(V, digits = 3), row.names = FALSE)
