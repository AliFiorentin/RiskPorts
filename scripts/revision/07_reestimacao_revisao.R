## =============================================================================
## 07_reestimacao_revisao.R -- R/MatchIt counterpart of 06_reestimacao_revisao.py
##
## Part 1  replicates the paper's specification (script 01) and reports the
##         parada coefficient for the general, public and private samples.
## Part 2  re-estimates with the referee-driven design: ex-ante PS (year, quarter,
##         terminal, expected stay, weather), exact matching on terminal x expected-
##         stay tercile, caliper 0.2 sd, estimands A (total) and B (conditional).
## Part 3  Rosenbaum bounds (treated - control), original and corrected orientation.
##
## Run from the repository root:  Rscript scripts/revision/07_reestimacao_revisao.R
## Output: results/reestimacao_R/ (main) or results/reestimacao_R_<variant>/ for the options below; needs script 19 first.
## =============================================================================

lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({
  library(haven); library(dplyr); library(MatchIt)
  library(sandwich); library(lmtest)
})
set.seed(20260101)

root <- if (file.exists("data/baserisk1.dta")) "." else ".."
## RP_SINGLE_CALL=1: sensitivity restricted to vessels with a single call in 2018-2021 -> results/reestimacao_R_single.
single <- Sys.getenv("RP_SINGLE_CALL") == "1"
psnowx <- Sys.getenv("RP_PS_NOWX") == "1"   # referee 2.4: propensity score without any weather of the stay (same matching sample) -> reestimacao_R_psnowx
## RP_WINDOW: window over which the weather of a call is measured (daily series of script 19). Default "0:2": arrival day and
## the two following days, the same length for every call and therefore not affected by the stoppage (referee 2, round 2).
## s:e = other fixed windows in days from arrival; "exp" = arrival to arrival + expected stay; "stay" = the window of round 1
## (arrival to unberthing); "bs:e" = days from berthing (arrival + waiting time, arrival hour unknown: noon assumed, or the
## earliest/latest possible day with RP_BERTH_DAY=lo/hi). RP_RATIO: controls per treated vessel (default 1). With a fixed window, year, quarter and cluster follow the arrival date.
win <- Sys.getenv("RP_WINDOW", "0:2"); fixed <- win != "stay"; bday <- Sys.getenv("RP_BERTH_DAY", "noon")
ratio <- as.integer(Sys.getenv("RP_RATIO", "1"))   # controls per treated vessel (1 = main) -> reestimacao_R_..._k<ratio>
suf <- c(if (win != "0:2") paste0("win_", gsub(":", "_", gsub("-", "m", win))), if (bday != "noon") bday, if (ratio != 1L) paste0("k", ratio), if (psnowx) "psnowx", if (single) "single")
out  <- file.path(root, "results", paste(c("reestimacao_R", suf), collapse = "_"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

raw <- as.data.frame(read_dta(file.path(root, "data", "baserisk1.dta")))
d0  <- subset(raw, ano >= 2018)
if (single) {
  d0 <- subset(d0, !is.na(imo))
  d0 <- d0[ave(seq_len(nrow(d0)), d0$imo, FUN = length) == 1, ]
  cat("SINGLE-CALL sample:", nrow(d0), "calls; flagged:", sum(d0$parada), "\n")
}
d0$movimentacao2 <- d0$movimentacao^2
for (v in c("mm_joiville", "umid_joiville", "vmax_joiville", "mm_barra", "umid_barra",
            "vmax_barra", "umid_itapoa", "vmax_itapoa", "mm_itapoa_e", "hs_medEst"))
  d0[[paste0(v, "2")]] <- d0[[v]]^2

OUTCOMES <- c("t_atracado", "t_atrac", "t_inicioop", "t_operac", "t_desatrac", "t_estadia")
stars <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .10, "*", ""))))

res <- list()
add <- function(spec, sample, y, m, vc, n, term = "parada") {
  ct <- tryCatch(coeftest(m, vcov. = vc), error = function(e) NULL)
  if (is.null(ct) || !(term %in% rownames(ct))) return(invisible())
  res[[length(res) + 1]] <<- data.frame(spec = spec, sample = sample, outcome = y,
    coef = ct[term, 1], se = ct[term, 2], p = ct[term, 4], n = n)
}

## -----------------------------------------------------------------------------
## Part 1 -- original specification (same as scripts/revision/01_matching_psm.R)
## -----------------------------------------------------------------------------
f_ps0 <- parada ~ movimentacao + movimentacao2 + terminais +
  d_carga1 + d_carga2 + d_carga3 + d_carga4 + p_publico
m0 <- matchit(f_ps0, data = d0, method = "nearest", m.order = "largest", replace = TRUE)
bp <- match.data(m0)
cat("ORIGINAL matched sample:", nrow(bp), " treated:", sum(bp$parada), "\n")

CONTROLS <- paste("parada + movimentacao + movimentacao2 + mm_joiville + mm_joiville2",
  "umid_joiville + umid_joiville2 + vmax_joiville + vmax_joiville2 + mm_barra + mm_barra2",
  "umid_barra + umid_barra2 + vmax_barra + vmax_barra2 + umid_itapoa + umid_itapoa2",
  "vmax_itapoa + vmax_itapoa2 + mm_itapoa_e + mm_itapoa_e2 + terminais + p_publico",
  "d_ano1 + d_ano2 + d_ano3 + d_ano4 + d_ano5 + hs_medEst + hs_medEst2", sep = " + ")
CONTROLS_SUB <- gsub(" \\+ p_publico", "", CONTROLS)
samples0 <- list(general = bp, public = subset(bp, p_publico == 1), private = subset(bp, p_publico == 0))
for (s in names(samples0)) for (y in OUTCOMES) {
  ctrl <- if (s == "general") CONTROLS else CONTROLS_SUB
  m <- lm(as.formula(paste(y, "~", ctrl)), data = samples0[[s]])   # unweighted, as in the paper
  n <- nobs(m)
  add("ORIG_paperHAC", s, y, m, vcovHAC(m), n)
  add("ORIG_HC1", s, y, m, vcovHC(m, "HC1"), n)
}

## -----------------------------------------------------------------------------
## Part 2 -- referee-driven design
## -----------------------------------------------------------------------------
d <- d0
d$month   <- match(d$`mês`, c("jan","fev","mar","abr","mai","jun","jul","ago","set","out","nov","dez"))
d$year    <- as.integer(d$ano)
d$quarter <- (d$month - 1) %/% 3 + 1
d$ym      <- paste(d$year, d$month)
d$stay_days <- pmax(d$t_estadia / 24, 1 / 24)
d$cargo   <- d$movimentacao / 1000
d$cargo2  <- d$cargo^2
wins <- function(x) { q <- quantile(x, c(.01, .99), na.rm = TRUE); pmin(pmax(x, q[1]), q[2]) }
for (v in c("mm_joiville","umid_joiville","vmax_joiville","mm_barra","umid_barra","vmax_barra",
            "mm_itapoa_e","umid_itapoa","vmax_itapoa","hs_medEst")) d[[paste0(v, "_w")]] <- wins(d[[v]])
for (v in c("mm_joiville","mm_barra","mm_itapoa_e")) d[[paste0(v, "_day")]] <- d[[paste0(v, "_w")]] / d$stay_days
if (fixed) {
  arr <- as.Date(d$chegada, "%d/%m/%Y")
  d$year <- pmax(as.integer(format(arr, "%Y")), 2018L); d$month <- as.integer(format(arr, "%m"))
  d$quarter <- (d$month - 1) %/% 3 + 1; d$ym <- paste(d$year, d$month)
}
d$tf <- factor(d$terminais); d$yf <- factor(d$year); d$qf <- factor(d$quarter)

## expected stay: fitted on calls without a stoppage, ex-ante variables only
fe <- lm(log(pmax(t_estadia, 0.5)) ~ cargo + cargo2 + d_carga2 + d_carga3 + d_carga4 + tf,
         data = d, subset = parada == 0)
d$exp_logstay <- predict(fe, newdata = d)
if (fixed) {
  wd <- read.csv(file.path(root, "data/clima_diario.csv")); wd$date <- as.Date(wd$date)
  if (win == "exp") { s0 <- 0; e0 <- ceiling(exp(d$exp_logstay + summary(fe)$sigma^2 / 2) / 24)
  } else { se <- as.integer(strsplit(sub("^b", "", win), ":")[[1]]); s0 <- se[1]; e0 <- se[2] }
  org <- arr; if (startsWith(win, "b")) org <- arr + floor((d$t_atrac + c(lo = 0, noon = 12, hi = 23.99)[[bday]]) / 24)
  wmean <- function(v) {                       # mean of the daily values available in the window
    cs <- c(0, cumsum(ifelse(is.na(wd[[v]]), 0, wd[[v]]))); cn <- c(0, cumsum(!is.na(wd[[v]])))
    i <- as.integer(org + s0 - wd$date[1]) + 1; j <- as.integer(org + e0 - wd$date[1]) + 2
    i[!is.na(i) & (i < 1 | i > length(cs))] <- NA; j[!is.na(j) & (j < 1 | j > length(cs))] <- NA
    n <- cn[j] - cn[i]; ifelse(n > 0, (cs[j] - cs[i]) / n, NA)
  }
  for (v in c("umid_joiville","vmax_joiville","umid_barra","vmax_barra","umid_itapoa","vmax_itapoa","hs_medEst"))
  { d[[paste0(v, "_win")]] <- wmean(v); d[[paste0(v, "_w")]] <- wins(d[[paste0(v, "_win")]]) }
  for (v in c("mm_joiville","mm_barra","mm_itapoa_e")) { d[[paste0(v, "_win")]] <- wmean(v); d[[paste0(v, "_day")]] <- wins(d[[paste0(v, "_win")]]) }
}
cuts <- quantile(d$exp_logstay, c(0, 1/3, 2/3, 1), na.rm = TRUE)
d$exp_tercile <- as.integer(cut(d$exp_logstay, cuts, include.lowest = TRUE, labels = FALSE))

## Revised PS: ex-ante variables + year/quarter + expected stay + weather that does not
## accumulate with the stay (humidity, max wind, waves) + rainfall per day of stay.
## Itapoa humidity/wind (about 30-40% missing) are left out of the PS.
WXPS <- c("umid_joiville_w", "vmax_joiville_w", "umid_barra_w", "vmax_barra_w", "hs_medEst_w",
          "mm_joiville_day", "mm_barra_day", "mm_itapoa_e_day")
dm <- d[complete.cases(d[, WXPS]), ]
f_new <- as.formula(paste("parada ~ cargo + cargo2 + d_carga2 + d_carga3 + d_carga4 + tf + yf + qf",
                          "+ exp_logstay", if (psnowx) "" else paste("+", paste(WXPS, collapse = " + "))))
m1 <- matchit(f_new, data = dm, method = "nearest", distance = "glm", link = "linear.logit",
              replace = TRUE, exact = ~ terminais + exp_tercile, caliper = 0.2,
              std.caliper = TRUE, m.order = "largest", ratio = ratio)
md <- match.data(m1)
cat("NEW matched sample:", nrow(md), " treated:", sum(md$parada),
    " distinct controls:", sum(md$parada == 0), "\n")

if (length(suf) == 0) saveRDS(d, file.path(out, "analysis_data.rds"))   # used by script 12 (Table 1)
m0b <- matchit(f_ps0, data = dm, method = "nearest", m.order = "largest", replace = TRUE)
saveRDS(list(d = dm, m0 = m0b, m1 = m1), file.path(out, "matching_objects.rds"))  # used by script 09

CTRL_A <- "cargo + cargo2 + d_carga2 + d_carga3 + d_carga4 + tf + yf + qf"
CTRL_B <- paste(CTRL_A, "+ umid_joiville_w + vmax_joiville_w + umid_barra_w + vmax_barra_w",
                "+ hs_medEst_w + mm_joiville_day + mm_barra_day + mm_itapoa_e_day")
CTRL_Bo <- paste(CTRL_B, "+ umid_itapoa_w + vmax_itapoa_w")
splits <- list(general = md, public = subset(md, p_publico == 1), private = subset(md, p_publico == 0))

wls <- function(y, ctrl, dat, spec, s) {
  cc <- all.vars(as.formula(paste(y, "~", ctrl)))
  dat <- dat[complete.cases(dat[, cc]), ]
  ## drop regressors that are constant in this subsample (e.g. terminal in one port)
  toks <- trimws(strsplit(ctrl, "\\+")[[1]])
  toks <- toks[vapply(toks, function(t) length(unique(dat[[t]])) > 1, logical(1))]
  if (!length(toks) || length(unique(dat$parada)) < 2) return(invisible())   # nothing to estimate in this subsample
  ctrl <- paste(toks, collapse = " + ")
  dat <- droplevels(dat)
  m <- lm(as.formula(paste(y, "~ parada +", ctrl)), data = dat, weights = weights)
  add(spec, s, y, m, vcovCL(m, cluster = ~ ym), nrow(dat))
  m
}
fulls <- list()
for (s in names(splits)) for (y in OUTCOMES) {
  fulls[[paste("A", s, y)]] <- wls(y, CTRL_A,  splits[[s]], "A_total", s)
  fulls[[paste("B", s, y)]] <- wls(y, CTRL_B,  splits[[s]], "B_conditional", s)
  wls(y, CTRL_Bo, splits[[s]], "B_origsample", s)
}

R <- do.call(rbind, res)
R$sig <- stars(R$p)
write.csv(R, file.path(out, "stop_effects_all_specs.csv"), row.names = FALSE)

## full coefficient tables (referee point 6)
for (key in c("A general", "A public", "B general", "B public")) {
  tabs <- lapply(OUTCOMES, function(y) {
    m <- fulls[[paste(key, y)]]
    ct <- coeftest(m, vcov. = vcovCL(m, cluster = ~ ym))
    data.frame(term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], outcome = y)
  })
  write.csv(do.call(rbind, tabs), file.path(out, paste0("full_regression_", sub(" ", "_", key), ".csv")),
            row.names = FALSE)
}

## sample flow
flow <- data.frame(step = c("Calls with complete PS covariates (of 4,332)", "Treated", "Treated matched", "Distinct controls",
                            "Matched sample (A)", "With weather controls (B)", "+ Itapoa humidity/wind",
                            "[orig PS] matched sample"),
  n = c(nrow(dm), sum(dm$parada), sum(md$parada), sum(md$parada == 0), nrow(md),
        sum(complete.cases(md[, all.vars(as.formula(paste("~", CTRL_B)))])),
        sum(complete.cases(md[, all.vars(as.formula(paste("~", CTRL_Bo)))])), nrow(bp)))
write.csv(flow, file.path(out, "sample_flow.csv"), row.names = FALSE)

## -----------------------------------------------------------------------------
## Estimand C -- total effect of weather (STOP omitted), unmatched sample with the
## same ex-ante controls; and the same weather coefficients once STOP is added.
## share_mediated = 1 - b(given STOP) / b(total): how much of the weather effect
## runs through the stoppage (referee point 3).
## -----------------------------------------------------------------------------
WX <- c("umid_joiville_w", "vmax_joiville_w", "umid_barra_w", "vmax_barra_w", "hs_medEst_w",
        "mm_joiville_day", "mm_barra_day", "mm_itapoa_e_day")
cres <- list()
for (s in c("general", "public", "private")) {
  dat <- switch(s, general = d, public = subset(d, p_publico == 1), private = subset(d, p_publico == 0))
  dat <- dat[complete.cases(dat[, c(all.vars(as.formula(paste("~", CTRL_B))), OUTCOMES, "parada")]), ]
  toks <- trimws(strsplit(CTRL_B, "\\+")[[1]])
  toks <- toks[vapply(toks, function(t) length(unique(dat[[t]])) > 1, logical(1))]
  dat <- droplevels(dat)
  for (y in OUTCOMES) {
    m0 <- lm(as.formula(paste(y, "~", paste(toks, collapse = " + "))), data = dat)
    m1s <- lm(as.formula(paste(y, "~ parada +", paste(toks, collapse = " + "))), data = dat)
    c0 <- coeftest(m0, vcov. = vcovCL(m0, cluster = ~ ym))
    c1 <- coeftest(m1s, vcov. = vcovCL(m1s, cluster = ~ ym))
    for (v in intersect(WX, rownames(c0)))
      cres[[length(cres) + 1]] <- data.frame(sample = s, outcome = y, weather = v,
        b_total = c0[v, 1], se_total = c0[v, 2], p_total = c0[v, 4],
        b_given_stop = c1[v, 1], p_given_stop = c1[v, 4], n = nrow(dat))
  }
}
Cdf <- do.call(rbind, cres)
Cdf$share_mediated <- 1 - Cdf$b_given_stop / Cdf$b_total
write.csv(Cdf, file.path(out, "weather_total_effect_and_mediation.csv"), row.names = FALSE)

## -----------------------------------------------------------------------------
## Part 3 -- Rosenbaum bounds, Wilcoxon signed rank, treated - control
## -----------------------------------------------------------------------------
rosen <- function(diff, gammas = seq(1, 3, by = 0.1)) {
  diff <- diff[!is.na(diff) & diff != 0]
  rk <- rank(abs(diff)); Tp <- sum(rk[diff > 0]); S <- sum(rk); S2 <- sum(rk^2)
  do.call(rbind, lapply(gammas, function(g) {
    pu <- g / (1 + g)
    data.frame(gamma = g, p_upper = 1 - pnorm((Tp - pu * S) / sqrt(pu * (1 - pu) * S2)), n = length(diff))
  }))
}
pairs_of <- function(mobj, dat) {
  mm <- mobj$match.matrix
  keep <- !is.na(mm[, 1])
  data.frame(t = rownames(mm)[keep], c = mm[keep, 1], stringsAsFactors = FALSE)
}
rb <- list()
pr <- pairs_of(m1, dm)
dd <- d; rownames(dd) <- rownames(d)
for (s in c("general", "public", "private")) {
  sel <- switch(s, general = rep(TRUE, nrow(pr)),
                public = dd[pr$t, "p_publico"] == 1, private = dd[pr$t, "p_publico"] == 0)
  for (y in c("t_atracado", "t_operac")) {
    diff <- dd[pr$t[sel], y] - dd[pr$c[sel], y]
    tb <- rosen(diff)
    g <- tb$gamma[tb$p_upper > 0.05][1]
    rb[[length(rb) + 1]] <- data.frame(sample = s, outcome = y, n_pairs = tb$n[1], gamma_p05 = g)
  }
}
write.csv(do.call(rbind, rb), file.path(out, "rosenbaum_summary.csv"), row.names = FALSE)

## original orientation, as reported in the paper's Table 3
ps0 <- glm(f_ps0, data = d0, family = binomial())
M1 <- Matching::Match(Y = d0$t_atracado, Tr = d0$parada, X = ps0$fitted, M = 1,
                      replace = TRUE, ties = FALSE)
Tc <- M1$mdata$Y[M1$mdata$Tr == 0]; Tt <- M1$mdata$Y[M1$mdata$Tr == 1]
sink(file.path(out, "rosenbaum_paper_orientation.txt"))
cat("psens(Tc, Tt) -- orientation used in the paper (control first)\n")
print(rbounds::psens(Tc, Tt, Gamma = 2, GammaInc = 0.1))
cat("\npsens(Tt, Tc) -- conventional orientation (treated first)\n")
print(rbounds::psens(Tt, Tc, Gamma = 3, GammaInc = 0.1))
sink()

## -----------------------------------------------------------------------------
## Console summary
## -----------------------------------------------------------------------------
R$txt <- sprintf("%7.2f%-3s(%5.2f)", R$coef, R$sig, R$se)
w <- reshape(R[, c("spec", "sample", "outcome", "txt")], idvar = c("spec", "sample"),
             timevar = "outcome", direction = "wide")
names(w) <- sub("txt\\.", "", names(w))
print(w[, c("spec", "sample", "t_atracado", "t_operac", "t_estadia")], row.names = FALSE, right = FALSE)
print(flow); print(do.call(rbind, rb))
cat("n by spec:\n"); print(aggregate(n ~ spec + sample, R, max))
cat("\nEstimand C: weather effects with p_total < 0.10\n")
print(Cdf[Cdf$p_total < .10 & Cdf$outcome %in% c("t_atracado", "t_operac"),
          c("sample", "outcome", "weather", "b_total", "p_total", "b_given_stop", "share_mediated")],
      row.names = FALSE, digits = 3)
