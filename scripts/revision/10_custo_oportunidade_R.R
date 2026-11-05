## =============================================================================
## 10_custo_oportunidade_R.R -- opportunity cost (Eq. 6 / Table 4) from the revised ATT
##
## Cost of a weather stoppage at the public port = extra hours at berth x revenue per
## berth-hour (one berth: the one occupied by the delayed vessel).
##   effect       : ATT of a stoppage on time at berth (estimand A), public port
##   rate         : R$ 4,369.50 per berth-hour (BRL), converted to US$ at FX; ANTAQ figure (mean of the ratio
##                  tariff revenue / berthing time per call, Cais Publico, 2021, 275 calls; nominal
##                  reais). Kept in reais and described in the text as an underestimate, because other
##                  charges paid for the use of the berth are not available to us.
##   events       : public-port calls with a stoppage, per year and terminal (counted)
## Scenarios reported (Table 4):
##   A  uncertainty of the extra hours (low / central / high, 95% CI)
##   B  year by year, 2018-2021 (same central effect applied to the stoppages of each year)
##   C  by terminal of the public port (effect estimated separately for each terminal)
##   D  rule of proportionality: change per US$ 100/h of revenue rate
## Run after 07_reestimacao_revisao.R, from the repository root.
## =============================================================================
lib <- Sys.getenv("R_LIBS_USER"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({library(haven); library(MatchIt); library(sandwich); library(lmtest)})
RATE_BRL <- 4369.50     # nominal reais, as informed by ANTAQ (not inflation-adjusted)
FX <- 5.59              # R$ per US$: 2025 average of the daily PTAX (sell), Banco Central do Brasil, SGS series 1 (252 quotations)
RATE <- RATE_BRL / FX   # US$ per berth-hour
YEAR <- 2021

eff <- read.csv("results/reestimacao_R/stop_effects_all_specs.csv")
e_b <- eff[eff$spec == "A_total" & eff$sample == "public" & eff$outcome == "t_atracado", ]
e_o <- eff[eff$spec == "A_total" & eff$sample == "public" & eff$outcome == "t_operac", ]
d <- subset(as.data.frame(read_dta("data/baserisk1.dta")), ano >= 2018)
pub <- subset(d, p_publico == 1)

## ---- stoppages counted in the data
by_year <- tapply(pub$parada, pub$ano, sum)
by_term <- tapply(subset(pub, ano == YEAR)$parada, subset(pub, ano == YEAR)$terminais, sum)   # 2 = Cais Publico, 3 = TESC
n21 <- unname(by_year[as.character(YEAR)])

## ---- effect by terminal (estimand A, matched sample, same controls as the pooled model)
obj <- readRDS("results/reestimacao_R/matching_objects.rds")
md <- match.data(obj$m1)
term_eff <- function(code) {
  s <- subset(md, terminais == code)
  ctr <- c("cargo", "cargo2", "d_carga2", "d_carga3", "d_carga4", "yf", "qf")
  ctr <- ctr[vapply(ctr, function(v) length(unique(s[[v]])) > 1, logical(1))]
  s <- droplevels(s)
  m <- lm(as.formula(paste("t_atracado ~ parada +", paste(ctr, collapse = " + "))), data = s, weights = weights)
  ct <- coeftest(m, vcov. = vcovCL(m, cluster = ~ ym))
  c(b = ct["parada", 1], se = ct["parada", 2], n = nrow(s))
}
te <- list(cais = term_eff(2), tesc = term_eff(3))

## ---- scenario table
cost <- function(h, n) h * n * RATE
lo <- function(e) e$coef - 1.96 * e$se; hi <- function(e) e$coef + 1.96 * e$se
A <- data.frame(label = c("Low (lower 95\\% bound)", "Central estimate", "High (upper 95\\% bound)"),
                h = c(lo(e_b), e_b$coef, hi(e_b)), n = n21)
A$per <- A$h * RATE; A$hours <- A$h * A$n; A$ann <- cost(A$h, A$n)
B <- data.frame(year = as.integer(names(by_year)), n = as.integer(by_year))
B$hours <- B$n * e_b$coef; B$per <- e_b$coef * RATE
B$ann <- cost(e_b$coef, B$n); B$ann_lo <- cost(lo(e_b), B$n); B$ann_hi <- cost(hi(e_b), B$n)
Cc <- data.frame(label = c("Cais Público", "TESC"), h = c(te$cais["b"], te$tesc["b"]), se = c(te$cais["se"], te$tesc["se"]),
                 n = c(by_term["2"], by_term["3"]))
Cc$per <- Cc$h * RATE; Cc$hours <- Cc$h * Cc$n; Cc$ann <- cost(Cc$h, Cc$n)
Cc$ann_lo <- cost(Cc$h - 1.96 * Cc$se, Cc$n); Cc$ann_hi <- cost(Cc$h + 1.96 * Cc$se, Cc$n)
E <- data.frame(label = c("Four berths (Cais P\\'ublico)", "Seven berths (Cais P\\'ublico and TESC)"), n = c(4, 7))
E$per <- e_b$coef * RATE * E$n
D_per <- e_b$coef * 100; D_ann <- e_b$coef * 100 * n21

write.csv(rbind(cbind(panel = "A", A), data.frame(panel = "B", B)[0, ]), "results/reestimacao_R/cost_panelA.csv", row.names = FALSE)
write.csv(B, "results/reestimacao_R/cost_panelB_years.csv", row.names = FALSE)
write.csv(Cc, "results/reestimacao_R/cost_panelC_terminals.csv", row.names = FALSE)

fm  <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
fm1 <- function(x) formatC(x, format = "f", digits = 1)
fmm <- function(x) formatC(x / 1e6, format = "f", digits = 2)
neg <- function(s) gsub("-", "$-$", s, fixed = TRUE)

L <- c("\\begin{tabular}{lrrrr}", "\\toprule",
  " & \\makecell{Extra hours\\\\per stoppage} & Stoppages & \\makecell{Cost per\\\\stoppage (US\\$)} & \\makecell{Cost\\\\(US\\$ million)} \\\\",
  "\\midrule",
  sprintf("\\multicolumn{5}{l}{\\textit{A. Uncertainty of the extra hours, %d}} \\\\", YEAR))
for (i in 1:3) L <- c(L, sprintf("%s & %s & %d & %s & %s \\\\", A$label[i], fm1(A$h[i]), A$n[i], fm(A$per[i]), fmm(A$ann[i])))
L <- c(L, "\\midrule", "\\multicolumn{5}{l}{\\textit{B. Year by year (central effect)}} \\\\")
for (i in seq_len(nrow(B))) L <- c(L, sprintf("%d & %s & %d & %s & %s [%s--%s] \\\\", B$year[i], fm1(e_b$coef), B$n[i], fm(B$per[i]),
                                              fmm(B$ann[i]), fmm(B$ann_lo[i]), fmm(B$ann_hi[i])))
L <- c(L, "\\midrule", sprintf("\\multicolumn{5}{l}{\\textit{C. By terminal of the public port, %d (effect estimated by terminal)}} \\\\", YEAR))
for (i in 1:2) L <- c(L, sprintf("%s & %s & %d & %s & %s [%s--%s] \\\\", Cc$label[i], neg(fm1(Cc$h[i])), Cc$n[i], neg(fm(Cc$per[i])),
                                 neg(fmm(Cc$ann[i])), neg(fmm(Cc$ann_lo[i])), neg(fmm(Cc$ann_hi[i]))))
L <- c(L, "\\midrule", sprintf("\\multicolumn{5}{l}{\\textit{D. Proportionality to the revenue rate (central estimate, %d)}} \\\\", YEAR),
       sprintf("Each US\\$~100/h added to the rate adds & %s & %d & %s & %s \\\\", fm1(e_b$coef), n21, fm(D_per), fmm(D_ann)),
       "\\midrule", "\\multicolumn{5}{l}{\\textit{E. All berths stopped at the same time (one event, original scenarios)}} \\\\",
       sprintf("%s & %s & 1 & %s & %.3f \\\\", E$label, fm1(e_b$coef), fm(E$per), E$per / 1e6),
       "\\bottomrule", "\\end{tabular}")
writeLines(L, "results/manuscript/tables/table_costs_rev.tex", useBytes = TRUE)

## ---- text of Section 4.3
dir.create("results/manuscript/sections", showWarnings = FALSE)
txt <- c(
 sprintf("The opportunity cost of a stoppage is the extra time the berth stays occupied multiplied by the revenue the berth would have earned per hour (Equation~\\eqref{eq:opp_cost}). The extra time comes from the matched estimate for the public port (total effect, estimand A): %s hours at berth per stoppage (95\\%% CI %s--%s). The revenue per berth-hour is US\\$~%s (R\\$~4,369.50 converted at R\\$~5.59 per US\\$), the figure reported by ANTAQ for the public berths: the mean, over the 275 calls of Cais P\\'ublico in 2021, of the ratio between the tariff revenue of the call and its berthing time, in nominal reais. This value is an underestimate of what a berth-hour is worth, because it captures only the tariff revenue of the port authority and not the other charges that are applied to the use of the berth and to which we have no access. It is a proxy for the value of the berth time and not the loss borne by the shipowner or by the terminal operator.",
         fm1(e_b$coef), fm1(lo(e_b)), fm1(hi(e_b)), formatC(RATE, format = "f", digits = 2, big.mark = ",")),
 "",
 sprintf("Table~\\ref{tab:climate_costs} reports the results. In %d there were %d stoppages at the public port. Each stoppage costs about US\\$~%s, the berth of the delayed vessel being the one that is kept occupied, and the extra berth time totals about %s hours, equivalent to an annual opportunity cost of US\\$~%s million (95\\%% CI %s--%s). Panel~A shows that the uncertainty of the extra hours alone moves the annual cost between US\\$~%s and US\\$~%s million. Panel~B applies the same effect to the stoppages of each year, which shows how the cost follows the number of stoppages (%s). Panel~C estimates the effect separately for the two terminals of the public port: %s hours at Cais P\\'ublico (US\\$~%s million in %d) and %s hours at TESC (US\\$~%s million), the latter with a wide interval. Panel~D shows that the cost is proportional to the revenue rate: each US\\$~100 per hour added to it raises the annual cost by US\\$~%s thousand. Panel~E reproduces the scenarios of the submitted version, in which all the berths stop at the same time (Equation~\\eqref{eq:opp_cost} with $n_k = 4$ and $n_k = 7$): one such event costs about US\\$~%s with the four berths of the public port and US\\$~%s with the seven berths of the public port and TESC. These figures are a lower bound of the economic impact, as they capture only the direct tariff revenue not collected by the port.",
         YEAR, n21, fm(A$per[2]), fm(A$hours[2]), fmm(A$ann[2]), fmm(A$ann[1]), fmm(A$ann[3]), fmm(A$ann[1]), fmm(A$ann[3]),
         paste(sprintf("%d in %d", B$n, B$year), collapse = ", "),
         neg(fm1(Cc$h[1])), neg(fmm(Cc$ann[1])), YEAR, neg(fm1(Cc$h[2])), neg(fmm(Cc$ann[2])), fm(D_ann / 1e3), fm(E$per[1]), fm(E$per[2])))
writeLines(txt, "results/manuscript/sections/secao_4_3_custos_rev.tex", useBytes = TRUE)


## ---- break-even investment (referee 1): present value of the tariff revenue saved if a measure avoided a share of the
## stoppages. Discount rate: social discount rate for infrastructure in Brazil, 8.5% real a year (SEDI/Ministerio da Economia, 2020;
## Catalogo de Parametros, Guia ACB), 12% as the upper end of the sensitivity range (8%-12%). Horizons and shares of avoided
## stoppages are scenarios: the literature gives no effectiveness per measure.
ann0 <- A$ann[2]                                   # central annual cost of the stoppages, YEAR
shares <- c(0.10, 0.25, 0.50); rates <- c(0.05, 0.085, 0.12); hor <- c(20, 30)
af <- function(r, T) (1 - (1 + r)^(-T)) / r
M <- t(sapply(shares, function(sh) unlist(lapply(rates, function(r) sapply(hor, function(T) sh * ann0 * af(r, T))))))
colnames(M) <- c("r05_T20", "r05_T30", "r085_T20", "r085_T30", "r12_T20", "r12_T30")
write.csv(data.frame(share = shares, avoided_per_year = shares * ann0, M), "results/reestimacao_R/investment_breakeven.csv", row.names = FALSE)
TI <- c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
  " & \\makecell{Avoided loss\\\\(US\\$ million/year)} & \\multicolumn{2}{c}{Discount rate 5\\%} & \\multicolumn{2}{c}{Discount rate 8.5\\%} & \\multicolumn{2}{c}{Discount rate 12\\%} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
  " & & 20 years & 30 years & 20 years & 30 years & 20 years & 30 years \\\\", "\\midrule")
for (i in seq_along(shares)) TI <- c(TI, sprintf("%d\\%% of the stoppages avoided & %s & %s \\\\", round(100 * shares[i]),
                                         fmm(shares[i] * ann0), paste(fmm(M[i, ]), collapse = " & ")))
TI <- c(TI, "\\bottomrule", "\\end{tabular}")
writeLines(TI, "results/manuscript/tables/table_invest_rev.tex", useBytes = TRUE)
cat("break-even investment (US$ million):\n"); print(round(cbind(share = shares, avoided = shares * ann0 / 1e6, M / 1e6), 2))


cat(sprintf("rate %.2f | effect %.2f (se %.2f) | stoppages by year: %s | 2021 by terminal: Cais %d, TESC %d\n", RATE, e_b$coef, e_b$se,
            paste(by_year, collapse = "/"), by_term["2"], by_term["3"]))
print(round(A[, c("h", "per", "hours", "ann")], 1)); print(round(B, 1)); print(round(Cc[, -1], 2))
cat(sprintf("operation-time effect for reference: %.2f -> annual %.2f million\n", e_o$coef, cost(e_o$coef, n21) / 1e6))
cat(sprintf("per US$100: %.0f per stoppage, %.0f per year\n", D_per, D_ann))
