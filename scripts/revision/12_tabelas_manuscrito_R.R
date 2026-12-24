## =============================================================================
## 12_tabelas_manuscrito_R.R -- LaTeX tables for manuscript_rev.tex
##   table_desc_rev.tex         Table 1  descriptive statistics (recomputed from the data)
##   table_results_rev.tex      Table 2  stoppage effects, estimands A and B
##   table_rosenbaum_rev.tex    Table 3  Rosenbaum bounds
##   table_sample_flow_rev.tex  sample flow (referee point 7)
##   table_weather_C_rev.tex    estimand C, total effect of weather (public port)
## Needs the output of 07_reestimacao_revisao.R. Run from the repository root.
## =============================================================================
lib <- Sys.getenv("R_LIBS_USER"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({library(haven); library(MatchIt)})
OUT <- "results/manuscript/tables"; dir.create(OUT, showWarnings = FALSE)
st <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .10, "*", ""))))
neg <- function(s) gsub("-", "$-$", s, fixed = TRUE)
f2 <- function(x) neg(formatC(x, format = "f", digits = 2, big.mark = ","))
f3 <- function(x) neg(formatC(x, format = "f", digits = 3))
w <- function(lines, file) writeLines(lines, file.path(OUT, file), useBytes = TRUE)

## ---------------------------------------------------------------- Table 1
d <- subset(as.data.frame(read_dta("data/baserisk1.dta")), ano >= 2018)
d$rev_usd <- d$receita / 5.59
## weather over the fixed window (arrival day and the two following days), before winsorising
ad <- readRDS("results/reestimacao_R/analysis_data.rds"); stopifnot(all(ad$ID == d$ID))
for (v in grep("_win$", names(ad), value = TRUE)) d[[v]] <- ad[[v]]
rows <- list(
  c("Cargo (tons)", "movimentacao"), c("Waiting to berth (h)", "t_atrac"),
  c("Waiting to start operations (h)", "t_inicioop"), c("Operation time (h)", "t_operac"),
  c("Unberthing time (h)", "t_desatrac"), c("Time at berth (h)", "t_atracado"),
  c("Total port stay (h)", "t_estadia"), c("Revenue (US\\$)\\textsuperscript{a}", "rev_usd"),
  c("Precipitation, Joinville (mm/day)", "mm_joiville_win"), c("Humidity, Joinville (\\%)", "umid_joiville_win"),
  c("Max. wind, Joinville (km/h)", "vmax_joiville_win"), c("Precipitation, Barra (mm/day)", "mm_barra_win"),
  c("Humidity, Barra (\\%)", "umid_barra_win"), c("Max. wind, Barra (km/h)", "vmax_barra_win"),
  c("Precipitation, Itapoá (mm/day)", "mm_itapoa_e_win"), c("Humidity, Itapoá (\\%)", "umid_itapoa_win"),
  c("Max. wind, Itapoá (km/h)", "vmax_itapoa_win"), c("Wave height (m)", "hs_medEst_win"),
  c("Public port (dummy)", "p_publico"), c("Stoppage (dummy)", "parada"))
t1 <- c("\\begin{tabular}{lrrrrr}", "\\toprule",
        "\\textbf{Variable} & \\textbf{N} & \\textbf{Mean} & \\textbf{SD} & \\textbf{Min} & \\textbf{Max} \\\\", "\\midrule")
for (r in rows) {
  z <- d[[r[2]]]
  t1 <- c(t1, sprintf("%s & %s & %s & %s & %s & %s \\\\", r[1], formatC(sum(!is.na(z)), big.mark = ",", format = "d"),
                      f2(mean(z, na.rm = TRUE)), f2(sd(z, na.rm = TRUE)), f2(min(z, na.rm = TRUE)), f2(max(z, na.rm = TRUE))))
}
t1 <- c(t1, "\\bottomrule", "\\end{tabular}")
w(t1, "table_desc_rev.tex")

## ---------------------------------------------------------------- Table 2
eff <- read.csv("results/reestimacao_R/stop_effects_all_specs.csv")
OUTC <- c("t_atracado", "t_atrac", "t_inicioop", "t_operac", "t_desatrac", "t_estadia")
t2 <- c("\\begin{tabular}{lcccccc}", "\\toprule",
        " & \\makecell{Time at\\\\berth} & \\makecell{Waiting\\\\to berth} & \\makecell{Waiting to\\\\start op.} & \\makecell{Operation\\\\time} & \\makecell{Unberthing\\\\time} & \\makecell{Total\\\\stay} \\\\",
        " & (1) & (2) & (3) & (4) & (5) & (6) \\\\", "\\midrule")
blocks <- list(c("public", "Public port"), c("general", "All vessels"), c("private", "Private terminals"))
for (b in blocks) {
  t2 <- c(t2, sprintf("\\multicolumn{7}{l}{\\textit{%s}} \\\\", b[2]))
  for (sp in list(c("A_total", "A: total effect of a stoppage"), c("B_conditional", "B: conditional on weather"))) {
    e <- sapply(OUTC, function(y) eff[eff$spec == sp[1] & eff$sample == b[1] & eff$outcome == y, c("coef", "se", "p")][1, ], simplify = FALSE)
    t2 <- c(t2, paste0(sp[2], " & ", paste(sapply(e, function(x) paste0(f3(x$coef), st(x$p))), collapse = " & "), " \\\\"),
                paste0(" & ", paste(sapply(e, function(x) paste0("(", f3(x$se), ")")), collapse = " & "), " \\\\"))
  }
  n <- eff$n[eff$spec == "A_total" & eff$sample == b[1]][1]; nB <- eff$n[eff$spec == "B_conditional" & eff$sample == b[1]][1]
  t2 <- c(t2, sprintf("Observations (A; B) & \\multicolumn{6}{c}{%s; %s} \\\\", formatC(n, big.mark = ",", format = "d"), formatC(nB, big.mark = ",", format = "d")), "\\midrule")
}
t2[length(t2)] <- "\\bottomrule"; t2 <- c(t2, "\\end{tabular}")
w(t2, "table_results_rev.tex")

## ---------------------------------------------------------------- Rosenbaum (Table 3)
obj <- readRDS("results/reestimacao_R/matching_objects.rds"); dm <- obj$d; m1 <- obj$m1
mm <- m1$match.matrix; keep <- !is.na(mm[, 1]); pr <- data.frame(t = rownames(mm)[keep], c = mm[keep, 1], stringsAsFactors = FALSE)
rosen_p <- function(diff, g) {
  diff <- diff[!is.na(diff) & diff != 0]; rk <- rank(abs(diff)); Tp <- sum(rk[diff > 0]); S <- sum(rk); S2 <- sum(rk^2)
  pu <- g / (1 + g); 1 - pnorm((Tp - pu * S) / sqrt(pu * (1 - pu) * S2))
}
gam <- seq(1, 2.6, by = 0.2)
sel <- function(s) if (s == "general") rep(TRUE, nrow(pr)) else dm[pr$t, "p_publico"] == (s == "public")
cols <- list(c("public", "t_atracado"), c("public", "t_operac"), c("general", "t_atracado"), c("general", "t_operac"))
P <- sapply(cols, function(cc) { k <- sel(cc[1]); dif <- dm[pr$t[k], cc[2]] - dm[pr$c[k], cc[2]]; sapply(gam, function(g) rosen_p(dif, g)) })
t3 <- c("\\begin{tabular}{ccccc}", "\\toprule",
        " & \\multicolumn{2}{c}{\\textbf{Public port}} & \\multicolumn{2}{c}{\\textbf{All vessels}} \\\\",
        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
        "$\\Gamma$ & Time at berth & Operation time & Time at berth & Operation time \\\\", "\\midrule")
for (i in seq_along(gam)) t3 <- c(t3, sprintf("%.1f & %s \\\\", gam[i], paste(f3(P[i, ]), collapse = " & ")))
t3 <- c(t3, "\\bottomrule", "\\end{tabular}"); w(t3, "table_rosenbaum_rev.tex")
write.csv(data.frame(gamma = gam, P), "results/reestimacao_R/rosenbaum_grid.csv", row.names = FALSE)

## ---------------------------------------------------------------- sample flow
fl <- read.csv("results/reestimacao_R/sample_flow.csv")
lab <- c("Vessel calls, 2018--2021", "Calls with complete covariates for the propensity score", "Treated calls (weather-related stoppage)",
         "Treated calls matched", "Distinct control calls used", "Matched sample, estimand A", "Matched sample with weather controls, estimand B",
         "Matched sample if Itapoá humidity and wind are required", "Matched sample under the original specification")
n <- c(nrow(d), fl$n[1], fl$n[fl$step == "Treated"], fl$n[fl$step == "Treated matched"],
       fl$n[fl$step == "Distinct controls"], fl$n[fl$step == "Matched sample (A)"], fl$n[fl$step == "With weather controls (B)"],
       fl$n[fl$step == "+ Itapoa humidity/wind"], fl$n[fl$step == "[orig PS] matched sample"])
t4 <- c("\\begin{tabular}{lr}", "\\toprule",
        "Step & Vessel calls \\\\", "\\midrule", sprintf("%s & %s \\\\", lab, formatC(n, big.mark = ",", format = "d")), "\\bottomrule", "\\end{tabular}")
w(t4, "table_sample_flow_rev.tex")

## ---------------------------------------------------------------- estimand C
Cd <- read.csv("results/reestimacao_R/weather_total_effect_and_mediation.csv")
WL <- c(umid_joiville_w = "Humidity, Joinville", vmax_joiville_w = "Max. wind, Joinville", umid_barra_w = "Humidity, Barra",
        vmax_barra_w = "Max. wind, Barra", hs_medEst_w = "Wave height", mm_joiville_day = "Rain per day, Joinville",
        mm_barra_day = "Rain per day, Barra", mm_itapoa_e_day = "Rain per day, Itapoá")
t5 <- c("\\begin{tabular}{lcccc}", "\\toprule",
        " & \\multicolumn{2}{c}{Time at berth} & \\multicolumn{2}{c}{Operation time} \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
        "Weather variable & Total effect & Given \\textit{STOP} & Total effect & Given \\textit{STOP} \\\\", "\\midrule")
for (v in names(WL)) {
  a <- Cd[Cd$sample == "public" & Cd$outcome == "t_atracado" & Cd$weather == v, ]; o <- Cd[Cd$sample == "public" & Cd$outcome == "t_operac" & Cd$weather == v, ]
  t5 <- c(t5, sprintf("%s & %s%s & %s%s & %s%s & %s%s \\\\", WL[[v]], f3(a$b_total), st(a$p_total), f3(a$b_given_stop), st(a$p_given_stop),
                      f3(o$b_total), st(o$p_total), f3(o$b_given_stop), st(o$p_given_stop)))
}
t5 <- c(t5, "\\bottomrule", "\\end{tabular}"); w(t5, "table_weather_C_rev.tex")
## ---------------------------------------------------------------- weather windows (Table 6): public port, estimand A
RATE <- 4369.50 / 5.59; N21 <- sum(d$p_publico == 1 & d$ano == 2021 & d$parada == 1)
VAR <- list(c("", "Arrival day and 2 following days (main)"), c("_win_0_0", "Arrival day only"), c("_win_0_1", "Arrival day and 1 following day"),
            c("_win_0_3", "Arrival day and 3 following days"), c("_win_0_4", "Arrival day and 4 following days"), c("_win_0_6", "Arrival day and 6 following days"),
            c("_win_exp", "Arrival day to arrival plus expected stay"), c("_win_b0_2", "Berthing day and 2 following days"), c("_win_m3_m1", "3 days before arrival"), c("_psnowx", "No weather in the score"),
            c("_win_stay", "Arrival to unberthing (window of the stay)"))
t6 <- c("\\begin{tabular}{lccccc}", "\\toprule",
        "Window of the weather variables & Calls & \\makecell{Time at\\\\berth} & \\makecell{Operation\\\\time} & \\makecell{Total\\\\stay} & \\makecell{Annual cost\\\\(US\\$ million)} \\\\", "\\midrule")
for (v in VAR) {
  e <- read.csv(sprintf("results/reestimacao_R%s/stop_effects_all_specs.csv", v[1])); e <- e[e$spec == "A_total" & e$sample == "public", ]
  g <- function(y) { r <- e[e$outcome == y, ]; sprintf("%s%s (%s)", neg(formatC(r$coef, format = "f", digits = 1)), st(r$p), formatC(r$se, format = "f", digits = 1)) }
  t6 <- c(t6, sprintf("%s & %s & %s & %s & %s & %s \\\\", v[2], formatC(e$n[1], big.mark = ",", format = "d"), g("t_atracado"), g("t_operac"), g("t_estadia"),
                      f2(e$coef[e$outcome == "t_atracado"] * RATE * N21 / 1e6)))
  if (v[1] %in% c("", "_psnowx")) t6 <- c(t6, "\\midrule")
}
t6 <- c(t6, "\\bottomrule", "\\end{tabular}"); w(t6, "table_windows_rev.tex")
cat("tables written to", OUT, "\n")
print(P)
