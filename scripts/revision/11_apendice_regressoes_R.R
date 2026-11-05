## =============================================================================
## 11_apendice_regressoes_R.R -- full second-stage regressions for the appendix
## (referee point 6). Reads the CSVs written by 07_reestimacao_revisao.R and writes
## results/manuscript/tables/table_full_regression_<A|B>_<general|public>.tex plus an
## include file results/manuscript/sections/appendix_full_regressions.tex.
## Run from the repository root.
## =============================================================================
OUTCOMES <- c("t_atracado", "t_atrac", "t_inicioop", "t_operac", "t_desatrac", "t_estadia")
HEAD <- c("Time at berth", "Waiting to berth", "Waiting to start op.", "Operation",
          "Unberthing", "Total stay")
lab <- c("(Intercept)" = "Constant", parada = "Weather-related stoppage",
  cargo = "Cargo (thousand t)", cargo2 = "Cargo squared", d_carga2 = "General cargo",
  d_carga3 = "Liquid/gas bulk", d_carga4 = "Dry bulk", tf2 = "Terminal: Cais Público", tf3 = "Terminal: TESC",
  tf4 = "Terminal: Aquaviário", yf2019 = "Year 2019", yf2020 = "Year 2020", yf2021 = "Year 2021",
  qf2 = "Quarter 2", qf3 = "Quarter 3", qf4 = "Quarter 4",
  umid_joiville_w = "Humidity, Joinville", vmax_joiville_w = "Max wind, Joinville",
  umid_barra_w = "Humidity, Barra", vmax_barra_w = "Max wind, Barra",
  hs_medEst_w = "Wave height", mm_joiville_day = "Rain/day, Joinville",
  mm_barra_day = "Rain/day, Barra", mm_itapoa_e_day = "Rain/day, Itapoa")
st <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .10, "*", ""))))
num <- function(x) ifelse(is.na(x), "", gsub("-", "$-$", formatC(x, format = "f", digits = 3)))

eff <- read.csv("results/reestimacao_R/stop_effects_all_specs.csv")
dir.create("results/manuscript/tables", showWarnings = FALSE); dir.create("results/manuscript/sections", showWarnings = FALSE)
specs <- list(A_general = c("A_total", "general", "Estimand A, all matched vessels"),
              A_public  = c("A_total", "public", "Estimand A, public port"),
              B_general = c("B_conditional", "general", "Estimand B, all matched vessels"),
              B_public  = c("B_conditional", "public", "Estimand B, public port"))
inc <- character(0)
for (k in names(specs)) {
  sp <- specs[[k]]
  d <- read.csv(sprintf("results/reestimacao_R/full_regression_%s.csv", sub("_", "_", k)))
  terms <- unique(d$term)
  ns <- sapply(OUTCOMES, function(y) eff$n[eff$spec == sp[1] & eff$sample == sp[2] & eff$outcome == y][1])
  rows <- character(0)
  for (t in terms) {
    b <- se <- character(length(OUTCOMES))
    for (i in seq_along(OUTCOMES)) {
      r <- d[d$term == t & d$outcome == OUTCOMES[i], ]
      if (nrow(r)) { b[i] <- paste0(num(r$b), st(r$p)); se[i] <- paste0("(", num(r$se), ")") }
    }
    nm <- if (t %in% names(lab)) lab[[t]] else gsub("_", "\\\\_", t)
    rows <- c(rows, paste0(nm, " & ", paste(b, collapse = " & "), " \\\\"),
                    paste0(" & ", paste(se, collapse = " & "), " \\\\"))
  }
  tex <- c("\\begin{tabular}{l*{6}{c}}", "\\toprule",
    paste0(" & ", paste(sprintf("(%d)", 1:6), collapse = " & "), " \\\\"),
    paste0("Dependent variable (h) & ", paste(HEAD, collapse = " & "), " \\\\"), "\\midrule",
    rows, "\\midrule",
    paste0("Observations & ", paste(formatC(ns, big.mark = ",", format = "d"), collapse = " & "), " \\\\"),
    "\\bottomrule", "\\end{tabular}")
  f <- sprintf("results/manuscript/tables/table_full_regression_%s.tex", k)
  writeLines(tex, f)
  label <- paste0("tab:full_", tolower(k))
  inc <- c(inc, "\\begin{table}[p]", "\\centering\\footnotesize",
    sprintf("\\caption{Full second-stage regressions: %s}", sp[3]),
    sprintf("\\label{%s}", label),
    sprintf("\\resizebox{\\textwidth}{!}{\\input{tables/table_full_regression_%s}}", k),
    "\\par\\smallskip",
    "\\parbox{\\linewidth}{\\footnotesize\\textit{Source:} Research results. Weighted least squares on the matched sample, with the matching weights; standard errors in parentheses are clustered by year-month of the call. Reference categories: containers, year 2018, quarter 1, and terminal Itapoá (all-vessel samples) or Cais Público (public-port samples); terminal dummies that are constant within a sample are dropped. $^{*}p<0.10$; $^{**}p<0.05$; $^{***}p<0.01$.}",
    "\\end{table}", "")
}
writeLines(c("%% Needs \\usepackage{booktabs,graphicx}.", inc),
           "results/manuscript/sections/appendix_full_regressions.tex")
cat("written", length(specs), "tables and results/manuscript/sections/appendix_full_regressions.tex\n")
