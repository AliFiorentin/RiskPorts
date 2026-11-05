## =============================================================================
## 09_balanco_figuras_R.R -- balance and common-support figures/tables for the
## re-estimated propensity score (referee points 1, 7).
## Needs the output of scripts/revision/07_reestimacao_revisao.R (matching_objects.rds).
## Writes results/manuscript/figures/Figure_1_rev.{pdf,png}, Figure_2_rev.{pdf,png},
##        results/manuscript/tables/table_balance_rev.{csv,tex}.  Existing figures are untouched.
## Run from the repository root.
## =============================================================================
lib <- Sys.getenv("R_LIBS_USER"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({library(MatchIt); library(cobalt); library(ggplot2)})

obj <- readRDS("results/reestimacao_R/matching_objects.rds")
d <- obj$d; m0 <- obj$m0; m1 <- obj$m1
dir.create("results/manuscript/figures", showWarnings = FALSE); dir.create("results/manuscript/tables", showWarnings = FALSE)

covs <- c("cargo", "d_carga2", "d_carga3", "d_carga4", "p_publico", "terminais", "exp_logstay",
          "yf", "qf", "umid_joiville_w", "vmax_joiville_w", "umid_barra_w", "vmax_barra_w",
          "hs_medEst_w", "mm_joiville_day", "mm_barra_day", "mm_itapoa_e_day")
lab <- c(cargo = "Cargo volume (kt)", d_carga2 = "General cargo", d_carga3 = "Liquid/gas bulk",
         d_carga4 = "Dry bulk", p_publico = "Public port", terminais = "Terminal",
         exp_logstay = "Expected log stay", umid_joiville_w = "Humidity, Joinville",
         vmax_joiville_w = "Max wind, Joinville", umid_barra_w = "Humidity, Barra",
         vmax_barra_w = "Max wind, Barra", hs_medEst_w = "Wave height",
         mm_joiville_day = "Rain/day, Joinville", mm_barra_day = "Rain/day, Barra",
         mm_itapoa_e_day = "Rain/day, Itapoa")
PT <- Sys.getenv("RP_LANG") == "pt"; SUF <- if (PT) "_pt" else ""   # RP_LANG=pt: rotulos em portugues (*_pt)
if (PT) lab <- c(cargo = "Volume de carga (kt)", d_carga2 = "Carga geral", d_carga3 = "Granel liquido/gas",
         d_carga4 = "Granel solido", p_publico = "Porto publico", terminais = "Terminal",
         exp_logstay = "Log da estadia esperada", umid_joiville_w = "Umidade, Joinville",
         vmax_joiville_w = "Vento max., Joinville", umid_barra_w = "Umidade, Barra",
         vmax_barra_w = "Vento max., Barra", hs_medEst_w = "Altura de ondas",
         mm_joiville_day = "Chuva/dia, Joinville", mm_barra_day = "Chuva/dia, Barra",
         mm_itapoa_e_day = "Chuva/dia, Itapoa")
for (y in 2018:2021) lab[paste0("yf_", y)] <- paste(if (PT) "Ano" else "Year", y)
for (q in 1:4) lab[paste0("qf_", q)] <- paste0(if (PT) "Trimestre " else "Quarter ", q)

bt <- bal.tab(d[, covs], treat = d$parada,
              weights = list("Original PS" = m0, "Revised PS" = m1),
              s.d.denom = "treated", un = TRUE, continuous = "std", binary = "std",
              abs = FALSE, thresholds = c(m = 0.1), disp.means = TRUE)
B <- bt$Balance
write.csv(B, "results/reestimacao_R/balance_cobalt.csv")
cat("max |SMD| unadjusted / original PS / revised PS:\n")
print(round(sapply(c("Diff.Un", "Diff.Original PS", "Diff.Revised PS"),
                   function(k) max(abs(B[[k]]), na.rm = TRUE)), 3))
print(round(B[, c("Diff.Un", "Diff.Original PS", "Diff.Revised PS")], 3))

CORES <- c("#000000", "#E69F00", "#009E73"); FORMAS <- c(16, 17, 15)
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
                                           legend.position = "bottom", legend.title = element_blank()))
fig1 <- love.plot(bt, abs = TRUE, var.names = lab, thresholds = c(m = 0.1), stars = "raw",
                  colors = CORES, shapes = FORMAS, title = NULL, sample.names = if (PT) c("Nao ajustado", "PS original", "PS revisado") else c("Unadjusted", "Original PS", "Revised PS"))
ggsave(paste0("results/manuscript/figures/Figure_1_rev", SUF, ".pdf"), fig1, width = 8, height = 6.5)
ggsave(paste0("results/manuscript/figures/Figure_1_rev", SUF, ".png"), fig1, width = 8, height = 6.5, dpi = 600)

## m1$distance is the linear predictor (link = "linear.logit"), which reaches -180 where a terminal
## never has a stoppage; plot the propensity score as a probability instead.
sc <- data.frame(ps = plogis(m1$distance), treat = factor(m1$treat, 0:1, if (PT) c("Controle (sem parada)", "Tratado (parada)") else c("Control (no stoppage)", "Treated (stoppage)")),
                 w = m1$weights)
sc2 <- rbind(transform(sc, stage = if (PT) "Antes do pareamento" else "Before matching", w = 1), transform(sc[sc$w > 0, ], stage = if (PT) "Depois do pareamento" else "After matching"))
sc2$stage <- factor(sc2$stage, if (PT) c("Antes do pareamento", "Depois do pareamento") else c("Before matching", "After matching"))
sc2$w <- ave(sc2$w, sc2$stage, sc2$treat, FUN = function(x) x / sum(x))   # each group integrates to 1
fig2 <- ggplot(sc2, aes(ps, weight = w, fill = treat, colour = treat)) +
  geom_density(alpha = 0.45, adjust = 1.2, bounds = c(0, 1)) + facet_wrap(~ stage) +
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) + scale_colour_manual(values = c("#E69F00", "#56B4E9")) +
  labs(x = if (PT) "Escore de propensao (modelo revisado)" else "Propensity score (revised model)", y = if (PT) "Densidade" else "Density") + coord_cartesian(xlim = c(0, 1))
ggsave(paste0("results/manuscript/figures/Figure_2_rev", SUF, ".pdf"), fig2, width = 7.5, height = 4)
ggsave(paste0("results/manuscript/figures/Figure_2_rev", SUF, ".png"), fig2, width = 7.5, height = 4, dpi = 600)

if (PT) { cat("done (pt)\n"); quit(save = "no") }
## LaTeX balance table: standardized mean differences
nm <- rownames(B); nm2 <- ifelse(nm %in% names(lab), lab[nm], nm)
f <- function(x) formatC(x, format = "f", digits = 3)
tex <- c("\\begin{tabular}{lccc}", "\\toprule",
         "Covariate & Unadjusted & Original PS & Revised PS \\\\", "\\midrule",
         paste0(nm2, " & ", f(B$Diff.Un), " & ", f(B[["Diff.Original PS"]]), " & ", f(B[["Diff.Revised PS"]]), " \\\\"),
         "\\bottomrule", "\\end{tabular}")
writeLines(tex, "results/manuscript/tables/table_balance_rev.tex")
write.csv(data.frame(covariate = nm2, B[, c("Diff.Un", "Diff.Original PS", "Diff.Revised PS")]),
          "results/manuscript/tables/table_balance_rev.csv", row.names = FALSE)
cat("done\n")
