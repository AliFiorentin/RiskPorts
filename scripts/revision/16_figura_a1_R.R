## =============================================================================
## 16_figura_a1_R.R -- Figure A.1 (three panels) in the style of Figure 1 (Results): absolute standardized mean
## differences for the unadjusted sample and the three matching algorithms of the original specification
## (specifications of scripts/revision/02_psm_algoritmos.R). Writes results/manuscript/figures/Figure_A1{a,b,c}_rev.{pdf,png}.
## Run from the repository root.
## =============================================================================
lib <- Sys.getenv("R_LIBS_USER"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({library(haven); library(MatchIt); library(cobalt); library(ggplot2)})
set.seed(20260101)
d <- subset(as.data.frame(read_dta("data/baserisk1.dta")), ano >= 2018)
d$movimentacao2 <- d$movimentacao^2
f1 <- parada ~ movimentacao + movimentacao2 + d_carga1 + d_carga2 + d_carga3 + d_carga4 + p_publico
f2 <- parada ~ movimentacao + movimentacao2 + terminais + d_carga1 + d_carga2 + d_carga3 + d_carga4 + p_publico
m_nn  <- matchit(f1, data = d, method = "nearest", m.order = "largest", replace = TRUE)
m_opt <- matchit(f1, data = d, distance = "glm", method = "full", estimand = "ATE")
m_rad <- matchit(f2, data = d, distance = "glm", method = "optimal", ratio = 2)
covs <- c("movimentacao", "movimentacao2", "terminais", "d_carga1", "d_carga2", "d_carga3", "d_carga4", "p_publico")
lab <- c(movimentacao = "Cargo (tons)", movimentacao2 = "Cargo squared", terminais = "Terminal",
         d_carga1 = "Cargo type 1 (containers)", d_carga2 = "Cargo type 2 (general)", d_carga3 = "Cargo type 3 (liquid/gas bulk)",
         d_carga4 = "Cargo type 4 (dry bulk)", p_publico = "Public port")
PT <- Sys.getenv("RP_LANG") == "pt"; SUF <- if (PT) "_pt" else ""
if (PT) lab <- c(movimentacao = "Carga (t)", movimentacao2 = "Carga ao quadrado", terminais = "Terminal",
         d_carga1 = "Tipo 1 (conteineres)", d_carga2 = "Tipo 2 (geral)", d_carga3 = "Tipo 3 (granel liquido/gas)",
         d_carga4 = "Tipo 4 (granel solido)", p_publico = "Porto publico")
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
                                           legend.position = "bottom", legend.title = element_blank()))
## one figure per algorithm, same style as Figure 1 (Results); common x axis to allow comparison
one <- function(m, nm, file) {
  bt <- bal.tab(d[, covs], treat = d$parada, weights = list(Matched = m),
                s.d.denom = "treated", un = TRUE, continuous = "std", binary = "std", abs = FALSE, thresholds = c(m = 0.1))
  fig <- love.plot(bt, abs = TRUE, var.names = lab, thresholds = c(m = 0.1), stars = "raw",
                   colors = c("#000000", "#009E73"), shapes = c(16, 15), title = NULL,
                   sample.names = c(if (PT) "Nao ajustado" else "Unadjusted", nm)) +
    scale_x_continuous(limits = c(0, 4.7)) + xlab(if (PT) "Diferenca media padronizada absoluta" else "Absolute standardized mean difference")
  ggsave(paste0("results/manuscript/figures/", file, SUF, ".pdf"), fig, width = 8, height = 3.2)
  ggsave(paste0("results/manuscript/figures/", file, SUF, ".png"), fig, width = 8, height = 3.2, dpi = 600)
  print(round(bt$Balance[, grep("^Diff", names(bt$Balance))], 3))
}
one(m_nn,  if (PT) "Vizinho mais proximo" else "Nearest neighbor", "Figure_A1a_rev")
one(m_opt, if (PT) "Otimo" else "Optimal",          "Figure_A1b_rev")
one(m_rad, if (PT) "Raio" else "Radius",           "Figure_A1c_rev")
