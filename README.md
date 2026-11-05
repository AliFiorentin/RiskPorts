# RiskPorts

Data and code for **"Climate Variables and the Costs Generated for the Port Sector: The Case of a Port in Southern Brazil"**, under revision at *Research in Transportation Business & Management* (manuscript RTBM-D-26-02053).

The study estimates the operational delays and the opportunity cost caused by weather-related stoppages at the São Francisco do Sul port complex (Santa Catarina, Brazil), combining port operations records with meteorological and wave data. Identification relies on **Propensity Score Matching** followed by regression with meteorological controls.

## What is here

```
data/
  baserisk1.dta        analysis dataset: 4,332 vessel calls, 2018-2021
  README.md            codebook and provenance
scripts/
  01_matching_psm.R    propensity score, matching, and all regressions
  02_psm_algorithms.R  covariate balance for the three matching algorithms
  03_final_analysis.do logit/probit models and marginal effects (Stata)
  04_article_figures.R publication figures and the appendix balance table
  revision/            scripts added for the revised manuscript (see below)
results/
  reestimacao_R/       output of the revised estimation (csv), main specification
  reestimacao_R_single/, reestimacao_R_psnowx/   sensitivity runs
  manuscript/          tables and figures written by the revision scripts
```

## Revised analysis (referee-driven)

Scripts in `scripts/revision/` re-estimate the effect with the design requested by the referees:
propensity score estimated ex ante (year, quarter, terminal, expected stay, weather), exact matching
on terminal x tercile of expected stay with a 0.2 sd caliper, three estimands (A total effect,
B conditional on weather, C weather effect and mediated share), corrected Rosenbaum bounds, and
the opportunity cost. Run from the repository root, in order:

```
Rscript scripts/revision/07_reestimacao_revisao.R     # estimation -> results/reestimacao_R/
Rscript scripts/revision/09_balanco_figuras_R.R       # balance figures and table
Rscript scripts/revision/10_custo_oportunidade_R.R    # opportunity cost and break-even investment (Section 4.4, Tables 6 and 7)
Rscript scripts/revision/11_apendice_regressoes_R.R   # full regressions (appendix)
Rscript scripts/revision/12_tabelas_manuscrito_R.R    # manuscript tables
Rscript scripts/revision/16_figura_a1_R.R             # Figure A.1 (balance by algorithm)
Rscript scripts/revision/05_graphical_abstract.R       # graphical abstract (uses the headline numbers)
Rscript scripts/revision/04_mapa_portos.R             # study-area map (needs internet; geobr, maptiles)
```

Sensitivity runs (environment variables on script 07): `RP_SINGLE_CALL=1` (vessels with a single call in
the period) and `RP_PS_NOWX=1` (propensity score that excludes every weather variable of the stay, a
sensitivity to the window of the weather measurement). The main results use `baserisk1.dta` as is.

Additional packages: `sandwich`, `lmtest`, `MatchIt`, `cobalt`, `haven`, `dplyr`; for the map, `sf`,
`geobr`, `rnaturalearth`, `maptiles`, `terra`, `tidyterra`, `ggspatial`, `cowplot`. The seed in
script 07 is fixed, so the csv files in `results/` should reproduce. `matching_objects.rds`
(about 6 MB, produced by script 07) is not shipped; scripts 09, 10 and 12 read it.

## Reproducing the results

The analysis runs in **R** (tested on 4.6.1); one script requires **Stata**.

```r
install.packages(c("haven", "MatchIt", "cobalt", "optmatch", "Matching",
                   "rbounds", "ggplot2", "lmtest", "sandwich", "dplyr"))
```

Run in order. Scripts `01` and `02` reproduce the estimates and the balance
diagnostics; `04` regenerates the figures and the appendix table as they appear
in the paper.

```r
source("scripts/01_matching_psm.R")
source("scripts/02_psm_algorithms.R")
source("scripts/04_article_figures.R")
```

`04_article_figures.R` is self-contained and can be run on its own.

### One caveat on exact reproduction

Nearest-neighbour matching **with replacement** breaks ties at random, and the
original analysis did not set a seed. Point estimates in Table 2 of the paper
reproduce exactly; the Rosenbaum bounds in Table 3 are sensitive to the draw
(at $\Gamma = 1.6$ the bound ranges from 0.71 to 0.99 across seeds). Script `04`
sets a seed so that its output is stable.

## Data sources and availability

**Port operations** — originally extracted from the public waterway statistics
of the Brazilian National Waterway Transportation Agency (ANTAQ),
<https://www.gov.br/antaq/>. **This extraction is no longer reproducible from
the source:** ANTAQ has restructured its statistical system and discontinued
publication of the port revenue variable used in the opportunity cost
estimates. The dataset deposited here preserves the version used in the
analysis.

**Meteorological series** — provided by the Center for Information on Water and
Meteorological Resources of Santa Catarina (EPAGRI/CIRAM),
<https://ciram.epagri.sc.gov.br/>. The values matched to each vessel call are
included in `data/baserisk1.dta`. The original station-level series are not
redistributed here and may be obtained from EPAGRI/CIRAM upon request.

**Wave data** — significant wave height simulated under the "Riskports" project.

## Citation

Please cite the article. If you use the dataset or the code directly, please
also cite this repository through its archived DOI.

## License

Code is released under the MIT License. The dataset is released under
CC BY 4.0. See `LICENSE`.
