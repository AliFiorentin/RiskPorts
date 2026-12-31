## =============================================================================
## 05_graphical_abstract.R -- Graphical abstract for the Research in
## Transportation Business & Management submission
##
## The Elsevier guidelines ask for an image of 531 x 1328 pixels (h x w) or
## proportionally more, readable at 5 x 13 cm. This script exports at 13 x 5 cm
## and 400 dpi, giving 2047 x 787 px, well above the minimum.
##
## Colours follow the Okabe-Ito palette used in the article figures, so the
## graphical abstract reads as part of the same set.
##
## Encoding: ASCII only.
## =============================================================================

PROJECT_ROOT <- if (file.exists(file.path("results", "manuscript", "figures"))) "." else ".."
OUT_DIR <- file.path(PROJECT_ROOT, "results", "manuscript", "figures")

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Requires ggplot2: install.packages(\"ggplot2\")", call. = FALSE)
}
library(ggplot2)

INK   <- "#1A1A1A"
GREY  <- "#6E6E6E"
BLUE  <- "#0072B2"
ORANG <- "#D55E00"
LIGHT <- "#F2F2F2"

## Panel boundaries on a 0-100 canvas
p1 <- c(2, 30)    # context
p2 <- c(34, 60)   # method
p3 <- c(64, 98)   # results

blocks <- data.frame(
  xmin = c(p1[1], p3[1]),
  xmax = c(p1[2], p3[2]),
  ymin = c(6, 6),
  ymax = c(94, 94)
)

## Effect sizes, public port (Table 2, estimand A)
bars <- data.frame(
  label = c("Time at berth", "Operation time"),
  hours = c(15.3, 18.6),
  y     = c(52, 36)
)
BAR_X0 <- 66.5
BAR_SC <- 1.00   # units of canvas per hour

g <- ggplot() +
  ## panel backgrounds
  geom_rect(data = blocks, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = LIGHT, colour = NA) +

  ## ---- panel 1: context -------------------------------------------------
  annotate("text", x = mean(p1), y = 84, label = "WEATHER STOPPAGES",
           size = 3.1, fontface = "bold", colour = INK) +
  annotate("text", x = mean(p1), y = 60, label = "1,280",
           size = 11, fontface = "bold", colour = BLUE) +
  annotate("text", x = mean(p1), y = 43,
           label = "of 4,332 vessel calls", size = 3.0, colour = INK) +
  annotate("text", x = mean(p1), y = 33,
           label = "29.5%", size = 3.4, fontface = "bold", colour = INK) +
  annotate("text", x = mean(p1), y = 17,
           label = "Sao Francisco do Sul port\ncomplex, Brazil, 2018-2021",
           size = 2.6, colour = GREY, lineheight = 1.15) +

  ## ---- panel 2: method --------------------------------------------------
  annotate("segment", x = p2[1] + 1, xend = p2[2] - 1, y = 50, yend = 50,
           colour = INK, linewidth = 0.6,
           arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
  annotate("text", x = mean(p2), y = 62,
           label = "Propensity score matching", size = 2.9,
           fontface = "bold", colour = INK) +
  annotate("text", x = mean(p2), y = 40,
           label = "matched sample, then regression\nwith meteorological controls",
           size = 2.5, colour = GREY, lineheight = 1.15) +

  ## ---- panel 3: results -------------------------------------------------
  annotate("text", x = mean(p3), y = 84, label = "EFFECT AT THE PUBLIC PORT",
           size = 3.1, fontface = "bold", colour = INK) +
  geom_rect(data = bars,
            aes(xmin = BAR_X0, xmax = BAR_X0 + hours * BAR_SC,
                ymin = y - 4.6, ymax = y + 4.6),
            fill = ORANG) +
  geom_text(data = bars, aes(x = BAR_X0 + hours * BAR_SC + 1.2, y = y,
                             label = sprintf("+%.1f h", hours)),
            hjust = 0, size = 3.0, fontface = "bold", colour = INK) +
  geom_text(data = bars, aes(x = BAR_X0, y = y + 8.0, label = label),
            hjust = 0, size = 2.5, colour = GREY) +
  ## The two closing figures are stacked, not side by side: the panel is too
  ## narrow to hold both on one line without overlapping.
  annotate("segment", x = BAR_X0, xend = p3[2] - 2, y = 25, yend = 25,
           colour = "#CCCCCC", linewidth = 0.4) +
  annotate("text", x = mean(p3), y = 19,
           label = "4,312 extra berth hours in 2021", size = 2.6, colour = GREY) +
  annotate("text", x = mean(p3), y = 12,
           label = "US$ 3.4 million of berth time", size = 3.3,
           fontface = "bold", colour = BLUE) +

  coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
  theme_void() +
  theme(plot.margin = margin(2, 2, 2, 2))

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

for (ext in c("pdf", "png", "tiff")) {
  f <- file.path(OUT_DIR, paste0("Graphical_Abstract.", ext))
  ggsave(f, g, width = 13, height = 5, units = "cm", dpi = 400)
  message("written: ", f)
}
