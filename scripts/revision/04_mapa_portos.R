# 04_mapa_portos.R
# Mapa de localização dos portos de São Francisco do Sul e Itapoá (SC)
# Saída: results/mapa_portos.png / .pdf
#
# Dados: limites municipais/estaduais (geobr/IBGE), países (Natural Earth),
# imagens de satélite Esri World Imagery (maptiles). Os polígonos das áreas
# portuárias são aproximações digitalizadas manualmente (WGS84).

library(sf)
library(ggplot2)
library(geobr)
library(rnaturalearth)
library(maptiles)
library(terra)
library(tidyterra)
library(ggspatial)
library(cowplot)

raiz <- if (file.exists("scripts/revision/04_mapa_portos.R")) "." else ".."
dir.create(file.path(raiz, "results"), showWarnings = FALSE)
sf_use_s2(FALSE)

# ---- Paleta ----------------------------------------------------------------
col_itapoa <- "#2ECC71"
col_sfs    <- "#B39DFF"
col_porto  <- "#FF5A1F"
col_caixa  <- "#FF5A1F"

# ---- Dados vetoriais -------------------------------------------------------
muni  <- st_transform(read_municipality(code_muni = "SC", year = 2020, showProgress = FALSE), 4326)
nome  <- iconv(muni$name_muni, to = "ASCII//TRANSLIT")
sfs    <- muni[grepl("Francisco do Sul", nome, ignore.case = TRUE), ]
itapoa <- muni[grepl("Itapoa", nome, ignore.case = TRUE), ]

estados <- st_transform(read_state(code_state = "all", year = 2020, showProgress = FALSE), 4326)
sc_est  <- estados[estados$abbrev_state == "SC", ]
viz     <- estados[estados$abbrev_state %in% c("PR", "RS"), ]

am_sul <- st_transform(ne_countries(continent = "South America", scale = "medium",
                                    returnclass = "sf"), 4326)
brasil <- am_sul[am_sul$iso_a3 == "BRA", ]

poly <- function(m) st_sfc(st_polygon(list(rbind(m, m[1, ]))), crs = 4326)
porto_itapoa <- poly(matrix(c(-48.6144, -26.1670,
                              -48.6007, -26.1806,
                              -48.6021, -26.1845,
                              -48.6166, -26.1735), ncol = 2, byrow = TRUE))
porto_sfs <- poly(matrix(c(-48.6415, -26.2355,
                           -48.6350, -26.2345,
                           -48.6310, -26.2420,
                           -48.6345, -26.2490,
                           -48.6420, -26.2470,
                           -48.6445, -26.2410), ncol = 2, byrow = TRUE))
portos <- st_sf(porto = c("Port of Itapoá", "Port of São Francisco do Sul"),
                geometry = c(porto_itapoa, porto_sfs))

# ---- Extensões e imagens ---------------------------------------------------
bb_main <- c(xmin = -48.700, xmax = -48.545, ymin = -26.280, ymax = -26.100)
bb_sc   <- c(xmin = -54.2,   xmax = -47.6,   ymin = -29.6,   ymax = -25.6)
bb_am   <- c(xmin = -82,     xmax = -34,     ymin = -56,     ymax = 13)
caixa   <- st_as_sfc(st_bbox(bb_main, crs = 4326))

tiles <- function(bb, zoom) {
  get_tiles(st_as_sfc(st_bbox(bb, crs = 4326)), provider = "Esri.WorldImagery",
            zoom = zoom, crop = TRUE)
}
r_main <- tiles(bb_main, 14)
r_sc   <- tiles(bb_sc, 7)
r_am   <- tiles(bb_am, 4)

# Rótulo de painel "(a)" dentro do mapa, em caixa escura
tag <- function(x, y, txt) {
  annotate("label", x = x, y = y, label = txt, hjust = 0, vjust = 1, size = 3.4,
           fontface = "bold", colour = "white", fill = alpha("black", 0.55),
           linewidth = 0, label.padding = unit(0.18, "lines"))
}
borda <- theme(panel.border = element_rect(colour = "grey15", fill = NA, linewidth = 0.7))

# ---- (a) Mapa principal ----------------------------------------------------
p_main <- ggplot() +
  geom_spatraster_rgb(data = r_main, maxcell = 6e6) +
  geom_sf(data = itapoa, fill = NA, colour = col_itapoa, linewidth = 0.7, linetype = "dashed") +
  geom_sf(data = sfs,    fill = NA, colour = col_sfs,    linewidth = 0.7, linetype = "dashed") +
  geom_sf(data = portos, fill = alpha(col_porto, 0.15), colour = col_porto, linewidth = 1) +
  annotate("label", x = -48.6190, y = -26.1745, label = "Port of Itapoá", hjust = 1,
           size = 3, fontface = "bold", colour = "#B23A00",
           fill = alpha("white", 0.88), linewidth = 0) +
  annotate("label", x = -48.6335, y = -26.2535, label = "Port of São Francisco do Sul",
           hjust = 0, size = 3, fontface = "bold", colour = "#B23A00",
           fill = alpha("white", 0.88), linewidth = 0) +
  annotate("text", x = -48.693, y = -26.1195, label = "ITAPOÁ", hjust = 0, vjust = 1,
           size = 3.2, fontface = "italic", colour = col_itapoa) +
  annotate("text", x = -48.552, y = -26.2735, label = "SÃO FRANCISCO DO SUL", hjust = 1,
           size = 3.2, fontface = "italic", colour = col_sfs) +
  tag(-48.697, -26.1025, "(a)") +
  annotation_scale(location = "bl", width_hint = 0.3, style = "ticks",
                   bar_cols = c("black", "white"), text_col = "white",
                   line_col = "white", text_cex = 0.8, pad_x = unit(0.25, "cm"),
                   pad_y = unit(0.25, "cm")) +
  annotation_north_arrow(location = "tr", which_north = "true",
                         height = unit(1.1, "cm"), width = unit(0.9, "cm"),
                         style = north_arrow_fancy_orienteering(
                           text_size = 7, line_col = "white",
                           fill = c("white", "white"), text_col = "white")) +
  scale_x_continuous(breaks = seq(-48.70, -48.55, 0.05),
                     labels = function(x) paste0(abs(x), "°W")) +
  scale_y_continuous(breaks = seq(-26.25, -26.10, 0.05),
                     labels = function(x) paste0(abs(x), "°S")) +
  coord_sf(xlim = bb_main[c("xmin", "xmax")], ylim = bb_main[c("ymin", "ymax")],
           expand = FALSE) +
  labs(caption = "Imagery: Esri, Maxar, Earthstar Geographics, and the GIS User Community") +
  theme_minimal(base_size = 8) + borda +
  theme(panel.grid = element_blank(), axis.title = element_blank(),
        axis.text = element_text(colour = "grey20"),
        plot.caption = element_text(size = 5.5, colour = "grey40", margin = margin(t = 3)),
        plot.margin = margin(0, 2, 0, 0))

# ---- (b) Santa Catarina ----------------------------------------------------
p_sc <- ggplot() +
  geom_spatraster_rgb(data = r_sc, maxcell = 3e6) +
  geom_sf(data = viz, fill = NA, colour = alpha("white", 0.7), linewidth = 0.25) +
  geom_sf(data = sc_est, fill = alpha("white", 0.22), colour = NA) +
  geom_sf(data = muni, fill = NA, colour = alpha("white", 0.5), linewidth = 0.07) +
  geom_sf(data = itapoa, fill = col_itapoa, colour = NA) +
  geom_sf(data = sfs,    fill = col_sfs,    colour = NA) +
  geom_sf(data = sc_est, fill = NA, colour = "white", linewidth = 0.3) +
  geom_sf(data = caixa, fill = NA, colour = col_caixa, linewidth = 0.8) +
  annotate("text", x = -51.6, y = -25.85, label = "PARANÁ", size = 2.1, colour = "white") +
  annotate("text", x = -52.6, y = -29.2, label = "RIO GRANDE\nDO SUL", size = 2.1,
           colour = "white", lineheight = 0.9) +
  annotate("text", x = -50.7, y = -27.3, label = "SANTA CATARINA", size = 2.5,
           fontface = "bold", colour = "white") +
  annotate("text", x = -48.2, y = -28.3, label = "Atlantic\nOcean", size = 2.1,
           fontface = "italic", colour = "white", lineheight = 0.9) +
  tag(bb_sc[["xmin"]] + 0.1, bb_sc[["ymax"]] - 0.1, "(b)") +
  coord_sf(xlim = bb_sc[c("xmin", "xmax")], ylim = bb_sc[c("ymin", "ymax")], expand = FALSE) +
  theme_void() + borda + theme(plot.margin = margin(0, 0, 0, 0))

# ---- (c) América do Sul ----------------------------------------------------
p_am <- ggplot() +
  geom_spatraster_rgb(data = r_am, maxcell = 3e6) +
  geom_sf(data = am_sul, fill = alpha("white", 0.22), colour = "white", linewidth = 0.15) +
  geom_sf(data = brasil, fill = alpha("white", 0.42), colour = "white", linewidth = 0.25) +
  geom_sf(data = sc_est, fill = col_caixa, colour = col_caixa, linewidth = 0.4) +
  annotate("text", x = -55, y = -10, label = "BRAZIL", size = 2.6, fontface = "bold",
           colour = "grey10") +
  tag(bb_am[["xmin"]] + 1, bb_am[["ymax"]] - 1, "(c)") +
  coord_sf(xlim = bb_am[c("xmin", "xmax")], ylim = bb_am[c("ymin", "ymax")], expand = FALSE) +
  theme_void() + borda + theme(plot.margin = margin(0, 0, 0, 0))

# ---- Montagem --------------------------------------------------------------
W <- 7.0; H <- 5.5
fig <- ggdraw() +
  draw_plot(p_main, x = 0.025, y = 0.00, width = 0.62, height = 1) +
  draw_plot(p_am, x = 0.685, y = 0.396, width = 0.30, height = 0.593) +
  draw_plot(p_sc, x = 0.685, y = 0.057, width = 0.30, height = 0.262)

ggsave(file.path(raiz, "results", "mapa_portos.png"), fig,
       width = W, height = H, dpi = 300, bg = "white")
ggsave(file.path(raiz, "results", "mapa_portos.pdf"), fig,
       width = W, height = H, bg = "white")
message("OK: results/mapa_portos.png")
