#!/usr/bin/env Rscript
# Figure 1b-f (R1) -- update published panels with FINAL verified data.
# Layout, colours, typography and panel geometry inherited from submission Fig.1.
lib <- Sys.getenv("RLIB", unset = "PLANTS_R1_ROOT/outputs/Figure1_v4/rlib")
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(scales)
  library(patchwork); library(sf); library(rnaturalearth); library(ggrepel)
  library(grid); library(svglite)
})

ROOT <- "PLANTS_R1_ROOT/outputs/Figure1_v4"
source(file.path(ROOT, "code", "00_theme.R"))
PD <- file.path(ROOT, "data_panel")
FIG <- file.path(ROOT, "figures")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

FONT <- "Helvetica"
TEXT_TINY <- FS_BODY; TEXT_SMALL <- FS_BODY; TEXT_NORMAL <- FS_TITLE
COL_GREY <- "#D0D0D0"; COL_BLUE <- "#3182BD"; COL_DARK <- "#222222"
DNA_RNA_COLS <- c(DNA = "#4DBBD5", RNA = "#E64B35")
DIM_COLS <- c("Virus family" = "#4DBBD5", "Host family" = "#E64B35", Country = "#555555")
CONTINENT_COLS <- c(Asia = "#E64B35", Europe = "#4DBBD5", Americas = "#00A087",
                    Africa = "#3C5488", Oceania = "#F39B7F")
MAP_COLS <- c("#EFF3FF", "#BDD7E7", "#6BAED6", "#3182BD", "#08519C")
BC_H <- 66; MAP_H <- 74; BOT_H <- 54
BC_W <- c(90, 90); BOT_W <- c(70, 110)
PUB_THEME <- function() {
  theme_classic(base_size = TEXT_NORMAL, base_family = FONT) +
    theme(plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
          axis.title = element_text(size = TEXT_NORMAL, face = "bold", colour = "black"),
          axis.text = element_text(size = TEXT_SMALL, colour = "black"),
          axis.line = element_line(linewidth = 0.45, colour = "black"),
          axis.ticks = element_line(linewidth = 0.42, colour = "black"),
          axis.ticks.length = grid::unit(1.4, "mm"),
          legend.title = element_text(size = TEXT_SMALL, face = "bold", colour = "black"),
          legend.text = element_text(size = TEXT_SMALL, colour = "black"),
          legend.key = element_blank(), strip.background = element_blank(),
          strip.text = element_text(size = TEXT_SMALL, face = "bold", colour = "black"),
          panel.grid = element_blank(), panel.border = element_blank(),
          plot.margin = margin(4, 5, 4, 5))
}
rd <- function(f) readr::read_tsv(file.path(PD, f), show_col_types = FALSE, progress = FALSE)

export <- function(p, stem, w, h) {
  ggplot2::ggsave(file.path(FIG, paste0(stem, ".pdf")), plot = p, width = w, height = h, units = "mm",
                  device = grDevices::pdf, bg = "white", limitsize = FALSE)
  svglite::svglite(file.path(FIG, paste0(stem, ".svg")), width = w / 25.4, height = h / 25.4,
                   system_fonts = list(sans = FONT, Helvetica = FONT))
  print(p); dev.off()
  ggplot2::ggsave(file.path(FIG, paste0(stem, "_preview.png")), plot = p, width = w, height = h,
                  units = "mm", dpi = 300, bg = "white", limitsize = FALSE)
}

# ---- b: virus families ------------------------------------------------------
vb <- rd("panelB_02_top20_virus_families_typed.tsv") |>
  mutate(virus_family = factor(virus_family, levels = rev(virus_family)),
         virus_type = factor(virus_type, levels = c("DNA", "RNA")))
pB <- ggplot(vb, aes(x = virus_family, y = vc80_n, fill = virus_type)) +
  geom_col(width = 0.66) +
  geom_text(aes(label = comma(vc80_n)), hjust = -0.08, family = FONT,
            size = TEXT_TINY / ggplot2::.pt, colour = "black") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = DNA_RNA_COLS, breaks = c("DNA", "RNA"), drop = FALSE, name = "Genome type") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.16))) +
  labs(x = NULL, y = "Number of VC80s") + PUB_THEME() +
  theme(axis.text.y = element_text(size = TEXT_SMALL, face = "italic", margin = margin(r = 1.5)),
        panel.grid.major.x = element_line(linewidth = 0.22, colour = "grey90"),
        legend.position = c(0.82, 0.18), legend.direction = "vertical",
        legend.background = element_rect(fill = scales::alpha("white", 0.84), colour = NA),
        legend.key.width = grid::unit(4.8, "mm"), legend.key.height = grid::unit(3.2, "mm"),
        legend.spacing.y = grid::unit(0.6, "mm"), plot.margin = margin(4, 18, 4, 4))

# ---- c: host families -------------------------------------------------------
hc <- rd("panelC_01_top20_host_families.tsv") |>
  mutate(host_family = factor(host_family, levels = rev(host_family)))
pC <- ggplot(hc, aes(x = host_family, y = association_n)) +
  geom_col(width = 0.66, fill = "grey38") +
  geom_text(aes(label = comma(association_n)), hjust = -0.07, family = FONT,
            size = TEXT_TINY / ggplot2::.pt, colour = "black") +
  coord_flip(clip = "off") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.20))) +
  labs(x = NULL, y = "Virus-host association records") + PUB_THEME() +
  theme(axis.text.y = element_text(size = TEXT_SMALL, face = "plain"),
        panel.grid.major.x = element_line(linewidth = 0.22, colour = "grey90"),
        plot.margin = margin(4, 28, 4, 4))

# ---- d: map + continent inset ----------------------------------------------
world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  mutate(join_iso3 = case_when(
    !is.na(iso_a3) & iso_a3 != "-99" & nzchar(iso_a3) ~ iso_a3,
    !is.na(adm0_a3) & adm0_a3 != "-99" & nzchar(adm0_a3) ~ adm0_a3,
    TRUE ~ NA_character_))
if (is.na(sf::st_crs(world_sf))) sf::st_crs(world_sf) <- 4326
normalize_country_key <- function(x) {
  x <- iconv(as.character(x), from = "", to = "ASCII//TRANSLIT")
  x <- tolower(trimws(x)); x <- gsub("&", " and ", x, fixed = TRUE)
  x <- gsub("[^a-z0-9]+", " ", x); x <- gsub("\\s+", " ", x); trimws(x)
}
country_map <- rd("panelD_01_country.tsv") |>
  mutate(name_key = normalize_country_key(country), map_iso3 = NA_character_,
         matched_world_name = NA_character_, match_field = NA_character_, match_method = NA_character_)
world_attr <- sf::st_drop_geometry(world_sf)
match_fields <- intersect(c("admin", "name", "name_long", "geounit", "subunit", "formal_en"), names(world_attr))
for (fld in match_fields) {
  lookup <- tibble(matched_world_name = as.character(world_attr[[fld]]), join_iso3 = as.character(world_attr$join_iso3)) |>
    mutate(name_key = normalize_country_key(matched_world_name)) |>
    filter(!is.na(join_iso3), nzchar(join_iso3), !is.na(name_key), nzchar(name_key),
           !is.na(matched_world_name), nzchar(matched_world_name)) |>
    distinct(name_key, join_iso3, .keep_all = TRUE)
  uq <- lookup |> group_by(name_key) |> summarise(n_iso = n_distinct(join_iso3), .groups = "drop") |>
    filter(n_iso == 1) |> pull(name_key)
  lookup <- lookup |> filter(name_key %in% uq) |> arrange(name_key) |> group_by(name_key) |> slice_head(n = 1) |> ungroup()
  mm <- match(country_map$name_key, lookup$name_key)
  fill <- is.na(country_map$map_iso3) & !is.na(mm)
  if (any(fill)) {
    country_map$map_iso3[fill] <- lookup$join_iso3[mm[fill]]
    country_map$matched_world_name[fill] <- lookup$matched_world_name[mm[fill]]
    country_map$match_field[fill] <- fld
    country_map$match_method[fill] <- paste0("NaturalEarth:", fld)
  }
}
write_tsv(country_map |> mutate(matched_world = !is.na(map_iso3) & nzchar(map_iso3)) |>
            select(country, continent, association_n, map_iso3, matched_world_name, match_method, matched_world) |>
            arrange(desc(association_n)),
          file.path(FIG, "Figure1d_map_join_QC_v4.tsv"), progress = FALSE)
country_map_for_join <- country_map |> filter(!is.na(map_iso3), nzchar(map_iso3)) |>
  group_by(map_iso3) |> summarise(country = paste(unique(country), collapse = "; "),
                                  association_n = sum(association_n, na.rm = TRUE), .groups = "drop")
world_plot <- world_sf |> left_join(country_map_for_join, by = c("join_iso3" = "map_iso3"))
label_pts <- suppressWarnings(world_plot |> filter(!is.na(association_n), association_n > 0) |>
  arrange(desc(association_n)) |> slice_head(n = 6) |>
  st_transform(3857) |> st_point_on_surface() |> st_transform(4326))
xy <- st_coordinates(label_pts)
label_df <- st_drop_geometry(label_pts) |>
  mutate(lon = xy[, 1], lat = xy[, 2], label = paste0(country, "\n", comma(association_n)))
map_breaks <- function(x) { x <- x[is.finite(x) & x > 0]; 10^(floor(log10(min(x))):ceiling(log10(max(x)))) }
pD_map <- ggplot() +
  geom_sf(data = world_plot, aes(fill = association_n), colour = "grey88", linewidth = 0.10) +
  ggrepel::geom_text_repel(data = label_df, aes(x = lon, y = lat, label = label), family = FONT,
                           size = TEXT_TINY / ggplot2::.pt, fontface = "bold", colour = "white",
                           bg.color = scales::alpha("black", 0.55), bg.r = 0.12,
                           min.segment.length = 0, segment.size = 0.18, segment.color = "grey35",
                           box.padding = 0.26, point.padding = 0.10, max.overlaps = Inf, seed = 20260818) +
  scale_fill_gradientn(colours = MAP_COLS, trans = "log10", breaks = map_breaks(country_map$association_n),
                       labels = comma, na.value = "grey96", name = "Association records") +
  coord_sf(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
  theme_void(base_family = FONT, base_size = TEXT_NORMAL) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = TEXT_SMALL, face = "bold"),
        legend.text = element_text(size = TEXT_SMALL),
        legend.key.width = grid::unit(9.2, "mm"), legend.key.height = grid::unit(2.4, "mm"),
        plot.margin = margin(2, 2, 2, 2))
ci <- rd("panelD_03_continent_percent.tsv") |>
  mutate(continent = factor(continent, levels = c("Asia", "Americas", "Europe", "Africa", "Oceania")))
pD_inset <- ggplot(ci, aes(x = continent, y = percent_of_continent_known, fill = continent)) +
  geom_col(width = 0.60) +
  geom_text(aes(y = percent_of_continent_known + 0.018,
                label = percent(percent_of_continent_known, accuracy = 0.1)),
            family = FONT, size = TEXT_TINY / ggplot2::.pt, vjust = 0) +
  scale_fill_manual(values = CONTINENT_COLS[levels(ci$continent)], guide = "none", drop = FALSE) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(limits = c(0, 0.65), breaks = c(0, 0.20, 0.40, 0.60),
                     labels = percent_format(accuracy = 10), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_classic(base_family = FONT, base_size = TEXT_TINY) +
  theme(axis.text.x = element_text(size = TEXT_TINY, angle = 35, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = TEXT_TINY), axis.line = element_line(linewidth = 0.24),
        axis.ticks = element_line(linewidth = 0.24), panel.background = element_blank(),
        plot.background = element_blank(), plot.margin = margin(2, 0, 0, 0))
pD <- pD_map + patchwork::inset_element(pD_inset, left = -0.010, bottom = 0.012,
                                        right = 0.225, top = 0.355, align_to = "panel")

# ---- e: cumulative evidence ------------------------------------------------
pe <- rd("panelE_01_cumulative_concentration.tsv") |>
  mutate(dimension = factor(dimension, levels = c("Virus family", "Host family", "Country")))
pE <- ggplot(pe, aes(x = category_fraction, y = evidence_fraction, colour = dimension)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey78", linewidth = 0.45) +
  geom_line(linewidth = 0.90, lineend = "round") + scale_colour_manual(values = DIM_COLS, name = NULL) +
  scale_x_continuous(labels = percent_format(accuracy = 25), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.035))) +
  scale_y_continuous(labels = percent_format(accuracy = 25), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.025))) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  labs(x = "Ranked category share (%)", y = "Cumulative evidence share (%)") + PUB_THEME() +
  theme(panel.grid.major = element_line(linewidth = 0.22, colour = "grey90"),
        legend.position = c(0.72, 0.18), legend.direction = "vertical",
        legend.background = element_rect(fill = scales::alpha("white", 0.82), colour = NA),
        legend.key.width = grid::unit(3.8, "mm"), legend.key.height = grid::unit(2.5, "mm"),
        legend.spacing.y = grid::unit(0.25, "mm"), legend.box.spacing = grid::unit(0, "mm"),
        plot.margin = margin(4, 8, 4, 5))

# ---- f: rarefaction ---------------------------------------------------------
pf <- rd("panelF_01_rarefaction_summary.tsv")
rare_long <- bind_rows(
  tibble(dimension = "Virus family", sampled_records = pf$records, mean = pf$virus_family_median,
         low = pf$virus_family_q025, high = pf$virus_family_q975),
  tibble(dimension = "Host family", sampled_records = pf$records, mean = pf$host_family_median,
         low = pf$host_family_q025, high = pf$host_family_q975),
  tibble(dimension = "Country", sampled_records = pf$records, mean = pf$country_median,
         low = pf$country_q025, high = pf$country_q975)) |>
  mutate(dimension = factor(dimension, levels = c("Virus family", "Host family", "Country")))
# f: rarefaction -- three separate panels with PLAIN small titles.
# No facet strip and no boxed "Virus family | Host family | Country" labels.
# Data, per-panel free y-scales and statistics are unchanged.
make_rare_panel <- function(dim, xlab = NULL, ylab = NULL) {
  d <- rare_long[rare_long$dimension == dim, ]
  ggplot(d, aes(x = sampled_records, y = mean)) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = COL_GREY, alpha = 0.40, colour = NA) +
    geom_line(linewidth = 0.78, colour = COL_BLUE) +
    scale_x_continuous(labels = comma, breaks = scales::breaks_pretty(n = 3)) +
    labs(x = xlab, y = ylab, title = dim) + PUB_THEME() +
    theme(panel.grid.major = element_line(linewidth = 0.22, colour = "grey90"),
          panel.grid.minor = element_blank(),
          plot.title = element_text(size = TEXT_SMALL, face = "bold", hjust = 0.5,
                                    colour = COL_INK, margin = margin(b = 1.2)),
          plot.margin = margin(3, 4, 3, 4))
}
pF1 <- make_rare_panel("Virus family", ylab = "Observed richness")
pF2 <- make_rare_panel("Host family", xlab = "Subsampled association records")
pF3 <- make_rare_panel("Country")
pF <- patchwork::wrap_plots(pF1, pF2, pF3, nrow = 1)

export(pB, "Figure1b_v4", BC_W[1], BC_H)
export(pC, "Figure1c_v4", BC_W[2], BC_H)
export(pD, "Figure1d_v4", 180, MAP_H)
export(pE, "Figure1e_v4", BOT_W[1], BOT_H)
export(pF, "Figure1f_v4", BOT_W[2], BOT_H)

# objects for composition script
saveRDS(list(a = NULL, b = pB, c = pC, d = pD, d_map = pD_map, d_inset = pD_inset,
             e = pE, f = pF), file.path(FIG, "panel_objects.rds"))
cat("b-f exported\n")
