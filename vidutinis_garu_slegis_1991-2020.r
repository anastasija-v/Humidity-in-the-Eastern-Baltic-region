# ==========================================
# Vandens garų slėgis (1991–2020):
# - Mėnesiniai žemėlapiai (sezoninės skalės, crisp 0.5° poligonai)
# - Sezoniniai facet'ai (DJF: Gruodis→Sausis→Vasaris)
# - Bendras žemėlapis tokia pačia metodika kaip mėnesiniai
# - Tik sveiki skaičiai legendose; OVERALL – priverstinai keli tikslūs žymėjimai
# ==========================================

# ---- Libraries ----
library(dplyr)
library(sf)
library(ggplot2)
library(readr)
library(purrr)
library(rnaturalearth)
library(rnaturalearthdata)
library(forcats)
library(stringi)
library(scales)
library(grid)          # for unit()

# (naudojame rmapshaper skyles užpildymui; jei jo nėra – naudosime union)
use_rmapshaper <- requireNamespace("rmapshaper", quietly = TRUE)

# ---- Paths ----
csv_path <- "C:/Users/anast/OneDrive/Desktop/magistras/vandens garų slėgis3.csv"
out_dir  <- "C:/Users/anast/OneDrive/Desktop/magistras/Vidutinis garų slėgis 1991-2020/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- Region & helpers ----
lat_min <- 53.75; lat_max <- 59.75
lon_min <- 20.25; lon_max <- 28.25

lt_months <- c("Sausis","Vasaris","Kovas","Balandis","Gegužė","Birželis",
               "Liepa","Rugpjūtis","Rugsėjis","Spalis","Lapkritis","Gruodis")
en2lt <- setNames(lt_months, as.character(1:12))

season_of_month <- function(m){
  if (m %in% c(12,1,2)) "DJF" else if (m %in% 3:5) "MAM" else if (m %in% 6:8) "JJA" else "SON"
}

# paletė: raudona (sausa) -> mėlyna (drėgna)
dry_to_humid <- colorRampPalette(c(
  "#b2182b","#ef8a62","#fddbc7","#f7f7f7",
  "#d1e5f0","#92c5de","#4393c3","#2166ac","#053061"
))

# robustus mėnesio parsinimas (EN/LT pilni/abr. arba skaičiai)
parse_month <- function(x){
  x2 <- trimws(as.character(x))
  x3 <- stringi::stri_trans_general(x2, "Latin-ASCII"); x3 <- tolower(x3)
  lt_full  <- stringi::stri_trans_general(lt_months, "Latin-ASCII")
  lt_abbr  <- stringi::stri_trans_general(c("Sau","Vas","Kov","Bal","Geg","Bir",
                                            "Lie","Rgp","Rgs","Spa","Lap","Grd"), "Latin-ASCII")
  en_full  <- tolower(month.name)
  en_abbr  <- tolower(month.abb)
  ifelse(x3 %in% en_full, match(x3, en_full),
  ifelse(x3 %in% en_abbr, match(x3, en_abbr),
  ifelse(x3 %in% tolower(lt_full), match(x3, tolower(lt_full)),
  ifelse(x3 %in% tolower(lt_abbr), match(x3, tolower(lt_abbr)),
         suppressWarnings(as.integer(x3))))))
}

# 0.5° gardelės poligonas iš centro
cell_poly <- function(lon, lat){
  sf::st_polygon(list(matrix(c(
    lon - 0.25, lat - 0.25,
    lon + 0.25, lat - 0.25,
    lon + 0.25, lat + 0.25,
    lon - 0.25, lat + 0.25,
    lon - 0.25, lat - 0.25
  ), ncol = 2, byrow = TRUE)))
}

# sveikų skaičių lūžiai legendose (tikslas 5–8)
nice_int_breaks <- function(lims, min_breaks = 5, max_breaks = 8){
  a <- floor(min(lims)); b <- ceiling(max(lims))
  if (a == b) { a <- a - 1; b <- b + 1 }
  step <- max(1, ceiling((b - a) / (max_breaks - 1)))
  br <- seq(a, b, by = step)
  if (length(br) < min_breaks) br <- pretty(c(a, b), n = min_breaks)
  br <- sort(unique(round(br)))
  br[br >= min(lims) & br <= max(lims)]
}

legend_tweaks <- list(
  guides(fill = guide_colorbar(barheight = unit(90, "pt"), barwidth = unit(12, "pt"))),
  theme(legend.text = element_text(size = 11),
        legend.title = element_text(size = 12))
)

# ---- Read & tidy data ----
dat_raw <- read_csv(csv_path, show_col_types = FALSE)

# standartizuojame stulpelių pavadinimus
nm <- names(dat_raw)
nm <- sub("^lon(gitude)?$", "Longitude", nm, ignore.case = TRUE)
nm <- sub("^lat(itude)?$", "Latitude",  nm, ignore.case = TRUE)
nm <- sub("^month$", "Month", nm, ignore.case = TRUE)
nm <- sub("^year$",  "Year",  nm, ignore.case = TRUE)
names(dat_raw) <- nm

# užtikriname, kad reikšmės stulpelis vadinsis 'vap'
if (!"vap" %in% names(dat_raw)) {
  cand <- names(dat_raw)[sapply(dat_raw, is.numeric)]
  cand <- setdiff(cand, c("Year","Month","Latitude","Longitude"))
  stopifnot(length(cand) >= 1)
  dat_raw$vap <- dat_raw[[cand[1]]]
}

df <- dat_raw %>%
  mutate(
    Year      = as.integer(Year),
    Month     = parse_month(Month),
    Latitude  = as.numeric(Latitude),
    Longitude = as.numeric(Longitude),
    vap       = as.numeric(vap)
  ) %>%
  filter(Year >= 1991, Year <= 2020,
         Month %in% 1:12,
         !is.na(Longitude), !is.na(Latitude), !is.na(vap))

stopifnot(nrow(df) > 0)

# ---- Monthly means per grid point ----
monthly_means <- df %>%
  group_by(Longitude, Latitude, Month) %>%
  summarise(vap = mean(vap, na.rm = TRUE), .groups = "drop") %>%
  mutate(Season = vapply(Month, season_of_month, character(1L)))

# ---- Build grid polygons as sf ----
grid_sf <- monthly_means %>%
  mutate(geometry = pmap(list(Longitude, Latitude), cell_poly)) %>%
  st_as_sf(crs = 4326)

# ---- Land mask (crop -> union -> solid) ----
countries <- c("Lithuania","Latvia","Estonia","Poland","Belarus","Russia","Finland")
land <- rnaturalearth::ne_countries(scale = "medium", country = countries, returnclass = "sf")
land_crop  <- sf::st_crop(land, xmin = lon_min, xmax = lon_max, ymin = lat_min, ymax = lat_max)
land_union <- sf::st_make_valid(sf::st_union(land_crop))
land_solid <- if (use_rmapshaper) rmapshaper::ms_fill_holes(land_union, fill_threshold = Inf) else land_union

# ---- Clip cells to land ----
grid_plot <- suppressWarnings(sf::st_intersection(grid_sf, land_solid)) %>%
  sf::st_make_valid() %>%
  sf::st_collection_extract("POLYGON")

# ---- Seasonal limits (for monthly maps & seasonal facets) ----
lims_for <- function(season){
  r <- grid_plot %>% filter(Season == season)
  range(r$vap, na.rm = TRUE)
}
season_limits <- list(
  DJF = lims_for("DJF"),
  MAM = lims_for("MAM"),
  JJA = lims_for("JJA"),
  SON = lims_for("SON")
)
overall_range <- range(grid_plot$vap, na.rm = TRUE)
for (s in names(season_limits)) {
  if (any(!is.finite(season_limits[[s]]))) season_limits[[s]] <- overall_range
}
month_limits <- function(m) season_limits[[ season_of_month(m) ]]

# ---- Monthly maps (seasonal scales) ----
theme_map <- theme_minimal(base_size = 14) +
  theme(legend.position = "right", panel.grid.minor = element_blank())

months_avail <- sort(unique(grid_plot$Month))

plot_month <- function(m){
  dat <- grid_plot %>% filter(Month == m)
  if (nrow(dat) == 0) return(NULL)
  lims <- month_limits(m)
  brks <- nice_int_breaks(lims, min_breaks = 5, max_breaks = 8)
  ggplot() +
    geom_sf(data = dat, aes(fill = vap), color = NA) +
    geom_sf(data = land_crop, fill = NA, color = "black", linewidth = 0.4) +
    scale_fill_gradientn(
      colours = dry_to_humid(200),
      limits  = lims,
      breaks  = brks,
      labels  = number_format(accuracy = 1),
      name    = "Vandens garų slėgis, hPa"
    ) +
    legend_tweaks +
    coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
    labs(title = paste0("Vidutinis vandens garų slėgis (", en2lt[as.character(m)], ", 1991–2020)"),
         x = NULL, y = NULL) +
    theme_map
}

for (m in months_avail) {
  p <- plot_month(m)
  if (!is.null(p)) ggsave(file.path(out_dir, sprintf("vap_month_%02d.png", m)),
                          p, width = 7, height = 7, dpi = 300)
}

# ---- Seasonal facet figures (DJF tvarka: Gruodis→Sausis→Vasaris) ----
lt_order <- list(
  DJF = c("Gruodis","Sausis","Vasaris"),
  MAM = c("Kovas","Balandis","Gegužė"),
  JJA = c("Birželis","Liepa","Rugpjūtis"),
  SON = c("Rugsėjis","Spalis","Lapkritis")
)

save_season_facets <- function(season, file_stub){
  dat <- grid_plot %>%
    filter(Season == season) %>%
    mutate(Month_lt = factor(en2lt[as.character(Month)], levels = lt_order[[season]]))
  if (nrow(dat) == 0) return(invisible(NULL))
  lims <- season_limits[[season]]
  brks <- nice_int_breaks(lims, min_breaks = 5, max_breaks = 8)
  p <- ggplot(dat, aes(fill = vap)) +
    geom_sf(color = NA) +
    geom_sf(data = land_crop, fill = NA, color = "black", linewidth = 0.3) +
    scale_fill_gradientn(
      colours = dry_to_humid(200),
      limits  = lims,
      breaks  = brks,
      labels  = number_format(accuracy = 1),
      name    = "hPa"
    ) +
    legend_tweaks +
    coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
    facet_wrap(~ Month_lt, ncol = 3) +
    labs(title = paste0("Vandens garų slėgis – ", season, " (1991–2020)"),
         x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right")
  ggsave(file.path(out_dir, paste0(file_stub, ".png")),
         p, width = 10, height = 4.8, dpi = 300)
}
save_season_facets("DJF", "vap_season_DJF")
save_season_facets("MAM", "vap_season_MAM")
save_season_facets("JJA", "vap_season_JJA")
save_season_facets("SON", "vap_season_SON")

# ---- OVERALL (1991–2020) map — ta pati crisp metodika ----
overall_cells <- monthly_means %>%
  group_by(Longitude, Latitude) %>%
  summarise(vap = mean(vap, na.rm = TRUE), .groups = "drop") %>%
  mutate(geometry = pmap(list(Longitude, Latitude), cell_poly)) %>%
  st_as_sf(crs = 4326)

overall_crisp <- suppressWarnings(st_intersection(overall_cells, land_solid)) %>%
  st_make_valid() %>%
  st_collection_extract("POLYGON")

# priverstinai keli sveiki žymėjimai, jei diapazonas siauras
limits_overall_raw <- range(overall_crisp$vap, na.rm = TRUE)
display_lo <- floor(limits_overall_raw[1])
display_hi <- ceiling(limits_overall_raw[2])
if ((display_hi - display_lo) < 2) { display_lo <- display_lo - 1; display_hi <- display_hi + 1 }
limits_overall <- c(display_lo, display_hi)
breaks_overall <- seq(display_lo, display_hi, by = 1)

p_overall_crisp <- ggplot() +
  geom_sf(data = overall_crisp, aes(fill = vap), color = NA) +
  geom_sf(data = land_crop, fill = NA, color = "black", linewidth = 0.4) +
  scale_fill_gradientn(
    colours = dry_to_humid(200),
    limits  = limits_overall,          # suapvalinti sveiki limitai
    breaks  = breaks_overall,          # 1 hPa žingsnis
    labels  = number_format(accuracy = 1),
    name    = "Vandens garų slėgis, hPa"
  ) +
  legend_tweaks +
  coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
  theme_minimal(base_size = 14) +
  labs(title = "Vidutinis metinis vandens garų slėgis (1991–2020)",
       x = NULL, y = NULL) +
  theme(legend.position = "right")

ggsave(file.path(out_dir, "vap_overall_CRISP.png"),
       p_overall_crisp, width = 7, height = 7, dpi = 300)
