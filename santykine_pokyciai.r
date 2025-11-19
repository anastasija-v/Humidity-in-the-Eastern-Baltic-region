# ==========================================
# TREND MAPS FOR RELATIVE HUMIDITY (1901–2023)
# Based on the user-provided comprehensive script.
# This version focuses on the 'santykinė drėgmė' part.
# ==========================================

# ---- 1. PACKAGES ----
# Make sure all packages are installed: install.packages(c("readxl", "dplyr", ...))
library(readxl)
library(dplyr)
library(tidyr)
library(sf)
library(ggplot2)
library(purrr)
library(rnaturalearth)
library(rnaturalearthdata)
library(Kendall)
library(trend)
library(scales)

# rmapshaper is optional but recommended for filling holes in land polygons
use_rmapshaper <- requireNamespace("rmapshaper", quietly = TRUE)

# ---- 2. CONFIGURATION ----
# !!! IMPORTANT: UPDATE THESE FILE PATHS !!!
xlsx_path_all <- "C:/Users/anast/OneDrive/Desktop/magistras/santykine_dregme.xlsx"
output_dir    <- "C:/Users/anast/OneDrive/Desktop/magistras/Santykines_dregmes_pokyciai_1901-2023/"

# Create the output directory if it doesn't exist
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 3. CONSTANTS ----
# Map boundaries
lat_min <- 53.75; lat_max <- 59.75
lon_min <- 20.25; lon_max <- 28.25

# Season names for plot titles
season_name_lt <- c(DJF="Žiema", MAM="Pavasaris", JJA="Vasara", SON="Ruduo", ann="Metinis")
season_index <- list(
  DJF = c("December","January","February"),
  MAM = c("March","April","May"),
  JJA = c("June","July","August"),
  SON = c("September","October","November")
)

# ---- 4. HELPER FUNCTIONS ----

# Creates a 0.5° grid cell polygon from a center point
cell_poly <- function(lon, lat){
  st_polygon(list(matrix(c(
    lon - 0.25, lat - 0.25,
    lon + 0.25, lat - 0.25,
    lon + 0.25, lat + 0.25,
    lon - 0.25, lat + 0.25,
    lon - 0.25, lat - 0.25
  ), ncol = 2, byrow = TRUE)))
}

# Correctly assembles a winter (DJF) time series from annual data
add_winter <- function(df){
  stopifnot(all(c("Year","December","January","February") %in% names(df)))
  df <- df %>% arrange(Year) %>% mutate(December_prev = dplyr::lag(December))
  df %>% filter(!is.na(December_prev)) %>%
    transmute(Year, DJF = rowMeans(cbind(December_prev, January, February), na.rm = TRUE))
}

# Calculates Mann-Kendall test and Sen's slope
mk_sen <- function(x){
  x <- as.numeric(x)
  if (sum(is.finite(x)) < 3) return(list(slope = NA_real_, p = NA_real_))
  mk  <- try(Kendall::MannKendall(x),  silent = TRUE)
  sen <- try(trend::sens.slope(x),    silent = TRUE)
  if (inherits(mk,"try-error") || inherits(sen,"try-error"))
    return(list(slope = NA_real_, p = NA_real_))
  list(slope = as.numeric(sen$estimates), p = mk$sl[1])
}

# Creates symmetric limits around 0 for the color scale
sym_limits <- function(vals){
  v <- vals[is.finite(vals)]
  if (!length(v)) return(c(-1,1))
  m <- max(abs(v), na.rm = TRUE)
  if (!is.finite(m) || m == 0) m <- 1
  c(-m, m)
}

# Defines the diverging color scale for the plot
div_scale <- function(lims, name_lab){
  cols <- colorRampPalette(c("#b2182b","#ef8a62","#fcb790","#f7f7f7",
                             "#d1e5f0","#4393c3","#053061"))(401)
  scale_fill_gradientn(
    colours = cols, # <--- PATAISYTA: pašalinta rev() funkcija
    limits  = lims,
    oob     = scales::squish,
    name    = name_lab,
    labels  = scales::label_number(accuracy = 0.01, trim = TRUE)
  )
}

# ---- 5. LAND PREPARATION ----
# Get country polygons and create a single, solid landmass for the region
countries <- c("Lithuania","Latvia","Estonia","Poland","Belarus","Russia","Finland")
land <- rnaturalearth::ne_countries(scale = "medium", country = countries, returnclass = "sf")
land_crop  <- sf::st_crop(land, xmin = lon_min, xmax = lon_max, ymin = lat_min, ymax = lat_max)
land_union <- sf::st_make_valid(sf::st_union(land_crop))

# Optional: Fill inland water bodies (lakes, etc.) for a solid land mask
land_solid <- if (use_rmapshaper) {
  rmapshaper::ms_fill_holes(land_union, fill_threshold = Inf)
} else {
  land_union
}

# Create a slightly smaller polygon to ensure significance dots are not on the coast
land_interior <- (land_solid %>% st_transform(3035) %>% st_buffer(-1000) %>%
                    st_make_valid() %>% st_transform(4326))
if (length(land_interior) == 0) land_interior <- land_solid


# ---- 6. DATA PROCESSING FUNCTION ----

# This function reads a specific sheet from the Excel file and computes all trends.
# The 'to_percent' argument is crucial for relative humidity.
compute_trends_from_sheet <- function(xlsx_path, sheet_name, to_percent = FALSE){
  raw <- read_excel(xlsx_path, sheet = sheet_name)

  # --- This is a potential point of failure ---
  # Ensure your Excel columns are named EXACTLY:
  # Year, Latitude, Longitude, January, February, March, etc.
  # If they are not, the script will fail.
  month_cols <- c("January","February","March","April","May","June",
                  "July","August","September","October","November","December")
  expected_cols <- c("Year","Latitude","Longitude", month_cols)
  
  if (!all(expected_cols %in% names(raw))) {
      stop(paste("Error: Missing required columns in sheet '", sheet_name, "'.\n",
                 "Expected columns are: ", paste(expected_cols, collapse=", "), "\n",
                 "Found columns are: ", paste(names(raw), collapse=", ")), call. = FALSE)
  }

  df <- raw %>%
    select(all_of(expected_cols)) %>%
    mutate(Year = as.integer(Year),
           Latitude = as.numeric(Latitude),
           Longitude = as.numeric(Longitude)) %>%
    arrange(Year)

  # Convert month columns to numeric; for RH, convert fraction to percent
  df[month_cols] <- lapply(df[month_cols], as.numeric)
  if (to_percent) df[month_cols] <- lapply(df[month_cols], function(v) v * 100)

  # Filter by region and round coordinates to the 0.5° grid center
  df <- df %>%
    filter(Longitude >= lon_min, Longitude <= lon_max,
           Latitude  >= lat_min, Latitude  <= lat_max) %>%
    mutate(lon = round((Longitude - 0.25) * 2) / 2 + 0.25,
           lat = round((Latitude  - 0.25) * 2) / 2 + 0.25)

  grid <- df %>% distinct(lon, lat)

  # Calculate trends for each grid cell
  pmap_dfr(list(grid$lon, grid$lat), function(lon0, lat0){
    sub <- df %>% filter(lon == lon0, lat == lat0) %>% arrange(Year)
    if (nrow(sub) < 3) return(NULL)

    # Calculate seasonal and annual means
    sub$ann <- rowMeans(sub[, month_cols], na.rm = TRUE)
    sub$MAM <- rowMeans(sub[, season_index$MAM], na.rm = TRUE)
    sub$JJA <- rowMeans(sub[, season_index$JJA], na.rm = TRUE)
    sub$SON <- rowMeans(sub[, season_index$SON], na.rm = TRUE)
    djf <- add_winter(sub)

    # Run MK test for each period
    ann <- mk_sen(sub$ann); mam <- mk_sen(sub$MAM); jja <- mk_sen(sub$JJA)
    son <- mk_sen(sub$SON); dji <- mk_sen(djf$DJF)

    # Return results in a table
    tibble(
      lon = lon0, lat = lat0,
      slope_ann = ann$slope, p_ann = ann$p,
      slope_DJF = dji$slope, p_DJF = dji$p,
      slope_MAM = mam$slope, p_MAM = mam$p,
      slope_JJA = jja$slope, p_JJA = jja$p,
      slope_SON = son$slope, p_SON = son$p
    )
  })
}


# ---- 7. PLOTTING FUNCTION ----
# This function takes the trend data and generates all 5 maps (Annual + 4 seasons)
plot_trend_set <- function(trend_df, out_dir, title_prefix, unit_label){

  # Convert annual slope to per-decade slope
  td <- trend_df %>%
    mutate(across(starts_with("slope_"), ~ .x * 10, .names = "{.col}_dec"))

  # Calculate common, symmetric color limits for all 5 plots
  all_vals <- c(td$slope_ann_dec, td$slope_DJF_dec, td$slope_MAM_dec,
                td$slope_JJA_dec, td$slope_SON_dec)
  lims <- sym_limits(all_vals)

  # Calculate land coverage for each cell (to filter dots)
  cells0 <- td %>%
    mutate(geometry = pmap(list(lon, lat), cell_poly)) %>%
    st_as_sf(crs = 4326)
  cells_land <- suppressWarnings(st_intersection(cells0, land_solid))
  
  coverage_tbl <- cells0 %>%
    mutate(cell_area = st_area(.)) %>% st_drop_geometry() %>%
    left_join(
      cells_land %>% mutate(land_area = st_area(.)) %>% st_drop_geometry() %>% select(lon, lat, land_area),
      by = c("lon","lat")
    ) %>%
    mutate(land_cov = as.numeric(land_area)/as.numeric(cell_area)) %>%
    select(lon, lat, land_cov)

  # Internal function to plot one map (e.g., for DJF)
  plot_one <- function(tag, file_stub){
    slope_col <- paste0("slope_", tag, "_dec")
    pval_col  <- paste0("p_",     tag)

    # Create spatial features for grid cells
    cells_sf <- td %>%
      transmute(lon, lat,
                slope = .data[[slope_col]],
                pval  = .data[[pval_col]],
                geometry = pmap(list(lon,lat), cell_poly)) %>%
      st_as_sf(crs = 4326)

    # Clip grid cells to the landmass
    cells_plot <- suppressWarnings(st_intersection(cells_sf, land_solid)) %>%
      st_make_valid() %>% st_collection_extract("POLYGON")
    if (nrow(cells_plot) == 0) return(invisible(NULL))

    # Filter for significant points (p < 0.05, on >50% land cell, inside buffer)
    sig_tbl <- td %>%
      transmute(lon, lat, slope = .data[[slope_col]], pval = .data[[pval_col]]) %>%
      left_join(coverage_tbl, by = c("lon","lat")) %>%
      filter(is.finite(pval), pval < 0.05, !is.na(land_cov), land_cov >= 0.5)

    sig_pos <- sig_neg <- st_sf(geometry = st_sfc(), crs = 4326) # Empty placeholders
    if (nrow(sig_tbl) > 0) {
      sig_pts <- st_as_sf(sig_tbl, coords = c("lon","lat"), crs = 4326)
      inside  <- st_within(sig_pts, land_interior, sparse = FALSE)[,1]
      sig_pts <- sig_pts[inside, , drop = FALSE]
      if (nrow(sig_pts) > 0) {
        sig_pts <- sig_pts %>% mutate(sign = if_else(slope >= 0, "pos","neg"))
        sig_pos <- filter(sig_pts, sign == "pos")
        sig_neg <- filter(sig_pts, sign == "neg")
      }
    }

    # --- The main ggplot call ---
    p <- ggplot() +
      geom_sf(data = cells_plot, aes(fill = slope),
              color = "grey40", size = 0.08, alpha = 0.95) +
      geom_sf(data = land_crop, fill = NA, color = "black", linewidth = 0.4) +
      # Add white dots for POSITIVE significant trends
      { if (nrow(sig_pos) > 0) geom_sf(data = sig_pos, shape=21, fill="white", color="black",
                                     size = 1.2, show.legend = FALSE) } +
      # Add black dots for NEGATIVE significant trends
      { if (nrow(sig_neg) > 0) geom_sf(data = sig_neg, shape=21, fill="black", color="white",
                                     size = 1.2, show.legend = FALSE) } +
      div_scale(lims, paste0("Pokytis (", unit_label, "/dešimtm.)")) +
      coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
      theme_minimal(base_size = 14) +
      labs(title = paste0(title_prefix, " – ", season_name_lt[tag]),
           x = NULL, y = NULL) +
      theme(legend.position = "right")
   





    # Save the plot
    ggsave(file.path(out_dir, paste0(file_stub, ".png")), p, width = 8, height = 8, dpi = 300)
    print(paste("Saved map:", file.path(out_dir, paste0(file_stub, ".png"))))
  }

  # Generate all 5 maps
  plot_one("DJF", "Santykinė drėgmė Žiema")
  plot_one("MAM", "Santykinė drėgmė Pavasaris")
  plot_one("JJA", "Santykinė drėgmė Vasara")
  plot_one("SON", "Santykinė drėgmė Ruduo")
  plot_one("ann", "Santykinė drėgmė Metinis")
}

# ---- 8. EXECUTION ----
# Run the entire process for Relative Humidity

# Step 1: Calculate trends from the Excel sheet.
# Note: 'to_percent = TRUE' converts the input data from fraction to percentage.
cat("Calculating trends for Relative Humidity...\n")
trend_rh  <- compute_trends_from_sheet(
  xlsx_path_all, 
  sheet_name = "santykine_e_E", 
  to_percent = TRUE
)

# Step 2: Generate and save the 5 maps.
cat("Generating maps...\n")
plot_trend_set(
  trend_rh, 
  output_dir,
  title_prefix = "Santykinės drėgmės pokytis (1901–2023)", 
  unit_label = "%"
)

cat("Done.\n")