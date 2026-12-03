# utmPL10k

<!-- badges: start -->
<!-- badges: end -->

[Polski](#polski) | [English](#english)

---

## Polski

Pakiet R do tworzenia map rozmieszczenia gatunków w Polsce w siatce **UTM 10×10 km** (z pogrubioną siatką **100×100 km**) w układzie **EPSG:2180 (ETRF2000-PL / CS92)**. Zawiera wbudowaną wygładzoną granicę Polski, przycięty podkład hipsometryczny oraz dwa przykładowe pliki danych (`GPS` i `UTM`).

### Instalacja

```r
# Z lokalnego folderu projektu
# install.packages("devtools")
devtools::install("sciezka/do/utmPL10k", upgrade = "never")

# Z GitHuba
# install.packages("remotes")
remotes::install_github("PraetorR/utmPL10k", upgrade = "never")
```

### Zasoby wbudowane w pakiet

Katalog `inst/extdata/` zawiera gotowe pliki:

- `granica_polski_2180.gpkg` – domyślna, wygładzona granica Polski (EPSG:2180),
- `podklad_hipso_2180.tif` – domyślny podkład hipsometryczny dopasowany do granicy (EPSG:2180),
- `Coleoptera_test_GPS.csv` – przykładowe dane ze współrzędnymi GPS (`lon`, `lat` w WGS84 / EPSG:4326),
- `Coleoptera_test_UTM.csv` – przykładowe dane z 7-znakowymi kodami kwadratów UTM 10×10 km (`utm_10k`).

```r
library(utmPL10k)

utm_default_boundary()
utm_default_background()

csv_gps <- system.file("extdata", "Coleoptera_test_GPS.csv", package = "utmPL10k")
csv_utm <- system.file("extdata", "Coleoptera_test_UTM.csv", package = "utmPL10k")
```

### Szybki start

#### 1. Mapa jednego gatunku z pliku GPS (`utm_map_csv`)

Parametr `type` obsługuje trzy tryby wyświetlania:

- `"centroids"` – punkty idealnie w środkach zajętych kwadratów 10×10 km (styl atlasowy),
- `"points"` – surowe współrzędne GPS,
- `"cells"` – wypełnione pełne kwadraty 10×10 km.

```r
library(utmPL10k)

csv_gps <- system.file("extdata", "Coleoptera_test_GPS.csv", package = "utmPL10k")

res <- utm_map_csv(
  file          = csv_gps,
  background    = utm_default_background(),
  boundary      = utm_read_boundary(),
  lon           = "lon",
  lat           = "lat",
  species_col   = "species",
  species       = "Lucanus cervus",
  type          = "centroids",
  grid_10k      = TRUE,
  grid_100k     = TRUE,
  scale_bar     = TRUE,   # FALSE ukrywa podziałkę
  show_crs_note = TRUE,   # FALSE ukrywa napis CRS
  output        = "Lucanus_cervus_UTM.png",
  overwrite     = TRUE
)

res$plot
```

#### 2. Automatyczne mapy dla wszystkich gatunków z jednego pliku (`utm_map_species`)

```r
res_all <- utm_map_species(
  file        = csv_gps,
  species_col = "species",
  background  = utm_default_background(),
  boundary    = utm_read_boundary(),
  lon         = "lon",
  lat         = "lat",
  type        = "centroids",
  output_dir  = "mapy_gatunkow",
  format      = "png",
  overwrite   = TRUE
)

res_all$summary
```

#### 3. Mapa z pliku zawierającego wyłącznie kody UTM (`Coleoptera_test_UTM.csv`)

```r
library(utmPL10k)
library(ggplot2)
library(sf)

csv_utm <- system.file("extdata", "Coleoptera_test_UTM.csv", package = "utmPL10k")
df_utm  <- read.csv(csv_utm)
sub_utm <- df_utm[df_utm$species == "Aesalus scarabaeoides", ]

bnd       <- utm_read_boundary(target_crs = 2180)
bg        <- utm_prepare_background(utm_default_background(), target_crs = 2180, max_width_px = 3000)
grid_10k  <- utm_grid(boundary = bnd, clip = TRUE, target_crs = 2180)
grid_100k <- utm_grid_100k(grid_10k = grid_10k, boundary = bnd, clip = TRUE, target_crs = 2180)

cent_sf <- utm_centroid(unique(sub_utm$utm_10k), return_sf = TRUE, target_crs = 2180)
pts_utm <- sf::st_centroid(sf::st_geometry(cent_sf[cent_sf$valid, ]))

ggplot() +
  annotation_raster(
    bg$raster_rgb,
    xmin = unname(bg$bbox["xmin"]), xmax = unname(bg$bbox["xmax"]),
    ymin = unname(bg$bbox["ymin"]), ymax = unname(bg$bbox["ymax"]),
    interpolate = TRUE
  ) +
  geom_sf(data = grid_10k, fill = NA, colour = "#1F2937", linewidth = 0.05, alpha = 0.16) +
  geom_sf(data = grid_100k, fill = NA, colour = "#111827", linewidth = 0.28, alpha = 0.70) +
  geom_sf(data = bnd, fill = NA, colour = "#111827", linewidth = 0.30) +
  geom_sf(data = pts_utm, shape = 21, fill = "#C83228", colour = "#111827", size = 2.4, stroke = 0.45) +
  coord_sf(crs = sf::st_crs(2180), datum = NA, expand = FALSE) +
  labs(title = "Aesalus scarabaeoides") +
  theme_void() +
  theme(plot.title = element_text(face = "bold.italic", hjust = 0.5, size = 14))
```

### Uwagi techniczne

- Domyślny układ współrzędnych (CRS) dla wszystkich warstw wyjściowych to **EPSG:2180** (ETRF2000-PL / CS92).
- Kody kwadratów UTM 10×10 km dla Polski obejmują strefy **33U** oraz **34U** (format 7-znakowy, np. `34UCC93`).

---

## English

An R package for mapping species distributions in Poland on the **10×10 km UTM grid** (with bold **100×100 km** lines) in **EPSG:2180 (ETRF2000-PL / CS92)**. It bundles a smoothed boundary of Poland, a matched hypsometric raster background, and two example datasets (`GPS` and `UTM`).

### Installation

```r
# From a local package directory
# install.packages("devtools")
devtools::install("path/to/utmPL10k", upgrade = "never")

# From GitHub
# install.packages("remotes")
remotes::install_github("PraetorR/utmPL10k", upgrade = "never")
```

### Bundled Resources

Files provided in `inst/extdata/`:

- `granica_polski_2180.gpkg` – default smoothed boundary of Poland (EPSG:2180),
- `podklad_hipso_2180.tif` – default hypsometric raster background clipped to the boundary (EPSG:2180),
- `Coleoptera_test_GPS.csv` – example records with GPS coordinates (`lon`, `lat` in WGS84 / EPSG:4326),
- `Coleoptera_test_UTM.csv` – example records with 7-character 10×10 km UTM codes (`utm_10k`).

```r
library(utmPL10k)

utm_default_boundary()
utm_default_background()

csv_gps <- system.file("extdata", "Coleoptera_test_GPS.csv", package = "utmPL10k")
csv_utm <- system.file("extdata", "Coleoptera_test_UTM.csv", package = "utmPL10k")
```

### Quick Start

#### 1. Single-species map from a GPS CSV (`utm_map_csv`)

The `type` argument supports three display modes:

- `"centroids"` – dots centered in occupied 10×10 km squares (atlas style),
- `"points"` – exact GPS coordinates,
- `"cells"` – filled 10×10 km grid squares.

```r
library(utmPL10k)

csv_gps <- system.file("extdata", "Coleoptera_test_GPS.csv", package = "utmPL10k")

res <- utm_map_csv(
  file          = csv_gps,
  background    = utm_default_background(),
  boundary      = utm_read_boundary(),
  lon           = "lon",
  lat           = "lat",
  species_col   = "species",
  species       = "Lucanus cervus",
  type          = "centroids",
  grid_10k      = TRUE,
  grid_100k     = TRUE,
  scale_bar     = TRUE,   # set FALSE to hide scale bar
  show_crs_note = TRUE,   # set FALSE to hide CRS caption
  output        = "Lucanus_cervus_UTM.png",
  overwrite     = TRUE
)

res$plot
```

#### 2. Per-species batch export from one CSV (`utm_map_species`)

```r
res_all <- utm_map_species(
  file        = csv_gps,
  species_col = "species",
  background  = utm_default_background(),
  boundary    = utm_read_boundary(),
  lon         = "lon",
  lat         = "lat",
  type        = "centroids",
  output_dir  = "species_maps",
  format      = "png",
  overwrite   = TRUE
)

res_all$summary
```

#### 3. Mapping from UTM-only CSV codes (`Coleoptera_test_UTM.csv`)

```r
library(utmPL10k)
library(ggplot2)
library(sf)

csv_utm <- system.file("extdata", "Coleoptera_test_UTM.csv", package = "utmPL10k")
df_utm  <- read.csv(csv_utm)
sub_utm <- df_utm[df_utm$species == "Aesalus scarabaeoides", ]

bnd       <- utm_read_boundary(target_crs = 2180)
bg        <- utm_prepare_background(utm_default_background(), target_crs = 2180, max_width_px = 3000)
grid_10k  <- utm_grid(boundary = bnd, clip = TRUE, target_crs = 2180)
grid_100k <- utm_grid_100k(grid_10k = grid_10k, boundary = bnd, clip = TRUE, target_crs = 2180)

cent_sf <- utm_centroid(unique(sub_utm$utm_10k), return_sf = TRUE, target_crs = 2180)
pts_utm <- sf::st_centroid(sf::st_geometry(cent_sf[cent_sf$valid, ]))

ggplot() +
  annotation_raster(
    bg$raster_rgb,
    xmin = unname(bg$bbox["xmin"]), xmax = unname(bg$bbox["xmax"]),
    ymin = unname(bg$bbox["ymin"]), ymax = unname(bg$bbox["ymax"]),
    interpolate = TRUE
  ) +
  geom_sf(data = grid_10k, fill = NA, colour = "#1F2937", linewidth = 0.05, alpha = 0.16) +
  geom_sf(data = grid_100k, fill = NA, colour = "#111827", linewidth = 0.28, alpha = 0.70) +
  geom_sf(data = bnd, fill = NA, colour = "#111827", linewidth = 0.30) +
  geom_sf(data = pts_utm, shape = 21, fill = "#C83228", colour = "#111827", size = 2.4, stroke = 0.45) +
  coord_sf(crs = sf::st_crs(2180), datum = NA, expand = FALSE) +
  labs(title = "Aesalus scarabaeoides") +
  theme_void() +
  theme(plot.title = element_text(face = "bold.italic", hjust = 0.5, size = 14))
```

### Technical Notes

- Default output CRS across all layers is **EPSG:2180** (ETRF2000-PL / CS92).
- 10×10 km UTM codes in Poland span zones **33U** and **34U** (7-character format, e.g., `34UCC93`).
