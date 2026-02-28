---
title: "Modernising grainchanger: scale-mismatch aggregation with terra and vaster"
output: rmarkdown::html_vignette
vignette: >
  %\VignetteIndexEntry{Modernising grainchanger: scale-mismatch aggregation with terra and vaster}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE, eval = FALSE)
```

## Overview

`{grainchanger}` ([Graham et al. 2019, *Methods in Ecology and Evolution*](https://doi.org/10.1111/2041-210X.13076))
provides a principled method for aggregating fine-resolution raster data to a
coarser grid — handling the common situation in landscape ecology and
macroecology where response data (e.g. species atlas records) are available at
a coarser resolution than predictor data (e.g. land cover, remote sensing).

The package was [archived from CRAN in October 2022](https://cran.r-project.org/package=grainchanger)
due to unresolved check issues, and its dependency `{landscapetools}` is now
functionally superseded by `{terra}` and `{tidyterra}`. The underlying **method
and its ecological rationale remain sound**. This guide shows how to replicate
and extend grainchanger's functionality using modern R spatial tools, and maps
out what a proper updated package would look like.

---

## What grainchanger does, decomposed

The two primary functions are:

**`nomove_agg(coarse_dat, fine_dat, agg_fun)`** — direct aggregation. For each
cell (or polygon) in the coarse grid, find which fine-resolution cells fall
within it and apply a summary function.

**`winmove_agg(coarse_dat, fine_dat, d, type, win_fun, agg_fun)`** — moving
window aggregation. First smooth the fine-resolution surface using a focal
window (size `d`, shape `type`), then aggregate the smoothed surface to the
coarse grid.

Both functions accept an sf polygon grid as `coarse_dat`, not just a raster —
which is important for real-world use cases where the coarse grid is
administrative or survey units of irregular shape.

The built-in ecological summary functions are:

- `shei` — Shannon evenness index (for categorical rasters)
- `wm_prop` — proportion of a given land cover class
- `var_range` — range of values (max − min)
- `wm_mean` — mean (useful as a reference)

These are the genuine scientific contribution of the package; everything else
is scaffolding.

---

## The two cases and their modern implementations

### Case 1: Nested regular rasters (fast path)

When both the fine and coarse grids are regular rasters and one nests cleanly
inside the other — which is the common case — the aggregation reduces to a
**cell index lookup**: for each coarse cell, which fine cell indices fall within
it? This is pure integer arithmetic, no spatial intersection required.

`{vaster}` makes this explicit:

```r
library(vaster)
library(terra)

# vaster works with raster dimensions directly
# fine: 1200 x 1200, coarse: 120 x 120 (10x aggregation factor)
fine_dim   <- c(1200, 1200)
coarse_dim <- c(120, 120)

# For each fine cell, which coarse cell does it belong to?
# (using the same extent for both)
fine_ext <- c(0, 1200, 0, 1200)

# vaster cell_from_cell: given fine cell indices, return coarse cell index
fine_cells <- seq_len(prod(fine_dim))
coarse_cells <- vaster::cell_from_cell(
  from_dim = fine_dim,
  from_ext = fine_ext,
  to_dim   = coarse_dim,
  to_ext   = fine_ext,    # same extent
  cells    = fine_cells
)

# Now aggregation is just split-apply
fine_values <- as.vector(values(fine_rast))

result <- tapply(fine_values, coarse_cells, mean)   # or shei, var_range, etc.
```

This is dramatically faster than polygon intersection for large rasters because
it avoids all geometry operations — the relationship between grids is entirely
described by the cell index mapping, computed once.

For the common nested case, this is what `nomove_agg` should do internally.
The polygon path is the general case fallback.

### Case 2: Irregular coarse grid (polygon path)

When the coarse grid is an sf object with irregular polygons, you need to
identify which fine cells intersect each polygon. The modern approach uses
`terra::extract()`, which is substantially faster than the `raster::extract()`
path grainchanger used:

```r
library(terra)
library(sf)
library(dplyr)

# fine_rast: SpatRaster
# coarse_sf: sf polygon grid (atlas squares, management units, etc.)

# terra::extract returns a data frame with cell values per polygon ID
extracted <- terra::extract(fine_rast, coarse_sf)
# extracted: data frame with columns 'ID' (polygon index) and raster values

# Apply summary function per polygon
result <- extracted |>
  group_by(ID) |>
  summarise(shei = shei(layer, lc_class = 1:4),
            prop = mean(layer == 1, na.rm = TRUE))

# Join back to sf object
coarse_sf$shei <- result$shei
coarse_sf$prop <- result$prop
```

`terra::extract()` with `fun = NULL` (the default) returns all cell values,
giving you full flexibility to apply any summary function including the
ecological ones from grainchanger. With `fun = mean` etc. it can also do simple
summaries in one pass.

### Case 3: Moving window smoothing first

The `winmove` step — apply a focal function over the fine raster before
aggregating — maps directly to `terra::focal()`:

```r
library(terra)

# Equivalent to grainchanger::winmove(fine_dat, d = 5, type = "rectangle", win_fun = var)
smoothed <- terra::focal(
  fine_rast,
  w       = 5,          # window size (cells)
  fun     = var,
  na.rm   = TRUE
)

# Then aggregate as above (either cell index or polygon path)
```

`terra::focal()` is implemented in C++ and handles large rasters efficiently.
For the window shapes grainchanger supported:

```r
# Rectangle (default in grainchanger)
w_rect <- matrix(1, nrow = 5, ncol = 5)

# Circle
w_circ <- focalMat(fine_rast, d = 5, type = "circle")

smoothed <- focal(fine_rast, w = w_rect, fun = var, na.rm = TRUE)
```

---

## Porting the ecological summary functions

These are the functions worth preserving carefully. They operate on a vector of
values (for a single coarse cell or window) and return a scalar.

```r
#' Shannon Evenness Index
#'
#' @param x integer vector of land cover class values
#' @param lc_class integer vector of all possible classes (needed for classes
#'   with zero count — they still contribute to H_max)
#' @return numeric scalar in [0, 1]; NA if fewer than 2 classes present
shei <- function(x, lc_class) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  n <- length(lc_class)
  if (n < 2L) return(NA_real_)
  props <- tabulate(match(x, lc_class), nbins = n) / length(x)
  # Shannon entropy H, H_max = log(n)
  h <- -sum(props[props > 0] * log(props[props > 0]))
  h / log(n)
}

#' Proportion of a given land cover class
#'
#' @param x integer vector of land cover class values
#' @param lc_class integer scalar: the class of interest
#' @return numeric scalar in [0, 1]
wm_prop <- function(x, lc_class) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  sum(x == lc_class) / length(x)
}

#' Range of values
#'
#' @param x numeric vector
#' @return numeric scalar
var_range <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  diff(range(x))
}
```

These are straightforward and have no dependencies. They work identically
whether called inside `tapply()`, `terra::extract() |> group_by() |>
summarise()`, or `terra::focal(fun = ...)` (for the moving-window case, though
focal requires functions that accept a weight vector — see below).

### Using ecological functions inside terra::focal

`terra::focal()` passes a vector of window values to `fun`. This works directly
for `var_range` and `var`. For `shei` and `wm_prop`, which require `lc_class`,
use a closure:

```r
# Wrap shei for use with focal (lc_class fixed in closure)
shei_focal <- function(lc_class) {
  function(x, ...) shei(x, lc_class = lc_class)
}

smoothed_shei <- focal(
  cat_rast,
  w   = matrix(1, 5, 5),
  fun = shei_focal(lc_class = 1:4)
)
```

---

## Parallelisation

grainchanger used `{furrr}` for parallel execution over coarse cells. The
modern equivalent:

```r
library(future)
library(future.apply)

plan(multisession, workers = 4)

# For the polygon path: split extracted values by ID, apply in parallel
result <- future_lapply(
  split(extracted, extracted$ID),
  function(df) shei(df$layer, lc_class = 1:4)
)

plan(sequential)  # reset
```

For the nested raster case, `tapply` over a large integer vector is already
fast enough that parallelisation is often unnecessary — the cell index approach
avoids the bottleneck that made grainchanger need parallelism in the first
place.

For very large rasters, `terra` has its own internal parallelism via
`terraOptions(threads = n)` which should be tried before reaching for
`future`.

---

## Replacing landscapetools

`{landscapetools}` was primarily a dependency for `show_landscape()` — a ggplot2
wrapper for raster visualisation. This is now entirely covered by:

```r
library(tidyterra)
library(ggplot2)

# Continuous raster
ggplot() +
  geom_spatraster(data = cont_rast) +
  scale_fill_viridis_c(na.value = "white") +
  coord_sf() +
  theme_minimal()

# Categorical raster
ggplot() +
  geom_spatraster(data = cat_rast) +
  scale_fill_brewer(palette = "Set3", na.value = "white") +
  coord_sf() +
  theme_minimal()

# Multiple rasters as facets (equivalent to show_landscape(list(...)))
rast_stack <- c(fine_rast, smoothed, coarse_as_rast)
names(rast_stack) <- c("Fine", "Smoothed", "Aggregated")

ggplot() +
  geom_spatraster(data = rast_stack) +
  facet_wrap(~lyr) +
  scale_fill_viridis_c(na.value = "white") +
  theme_minimal()
```

`terra::plot()` remains the fastest option for quick inspection and handles
categorical rasters with automatic legend:

```r
plot(cat_rast, col = hcl.colors(4, "Set 2"), main = "Land cover")
```

---

## Sketch of a modernised package

A rewritten `{grainchanger2}` (or `{grainchange}`, something CRAN-safe) would
have:

**Hard dependencies:** `terra`, `sf` (for polygon path), `vaster`

**Removed:** `raster`, `furrr`, `landscapetools`, `checkmate` (replace with
`cli::cli_abort()`)

**Core functions:**

```r
# Smart dispatch: nested rasters → cell index path; sf coarse → polygon path
grain_agg(fine, coarse, fun, w = NULL, w_type = "rectangle", ...)

# Direct access to cell-index mapping for users who want it
fine_to_coarse_index(fine, coarse)  # returns integer vector, length = ncell(fine)

# Focal smoothing only (no aggregation)
grain_smooth(fine, d, type = "rectangle", fun = var, ...)
```

**Ecological functions** (exported, documented, with `lc_class` argument where
relevant):

```r
shei(x, lc_class)   # Shannon evenness
wm_prop(x, lc_class)  # class proportion
var_range(x)          # value range
```

**Vignettes:**

1. The scale-mismatch problem (motivation, from the Graham et al. paper)
2. Nested regular rasters — fast path walkthrough
3. Irregular polygon coarse grids — species atlas use case
4. User-defined summary functions

The `create_torus` utility (pad a raster to a torus for edge-effect-free
simulation testing) is worth keeping — it's a clean, useful function with no
equivalent in terra:

```r
create_torus <- function(r, pad) {
  # replicate and stitch: pad rows/cols from opposite side
  # useful for neutral landscape model testing
  ...
}
```

---

## Full worked example

```r
library(terra)
library(sf)
library(vaster)
library(dplyr)

# --- Setup ---
# Simulate a categorical fine-resolution raster (as NLMR would produce)
set.seed(42)
fine <- rast(nrows = 120, ncols = 120, xmin = 0, xmax = 120,
             ymin = 0, ymax = 120, crs = "EPSG:32754")
values(fine) <- sample(1:4, ncell(fine), replace = TRUE)

# Coarse grid: 10x aggregation factor → 12x12
coarse_template <- rast(nrows = 12, ncols = 12, xmin = 0, xmax = 120,
                         ymin = 0, ymax = 120, crs = "EPSG:32754")

# --- nomove_agg equivalent (nested raster fast path) ---
fine_cells   <- seq_len(ncell(fine))
fine_vals    <- values(fine)[, 1]

coarse_cells <- vaster::cell_from_cell(
  from_dim = dim(fine)[1:2],
  from_ext = as.vector(ext(fine))[c(1,3,2,4)],
  to_dim   = dim(coarse_template)[1:2],
  to_ext   = as.vector(ext(coarse_template))[c(1,3,2,4)],
  cells    = fine_cells
)

shei_vals <- tapply(fine_vals, coarse_cells,
                    shei, lc_class = 1:4)

values(coarse_template) <- as.numeric(shei_vals)

# --- winmove_agg equivalent ---
# Step 1: focal smoothing on fine raster (proportion of class 1 in 5x5 window)
prop1_smooth <- focal(
  fine,
  w   = matrix(1, 5, 5),
  fun = function(x, ...) wm_prop(x, lc_class = 1L)
)

# Step 2: aggregate smoothed surface to coarse grid (simple mean)
coarse_winmove <- resample(prop1_smooth, coarse_template, method = "average")

# --- Visualise ---
library(tidyterra)
library(ggplot2)
library(patchwork)

p1 <- ggplot() + geom_spatraster(data = fine) +
  scale_fill_brewer(palette = "Set3", name = "Class") +
  ggtitle("Fine (categorical)") + theme_minimal()

p2 <- ggplot() + geom_spatraster(data = coarse_template) +
  scale_fill_viridis_c(name = "SHEI") +
  ggtitle("nomove_agg: Shannon evenness") + theme_minimal()

p3 <- ggplot() + geom_spatraster(data = prop1_smooth) +
  scale_fill_viridis_c(name = "Prop cl.1") +
  ggtitle("winmove: prop. class 1 (5x5)") + theme_minimal()

p4 <- ggplot() + geom_spatraster(data = coarse_winmove) +
  scale_fill_viridis_c(name = "Mean prop") +
  ggtitle("winmove_agg: mean smoothed prop.") + theme_minimal()

(p1 | p2) / (p3 | p4)
```

---

## Notes on the cell index approach vs. polygon intersection

For nested regular rasters, `vaster::cell_from_cell()` computes the coarse
cell index for every fine cell using pure integer arithmetic — no geometry
involved. This is O(n) in the number of fine cells and essentially instant even
for large rasters.

The polygon intersection path (`terra::extract()`) is O(n × m) in the worst
case (n fine cells, m polygons) and involves spatial indexing. It's the right
tool when the coarse grid genuinely is irregular, but using it for nested
regular rasters — as the original grainchanger did — is leaving a lot of
performance on the table.

The practical threshold: if your coarse grid is a regular raster (even if at a
different resolution or slightly offset), use the cell index path. Only reach
for the polygon path when the coarse grid cannot be represented as a raster.

---

---

## Generating meaningful coarse grids: supercells

So far we have assumed the coarse grid is given — either a regular raster or an
externally imposed polygon grid (atlas squares, management units). But often the
right question is: **what are the meaningful spatial units in the first place?**

`{supercells}` (Nowosad & Stepinski 2022) answers this by adapting the SLIC
(Simple Linear Iterative Clustering) superpixel algorithm from computer vision
to arbitrary geospatial rasters. The algorithm groups fine raster cells into
compact, spatially contiguous regions that are internally homogeneous with
respect to the data values. The `compactness` parameter controls the tradeoff
between geometric regularity and value homogeneity.

The key extension over the original SLIC is that supercells accepts any
dissimilarity measure — Euclidean, Jensen-Shannon divergence, dynamic time
warping, or user-defined — rather than being restricted to RGB colour distance.
This means it works on continuous rasters, categorical land cover, multiband
imagery, or any combination.

```r
library(supercells)
library(terra)
library(sf)

# Generate ~200 supercells from a categorical land cover raster
# compactness: higher = more square/regular; lower = more value-homogeneous
sc <- supercells(cat_rast, k = 200, compactness = 1)

# sc is an sf polygon object — slots directly into grainchanger's polygon path
plot(cat_rast)
plot(st_geometry(sc), add = TRUE, border = "white", lwd = 0.5)
```

The output is an sf object, so it feeds directly into the polygon aggregation
path described above — `terra::extract(fine_rast, sc)` gives you the fine cell
values per supercell, and you apply `shei`, `wm_prop` etc. as before.

### supercells → grainchanger as a pipeline

This combination — supercells to define units, grainchanger-style aggregation
to summarise predictors per unit — is a natural modern pipeline for landscape
ecology problems where the "right" coarse grain isn't known in advance:

```r
library(supercells)
library(terra)
library(sf)
library(dplyr)

# 1. Define meaningful units from the fine land cover data itself
sc <- supercells(cat_rast, k = 200, compactness = 1)

# 2. Aggregate predictor variables to those units
extracted <- terra::extract(pred_rast, sc)

result <- extracted |>
  group_by(ID) |>
  summarise(
    mean_ndvi  = mean(ndvi, na.rm = TRUE),
    shei_lc    = shei(lc_class, lc_class = 1:4),
    prop_forest = wm_prop(lc_class, lc_class = 1L)
  )

sc <- sc |> bind_cols(result |> select(-ID))

# 3. Fit species model at the supercell grain
# model <- glm(richness ~ mean_ndvi + shei_lc + prop_forest, data = sc, ...)
```

### Pre-smoothing before segmentation

An underexplored combination: apply moving-window smoothing *before* running
supercells, so the segmentation responds to neighbourhood context rather than
just local pixel values. This is the `winmove` concept applied upstream of
segmentation:

```r
# Smooth the land cover surface first (proportion of forest in 5x5 window)
smooth_forest <- focal(
  cat_rast,
  w   = matrix(1, 5, 5),
  fun = function(x, ...) wm_prop(x, lc_class = 1L)
)

# Supercells on the smoothed surface — units reflect neighbourhood character
sc_smooth <- supercells(smooth_forest, k = 200, compactness = 0.5)
```

---

## The broader landscape: from geometric to learned spatial units

The progression from regular grids → supercells → learned embeddings all
address the same underlying question: *what is a meaningful spatial unit?* It
is worth understanding the full spectrum, even if only the first two parts are
directly relevant to an immediate grainchanger refactor.

### The spectrum

**Regular nested rasters** (vaster fast path): units are externally imposed and
geometrically regular. Fast, transparent, appropriate when both grids are known
and aligned. The aggregation function carries all the ecological intelligence.

**Supercells** (SLIC-based): units are data-driven but geometrically
constrained — compact, contiguous, based on value similarity. No learning
required, works with any raster data, output is standard sf polygons. The
compactness parameter is the key tuning knob.

**Tile2Vec**: self-supervised ML approach (Jean et al. 2019, AAAI). A CNN is
trained so that spatially nearby image tiles have similar embeddings and
spatially distant tiles have dissimilar embeddings, using triplet loss. The
resulting embedding space encodes what a location "looks like" in a way that
reflects spatial autocorrelation implicitly — nearby locations that look similar
end up close in embedding space regardless of their exact coordinates. You could
cluster these embeddings to obtain ecologically coherent spatial units that no
geometric algorithm would recover.

**SatCLIP** (Klemmer et al. 2023/2025): contrastive location-image
pretraining. A location encoder (using spherical harmonics + sinusoidal
representation networks) is trained to match the visual patterns of globally
sampled Sentinel-2 tiles with their lat/lon coordinates. The result is a
general-purpose location encoder: given any (lat, lon), it returns a vector
summarising the environmental and visual characteristics of that location. The
spatial resolution of the representation is controlled by the number of Legendre
polynomials — a direct analogue to the scale/grain question at the heart of
grainchanger.

SatCLIP embeddings have been shown to improve prediction performance on tasks
including temperature prediction, animal species recognition, and population
density estimation — without needing to explicitly extract and aggregate
predictor rasters. The embedding implicitly contains multi-scale land cover,
climate, and environmental information learned from global imagery.

### How these relate to the grainchanger problem

For a species atlas problem where you have coarse response data (species
richness per grid cell) and fine predictor rasters (land cover, NDVI, etc.),
the modern toolkit offers a progression of sophistication:

| Approach | Coarse units | Predictor aggregation | Learns from data? |
|---|---|---|---|
| vaster + grainchanger | Regular raster | `shei`, `wm_prop`, `var_range` | No |
| supercells + grainchanger | Data-driven polygons | Same functions | Geometry only |
| Tile2Vec clusters | Learned tile clusters | Embedding similarity | Self-supervised |
| SatCLIP embeddings | Implicit (continuous) | Location vector directly | Pretrained global |

These are complementary, not competing. A practical pipeline for a well-resourced
analysis might combine supercells (for interpretable, ecologically grounded
units) with SatCLIP embeddings as additional covariates (capturing what the
hand-crafted indices miss), with the grainchanger-style ecological functions
providing the interpretable link between fine-grain data and response.

### Honest caveats for high-latitude and Southern Ocean work

SatCLIP is pretrained on globally *sampled* Sentinel-2 imagery. Global sampling
means that high-latitude regions — particularly Antarctica, the Southern Ocean,
and subantarctic islands — are almost certainly underrepresented in the training
data relative to inhabited, vegetated mid-latitude surfaces. The visual patterns
of sea ice, open ocean, kelp beds, and subantarctic tussock are likely to be
poorly encoded in the pretrained weights. The method is sound; the pretrained
weights are biased.

Similarly, Tile2Vec and similar contrastive approaches trained on global imagery
will have the same coverage bias. For Antarctic and Southern Ocean applications,
the honest assessment is that these tools are interesting and worth watching, but
using pretrained global weights uncritically would be a mistake. Fine-tuning on
regional data (if you had enough labelled or paired data) or training from
scratch on Southern Ocean imagery would be needed to realise their potential —
which is a research project, not a drop-in tool.

For most practical landscape ecology work (temperate, tropical, Arctic tundra
with reasonable Sentinel-2 coverage), SatCLIP and Tile2Vec embeddings are
genuinely useful today.

---

## See also

**Core tools for the refactor:**

- [Graham et al. 2019](https://doi.org/10.1111/2041-210X.13076) — original
  paper describing the moving-window aggregation method and ecological rationale
- [`{terra}`](https://rspatial.org/terra/) — `focal()`, `extract()`,
  `aggregate()`, `resample()`
- [`{vaster}`](https://github.com/hypertidy/vaster) — cell index arithmetic
  for nested rasters
- [`{supercells}`](https://jakubnowosad.com/supercells/) — SLIC superpixels
  for geospatial rasters; Nowosad & Stepinski (2022),
  doi:10.1016/j.jag.2022.102935
- [`{tidyterra}`](https://dieghernan.github.io/tidyterra/) — ggplot2 methods
  for SpatRaster/SpatVector
- [`{landscapemetrics}`](https://r-spatialecology.github.io/landscapemetrics/)
  — comprehensive terra-native landscape metrics (FRAGSTATS-compatible)

**Broader spatial unit literature:**

- [`{NLMR}`](https://github.com/ropensci/NLMR) — neutral landscape model
  simulation for generating test rasters (still on GitHub, not CRAN)
- [Tile2Vec (Jean et al. 2019)](https://arxiv.org/abs/1805.02855) —
  self-supervised embeddings for spatially distributed data via triplet loss
- [SatCLIP (Klemmer et al. 2023)](https://arxiv.org/abs/2311.17179) —
  global general-purpose location embeddings from Sentinel-2 via contrastive
  location-image pretraining;
  [pretrained models and code on GitHub](https://github.com/microsoft/satclip)
- [MOSAIKS (Rolf et al. 2021)](https://www.nature.com/articles/s41467-021-24638-z)
  — random kitchen sink features from satellite imagery as a simpler
  alternative to learned embeddings for many downstream tasks
