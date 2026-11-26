
<!-- README.md is generated from README.Rmd. Please edit that file -->

# aforoR <img src="man/figures/logo.png" align="right" height="139" alt="aforoR logo" />

<p class="lead">

<strong>Anàlisi de FORmes d’Otòlits</strong>: Shape Analysis of Fish
Otoliths and Biological Contours
</p>

<!-- badges: start -->

[![R-CMD-check](https://github.com/oterium/aforoR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/oterium/aforoR/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/856873008.svg)](https://doi.org/10.5281/zenodo.18449478)
<!-- badges: end -->

### Overview

**aforoR** is an R package designed for high-precision **Shape Analysis
of Fish Otoliths**. It implements the methodology established by the
*AFORO* team (Parisi-Baradad et al., 2005; Lombarte et al., 2006;
Manjabacas et al., 2025), providing a complete workflow from image
preprocessing.

While specifically optimized for otoliths, the package is equally
powerful for analyzing other closed biological structures such as
leaves, statoliths, beaks, and shells.

### Key Features

- **Automatic Scale Detection**: Automatically identifies 1mm scale bars
  in images to convert pixel measurements to physical units (mm).
- **Basic Morphometrics**: Computation of basic geometric measures
  (Area, Perimeter, Length, Width).
- **Multi-scale Wavelet Analysis**: Decomposition of contours using
  discrete wavelet transforms for detailed frequency-based shape
  characterization.
- **Elliptic Fourier Descriptors (EFDs)**: Standard Fourier-based shape
  analysis.
- **Curvature Scale Space (CSS)**: Geometric approach for detecting
  inflection points at multiple smoothing scales.
- **Optimal Point Selection**: Implementation of the Delaigle, Hall &
  Bathia (2012) algorithm for identifying the most discriminative points
  in functional data.
- **Batch Processing**: Efficiently process entire directories of images
  with automated output generation.

------------------------------------------------------------------------

### Installation

``` r
# Install released version from CRAN:
install.packages("aforoR")

# Or development version from GitHub:
# if (!require("devtools")) install.packages("devtools")
# devtools::install_github("oterium/aforoR")

# Load the package
library(aforoR)
```

### Quick Start

**aforoR** guarantees 1-to-1 numerical parity between the **automated
batch pipeline** (`process_images()`) and the **step-by-step manual
pipeline**. You can test both workflows immediately using the sample
otolith images bundled with the package:

#### 1. Automated Batch Pipeline

``` r
library(aforoR)

# Path to bundled sample images (or replace with your own folder)
image_folder <- system.file("extdata", package = "aforoR")

# Run the complete automated pipeline:
# Scale Detection -> Preprocessing -> Contour -> Distances -> Wavelets -> EFD -> Morphometrics
results <- process_images(
  folder = image_folder,
  detect_scale = "auto",   # Automatically detect 1 mm scale bars
  start_points = "auto",   # Automatically detect anatomical rostrum
  wavelets = TRUE,         # Compute wavelet coefficients
  ef = TRUE,               # Compute Elliptic Fourier Descriptors
  save = FALSE,            # In-memory evaluation (set TRUE to export CSVs)
  testing = FALSE          # Set TRUE to generate diagnostic zonal/wavelet JPEGs
)

# Inspect returned morphometrics and descriptors
head(results$morphometrics)
str(results$polar[[1]][c("Distancia_Norm", "Wavelet_5", "elliptic")])

# Interactive mode: manually click the scale bar and/or rostrum on each image:
# process_images(folder = image_folder, detect_scale = "manual", start_points = "manual")
```

#### 2. Step-by-Step Manual Pipeline (1-to-1 Parity)

``` r
library(aforoR)

sample_image <- system.file("extdata", "otolith.jpg", package = "aforoR")

# 1. Load image & calibrate scale (use select_scale_bar() for interactive clicking)
img   <- read_and_process_image(sample_image)
px_mm <- detect_scale_bar(img, scale_mm = 1)

# 2. Preprocess & extract clockwise contour (align = TRUE for single-specimen PCA alignment)
binary_img <- preprocess_image(img)
contour    <- extract_contour(binary_img, align = FALSE)

# Optional: Generalized Procrustes Analysis (GPA) across multiple contours
# aligned <- align_contours(list(contour1, contour2), n_points = 512)

# 3. Compute descriptors (same numerical output as process_images())
morpho   <- calculate_morphometrics(contour, pixels_per_mm = px_mm)
dists    <- calculate_distances(contour, n_points = 512, start_point = "auto")
wavelets <- calculate_wavelets(dists, n_scales = 9)
efd      <- calculate_efourier(contour, n_harmonics = 32, norm = TRUE)
css      <- calculate_css(contour, n_points = 512)
```

------------------------------------------------------------------------

### Learning Resources (Vignettes)

New to `aforoR`? Start with the visual [**Workflow Cheat
Sheet**](https://oterium.github.io/aforoR/articles/Workflow_Cheatsheet.html)
([**Download 2-Page
PDF**](https://oterium.github.io/aforoR/aforoR_cheatsheet.pdf)) mapping
every automated stage to its step-by-step manual equivalent, or explore
the full tutorials below:

#### Quick Reference

| Guide | Description |
|:---|:---|
| [**aforoR Workflow Cheat Sheet**](https://oterium.github.io/aforoR/articles/Workflow_Cheatsheet.html) ([**PDF**](https://oterium.github.io/aforoR/aforoR_cheatsheet.pdf)) | Visual dual-track map (automated vs. manual), all 21 functions, copy-paste recipes, and pitfalls. |

#### AFORO Classic

| Tutorial | Description |
|:---|:---|
| [**Comparing Shape Descriptors**](https://oterium.github.io/aforoR/articles/Shape_Descriptors.html) | Comparison between EFD, Wavelets, and CSS for otolith analysis. |
| [**Image Preprocessing & Contour Extraction**](https://oterium.github.io/aforoR/articles/Obtaining_Contour.html) | Introduction to the core image processing, orientation, and contour extraction workflow. |
| [**Wavelet Theory & Fundamentals**](https://oterium.github.io/aforoR/articles/Knowing_Wavelets.html) | Technical background on wavelet transform and scales. |
| [**Population Discrimination with Wavelets**](https://oterium.github.io/aforoR/articles/Working_Wavelets.html) | Deep dive into wavelet-based population comparison, PCA, and classification models. |

#### AFORO Experimental

| Tutorial | Description |
|:---|:---|
| [**Detecting Shape Phenotypes**](https://oterium.github.io/aforoR/articles/Phenotypes.html) | Detection of different phenotypes based on shape clustering. |
| [**Lobe Analysis with Wavelets**](https://oterium.github.io/aforoR/articles/Analyzing_Lobes.html) | Specialized analysis of specific morphological features (lobes). |
| [**Optimal Point Selection (Delaigle, Hall & Bathia)**](https://oterium.github.io/aforoR/articles/Point_Selection.html) | Sequential point selection for classification using the Delaigle, Hall & Bathia ML algorithm. |
| [**Applications of Otolith Size**](https://oterium.github.io/aforoR/articles/Otolith_Morphometry.html) | Guide to calculating basic morphometric measures and modeling allometric relationships. |

#### Bibliography

| Resource | Description |
|:---|:---|
| [**References**](https://oterium.github.io/aforoR/articles/References.html) | Bibliography and datasets used in the package. |

------------------------------------------------------------------------

### Citation

If you use **aforoR** in your research, please cite it as:

Otero-Ferrer, J.L., Tuset, V.M., Manjabacas, A., Lombarte, A. (2026).
*aforoR*: Anàlisi de FORmes d’Otòlits / Shape Analysis of Fish Otoliths.
R package version 0.3.0. <https://github.com/oterium/aforoR>

### Acknowledgments

Developed by **JLOF, VMT, AM, and AL**. Based on the AFORO methodology
(Parisi-Baradad et al., 2005; Lombarte et al., 2006; Manjabacas et al.,
2025) for marine science and morphological research.

<div data-align="center">

<br>
<p>

<b>Happy Otolith Analysis!</b>
</p>

<sub>Made for the fisheries science community</sub> <br><br>
<a href="https://github.com/oterium/aforoR">
<img src="https://img.shields.io/github/stars/oterium/aforoR?style=social" alt="GitHub stars">
</a>

</div>
