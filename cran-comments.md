## CRAN Submission Comments

Development version 'aforoR' (0.3.0.9000), preparing for release after 0.3.0.

### Test environments
* Windows 10 x64, R 4.4.2 (local)
* Ubuntu Linux (via GitHub Actions: R-release, R-devel)
* macOS (via GitHub Actions: R-release)
* Windows (via GitHub Actions: R-release)

### R CMD check results
There were 0 ERRORS and 0 WARNINGS.

### Notes
* `installed size is 10.2Mb`: The package contains 10 comprehensive HTML documentation vignettes (doc/ 8.6Mb) demonstrating multi-scale wavelet, Elliptic Fourier, CSS, and morphological otolith shape analysis.
* `checking for future file timestamps`: Local build artifact on Windows machine during check (`unable to verify current time`).

### Method References
The methodology implemented in this package is described in the following peer-reviewed publications cited in the DESCRIPTION and package documentation:
* Parisi-Baradad et al. (2005) <doi:10.1071/MF04162>
* Piera et al. (2005) <doi:10.1071/MF04163>
* Lombarte et al. (2006) <doi:10.3989/scimar.2006.70n1147>
* Manjabacas et al. (2025) <doi:10.1016/j.fishres.2024.107242>
* Kuhl & Giardina (1982) <doi:10.1016/0146-664X(82)90034-X>
* Mokhtarian & Mackworth (1986) <doi:10.1109/TPAMI.1986.4767750>
* Delaigle, Hall & Bathia (2012) <doi:10.1093/biomet/ass003>

### Downstream dependencies
There are currently no downstream dependencies on CRAN.
