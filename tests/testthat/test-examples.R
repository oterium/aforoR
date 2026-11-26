library(testthat)
library(aforoR)

test_that("examples from documentation work as expected", {
    skip_if_not_installed("EBImage")

    # 1. Preprocess & Scale Detection Examples
    image_path <- system.file("extdata", "otolith.jpg", package = "aforoR")

    # Fallback if the package is not installed but we are running tests locally
    if (image_path == "") {
        image_path <- file.path("../../inst/extdata", "otolith.jpg")
    }

    expect_true(file.exists(image_path))

    px_mm <- detect_scale_bar(image_path, scale_mm = 1)
    expect_true(is.null(px_mm) || (is.numeric(px_mm) && px_mm > 0))

    processed_img <- preprocess_image(image_path)
    expect_s4_class(processed_img, "Image")

    # 2. Extract Contour Example (standard and PCA-aligned)
    contour <- extract_contour(processed_img)
    expect_true(is.matrix(contour))
    expect_gt(nrow(contour), 200)

    contour_aligned <- extract_contour(processed_img, align = TRUE)
    expect_true(is.matrix(contour_aligned))
    expect_equal(nrow(contour_aligned), nrow(contour))

    # 2b. Multi-contour GPA alignment
    aligned_list <- align_contours(list(a = contour, b = contour), n_points = 128)
    expect_named(aligned_list, c("a", "b"))
    expect_equal(nrow(aligned_list$a), 128)

    # 3. Calculate Distances Example
    dists <- calculate_distances(contour, n_points = 512)
    expect_type(dists, "list")
    expect_equal(length(dists$polar$normalized), 512)
    expect_equal(length(dists$perimeter$normalized), 512)

    # 4. Calculate Morphometrics & EFD Examples
    metrics <- calculate_morphometrics(contour, pixels_per_mm = 100)
    expect_equal(metrics$Units, "mm")
    expect_true(all(c("Area", "Perimeter", "Length", "Width", "Feret_Max", "Feret_Min", "PCA_Angle") %in% names(metrics)))

    efd <- calculate_efourier(contour, n_harmonics = 16, norm = TRUE)
    expect_length(efd$an, 16)

    # 5. Wavelet Analysis Example (using distances from step 3 and 1D vector)
    wavelets <- calculate_wavelets(dists, n_scales = 9)
    expect_type(wavelets, "list")
    expect_equal(nrow(wavelets$polar), 9)
    expect_equal(ncol(wavelets$polar), 512)

    wavelets_1d <- calculate_wavelets(dists$polar$normalized, n_scales = 5)
    expect_true(is.matrix(wavelets_1d))
    expect_equal(nrow(wavelets_1d), 5)

    # 6. Full process_images Example (in-memory return + CSV export)
    temp_dir <- file.path(tempdir(), "test_examples_full")
    if (dir.exists(temp_dir)) unlink(temp_dir, recursive = TRUE)
    dir.create(temp_dir)
    file.copy(image_path, file.path(temp_dir, "otolith.jpg"))

    suppressWarnings(
        capture.output(
            res_mem <- process_images(
                folder = temp_dir,
                detect_scale = "auto",
                wavelets = TRUE,
                ef = TRUE,
                save = FALSE,
                testing = FALSE
            )
        )
    )
    expect_type(res_mem, "list")
    expect_s3_class(res_mem$morphometrics, "data.frame")
    expect_false(dir.exists(file.path(temp_dir, "Polar")))
    expect_false(dir.exists(file.path(temp_dir, "Cartesian")))

    # process_images uses cat and progress bars, so we capture the output
    suppressWarnings(
        capture.output(
            process_images(
                folder = temp_dir,
                detect_scale = TRUE,
                wavelets = TRUE,
                ef = TRUE,
                save = TRUE,
                testing = FALSE
            )
        )
    )

    # Verify output folders
    expect_true(dir.exists(file.path(temp_dir, "Polar")))
    expect_true(dir.exists(file.path(temp_dir, "Cartesian")))
    expect_true(file.exists(file.path(temp_dir, "Polar", "MorphometricsEN.csv")))

    unlink(temp_dir, recursive = TRUE)
})
