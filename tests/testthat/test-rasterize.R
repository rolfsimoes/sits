# The extdata MODIS tile has 255 columns and 147 rows; polygons on whole
# columns give exact pixel counts
rasterize_cube <- function() {
    sits_cube(
        source = "BDC", collection = "MOD13Q1-6.1",
        data_dir = system.file("extdata/raster/mod13q1", package = "sits"),
        progress = FALSE
    )
}
# Writes polygons over the given column ranges, with their codes
rasterize_vector <- function(cube, cols, codes) {
    bbox <- sits_bbox(cube)
    res <- (bbox[["xmax"]] - bbox[["xmin"]]) / 255
    polys <- purrr::map(cols, function(col) {
        sf::st_as_sfc(sf::st_bbox(c(
            xmin = bbox[["xmin"]] + (col[[1L]] - 1) * res,
            xmax = bbox[["xmin"]] + col[[2L]] * res,
            ymin = bbox[["ymin"]], ymax = bbox[["ymax"]]
        ), crs = bbox[["crs"]]))
    })
    file <- tempfile(fileext = ".gpkg")
    geom <- do.call(c, polys)
    sf::st_write(sf::st_sf(code = codes, geometry = geom), file,
                 layer = "polys", quiet = TRUE)
    file
}
test_that("Rasterize - polygon on the grid of a cube", {
    cube <- rasterize_cube()
    vector <- rasterize_vector(cube, list(c(1L, 100L)), 2L)
    out <- sits_rasterize(
        vector, cube, field = "code", init = 1L,
        labels = c("1" = "Out", "2" = "In"), multicores = 1L,
        output_dir = tempdir(), version = "rz1", progress = FALSE
    )
    values <- terra::values(terra::rast(out[["file_info"]][[1L]][["path"]]))
    expect_equal(c(table(values)), c("1" = 155L * 147L, "2" = 100L * 147L))
    expect_equal(sits_labels(out), c("1" = "Out", "2" = "In"))
})
test_that("Rasterize - no feature on the cube", {
    cube <- rasterize_cube()
    # columns 300 to 400 are outside the tile, which has 255 columns
    vector <- rasterize_vector(cube, list(c(300L, 400L)), 2L)
    out <- sits_rasterize(
        vector, cube, field = "code", init = 1L,
        labels = c("1" = "Out", "2" = "In"), multicores = 1L,
        output_dir = tempdir(), version = "rz2", progress = FALSE
    )
    values <- terra::values(terra::rast(out[["file_info"]][[1L]][["path"]]))
    expect_equal(c(table(values)), c("1" = 255L * 147L))
})
test_that("Rasterize - tile in several blocks", {
    cube <- rasterize_cube()
    vector <- rasterize_vector(cube, list(c(1L, 100L), c(101L, 255L)), 2:3)
    output_dir <- tempfile()
    dir.create(output_dir)
    # blocks of 100 by 50 pixels divide the tile in 3 by 3 blocks
    out <- .rasterize_tile(
        tile = .tile(cube), vector = vector, field = "code", init = 1L,
        labels = c("1" = "Out", "2" = "A", "3" = "B"),
        block = c(ncols = 100L, nrows = 50L), multicores = 1L, memsize = 4L,
        output_dir = output_dir, version = "blocks", progress = FALSE
    )
    values <- terra::values(terra::rast(out[["file_info"]][[1L]][["path"]]))
    values <- matrix(values, ncol = 255L, byrow = TRUE)
    # each block is in its place
    expect_true(all(values[, 1:100] == 2L))
    expect_true(all(values[, 101:255] == 3L))
})
test_that("Rasterize - vector in another CRS", {
    cube <- rasterize_cube()
    file <- rasterize_vector(cube, list(c(1L, 100L)), 2L)
    # points along the edges keep the polygon in place in the other CRS
    polys <- sf::st_segmentize(sf::read_sf(file), dfMaxLength = 250)
    polys <- sf::st_transform(polys, "EPSG:4326")
    out <- sits_rasterize(
        polys, cube, field = "code", init = 1L,
        labels = c("1" = "Out", "2" = "In"), multicores = 1L,
        output_dir = tempdir(), version = "rzcrs", progress = FALSE
    )
    values <- terra::values(terra::rast(out[["file_info"]][[1L]][["path"]]))
    values <- matrix(values, ncol = 255L, byrow = TRUE)
    expect_true(all(values[, 1:100] == 2L))
    expect_true(all(values[, 101:255] == 1L))
})
test_that("Rasterize - vector as path, sf and SpatVector", {
    cube <- rasterize_cube()
    file <- rasterize_vector(cube, list(c(1L, 100L), c(101L, 255L)), 2:3)
    polys <- sf::read_sf(file)
    output_dir <- tempfile()
    dir.create(output_dir)
    counts <- function(vector, version) {
        out <- sits_rasterize(
            vector, cube, field = "code", init = 1L,
            labels = c("1" = "Out", "2" = "A", "3" = "B"), multicores = 1L,
            output_dir = output_dir, version = version, progress = FALSE
        )
        c(table(terra::values(terra::rast(out[["file_info"]][[1L]][["path"]]))))
    }
    both <- c("2" = 100L * 147L, "3" = 155L * 147L)
    expect_equal(counts(file, "path"), both)
    expect_equal(counts(polys, "sf"), both)
    expect_equal(counts(terra::vect(polys), "terra"), both)
    # temporary layers go away and the file of the user stays
    expect_length(
        list.files(file.path(output_dir, ".sits"), pattern = "^vector_"), 0L
    )
    expect_true(file.exists(file))
    expect_error(counts(sf::st_geometry(polys), "sfc"))
    expect_error(counts(1L, "num"))
})
