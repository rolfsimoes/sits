#' @title Rasterize a vector layer onto a data cube's grid
#' @name sits_rasterize
#'
#' @author Rolf Simoes, \email{rolfsimoes@@gmail.com}
#'
#' @description
#' Burns a vector layer (polygons or lines, any format GDAL reads) onto the
#' grid of an existing raster data cube, tile by tile and block by block,
#' producing a new \code{class_cube}.
#'
#' @details
#' Pixels outside the vector's coverage are set to \code{init}.
#'
#' @param vector        Path to a vector file readable by GDAL, an
#'                      \code{sf} object or a \code{SpatVector}.
#' @param template_cube A \code{raster_cube} whose spatial properties (tiles,
#'                      CRS, extent, resolution, blocks) define the output
#'                      grid; its pixel values are not read.
#' @param field        Attribute field of \code{vector} to burn.
#' @param labels       Named vector mapping the burned integer codes to
#'                      class names (as in \code{\link[sits]{sits_reclassify}}).
#' @param ...          Other parameters for specific methods.
#' @param init         Fill value for pixels the vector does not cover
#'                      (default 0).
#' @param memsize      Memory available for processing (in GB).
#' @param multicores   Number of cores to be used for processing.
#' @param output_dir   Directory where files will be saved.
#' @param version      Version of resulting image (character).
#' @param progress     Show progress bar?
#'
#' @return A \code{class_cube} with the vector burned onto the grid of
#'   \code{template_cube}.
#'
#' @examples
#' if (sits_run_examples()) {
#'     # Sentinel-2 class cube of a tile in Rondonia, used for its grid
#'     cube <- sits_cube(
#'         source = "MPC", collection = "SENTINEL-2-L2A",
#'         data_dir = system.file("extdata/raster/classif", package = "sits"),
#'         parse_info = c(
#'             "X1", "X2", "tile", "start_date", "end_date", "band", "version"
#'         ),
#'         bands = "class",
#'         labels = c(
#'             "1" = "ClearCut_Fire", "2" = "ClearCut_Soil",
#'             "3" = "ClearCut_Veg", "4" = "Forest"
#'         )
#'     )
#'     # PRODES deforestation map of the same area, as polygons
#'     prodes_dir <- system.file("extdata/raster/prodes", package = "sits")
#'     prodes <- terra::rast(list.files(prodes_dir, full.names = TRUE))
#'     polygons <- terra::as.polygons(prodes)
#'     names(polygons) <- "code"
#'     # burn the PRODES classes onto the grid of the Sentinel-2 cube
#'     prodes_cube <- sits_rasterize(
#'         vector = polygons, template_cube = cube, field = "code",
#'         labels = c(
#'             "1" = "Forest", "11" = "d2012", "16" = "d2017",
#'             "17" = "d2018", "27" = "d2019", "29" = "d2020",
#'             "32" = "Clouds2021", "33" = "d2021"
#'         ),
#'         output_dir = tempdir()
#'     )
#' }
#' @export
sits_rasterize <- function(vector,
                           template_cube,
                           field,
                           labels,
                           ...,
                           init = 0L,
                           memsize = 4L,
                           multicores = 2L,
                           output_dir,
                           version = "v1",
                           progress = TRUE) {
    .check_set_caller("sits_rasterize")
    # workers cannot evaluate a promise of the caller
    force(vector); force(field); force(init); force(labels)
    # Preconditions
    .check_is_raster_cube(template_cube)
    .check_that(.has(field))
    .check_int_parameter(memsize, min = 1L, max = 16384L)
    .check_int_parameter(multicores, min = 1L, max = 2048L)
    .check_output_dir(output_dir)
    version <- .message_version(version)
    progress <- .message_progress(progress)
    vector_path <- .rasterize_vector_path(vector, output_dir, version)
    # a file given by the user is not ours to remove
    if (!is.character(vector)) {
        on.exit(unlink(vector_path), add = TRUE)
    }

    # The following functions define optimal parameters for parallel processing
    block <- .raster_file_blocksize(
        .raster_open_rast(.tile_path(template_cube))
    )
    job_block_memsize <- .jobs_block_memsize(
        block_size = .block_size(block = block, overlap = 0L),
        # measured: a block job uses up to 60 bytes per pixel
        npaths = 1L, nbytes = 16L,
        proc_bloat = .conf("processing_bloat")
    )
    multicores <- .jobs_max_multicores(
        job_block_memsize = job_block_memsize,
        memsize = memsize, multicores = multicores
    )
    block <- .jobs_optimal_block(
        job_block_memsize = job_block_memsize, block = block,
        image_size = .tile_size(.tile(template_cube)), memsize = memsize,
        multicores = multicores
    )
    # Prepare parallel processing
    started <- .parallel_start(workers = multicores)
    on.exit(.parallel_stop(started), add = TRUE)
    # Process each tile sequentially (blocks within a tile run in parallel)
    class_cube <- .cube_foreach_tile(template_cube, function(tile) {
        .rasterize_tile(
            tile = tile, vector = vector_path, field = field,
            init = init, labels = labels,
            block = block, multicores = multicores, memsize = memsize,
            output_dir = output_dir, version = version, progress = progress
        )
    })
    class(class_cube) <- c("class_cube", class(class_cube))
    class_cube
}
