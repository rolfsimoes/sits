#' @title Path of the vector layer to be rasterized
#' @keywords internal
#' @noRd
#' @param  vector      Path to a vector file, sf object or SpatVector
#' @param  output_dir  Directory of the results
#' @param  version     Version of result
#' @return Path to a vector file readable by OGR
.rasterize_vector_path <- function(vector, output_dir, version) {
    UseMethod(".rasterize_vector_path", vector)
}
#' @export
.rasterize_vector_path.character <- function(vector, output_dir, version) {
    .check_file(vector)
    vector
}
#' @export
.rasterize_vector_path.sf <- function(vector, output_dir, version) {
    .rasterize_vector_path(.raster_open_vect(vector), output_dir, version)
}
#' @export
.rasterize_vector_path.SpatVector <- function(vector, output_dir, version) {
    file <- .file_path(
        "vector", version, ext = "gpkg",
        output_dir = file.path(output_dir, ".sits"), create_dir = TRUE
    )
    # the workers read the features of each block from this file
    .raster_write_vect(vector, file)
}
#' @export
.rasterize_vector_path.default <- function(vector, output_dir, version) {
    stop(.conf("messages", ".rasterize_vector_path"))
}
#' @title Burn the features of a vector layer onto one block
#' @keywords internal
#' @noRd
#' @param  chunk   Chunk of the tile (block and its bounding box)
#' @param  vector  Path to a vector file
#' @param  field   Attribute field to burn
#' @param  init    Fill value for pixels the vector does not cover
#' @return Matrix with one column and one row per pixel of the block
.rasterize_block_values <- function(chunk, vector, field, init) {
    # the edges of the block bend in another CRS, so they go as many points
    x <- seq(.xmin(chunk), .xmax(chunk), length.out = 101L)
    y <- seq(.ymin(chunk), .ymax(chunk), length.out = 101L)
    edges <- .raster_project_xy(
        xy = rbind(
            cbind(x, .ymin(chunk)), cbind(x, .ymax(chunk)),
            cbind(.xmin(chunk), y), cbind(.xmax(chunk), y)
        ),
        from = .crs(chunk), to = .raster_crs_vect(vector)
    )
    # read only the features that touch the block
    features <- .raster_read_vect(vector, extent = c(
        xmin = min(edges[, 1L]), xmax = max(edges[, 1L]),
        ymin = min(edges[, 2L]), ymax = max(edges[, 2L])
    ))
    if (nrow(features) == 0L) {
        return(matrix(init, nrow = .ncols(chunk) * .nrows(chunk), ncol = 1L))
    }
    rast <- .raster_new_rast(
        nrows = .nrows(chunk), ncols = .ncols(chunk),
        xmin = .xmin(chunk), xmax = .xmax(chunk),
        ymin = .ymin(chunk), ymax = .ymax(chunk),
        nlayers = 1L, crs = .crs(chunk)
    )
    burned <- .raster_rasterize(
        vect = .raster_project_vect(features, .crs(chunk)),
        rast = rast, field = field, background = init
    )
    .raster_values_mem(burned)
}
#' @title Rasterize a vector layer onto one tile's grid
#' @keywords internal
#' @noRd
#' @param  tile        Subset of a data cube (defines the destination grid)
#' @param  vector      Path to a vector file
#' @param  field       Attribute field to burn
#' @param  init        Fill value for pixels the vector does not cover
#' @param  labels      Output labels
#' @param  block       Image block to be processed
#' @param  multicores  Number of cores to run the function
#' @param  memsize     Maximum overall memory (in GB) to run the function
#' @param  output_dir  Directory where the image will be saved
#' @param  version     Version of result
#' @param  progress    Show progress bar?
#' @return Rasterized class_cube tile
.rasterize_tile <- function(tile,
                            vector,
                            field,
                            init,
                            labels,
                            block,
                            multicores,
                            memsize,
                            output_dir,
                            version,
                            progress) {
    # a class cube has only the class band
    band <- "class"
    # Output file
    out_file <- .file_derived_name(
        tile = tile, band = band, version = version, output_dir = output_dir
    )
    # Resume feature
    if (all(.raster_is_valid(out_file, output_dir = output_dir))) {
        .check_recovery()
        class_tile <- .tile_derived_from_file(
            file = out_file,
            band = band,
            base_tile = tile,
            derived_class = "class_cube",
            labels = labels,
            update_bbox = FALSE
        )
        return(.tile_update_label(
            tile = class_tile, labels = labels,
            multicores = multicores, memsize = memsize
        ))
    }
    band_conf <- .conf_derived_band(derived_class = "class_cube", band = band)
    .check_that(init != .miss_value(band_conf))
    # Create chunks as jobs
    chunks <- .tile_chunks_create(tile = tile, overlap = 0L, block = block)
    # start parallel process
    block_files <- .jobs_map_parallel_chr(chunks, function(chunk) {
        # Get job block
        block <- .block(chunk)
        # Output file name
        block_file <- .file_block_name(
            pattern = .file_pattern(out_file),
            block = block,
            output_dir = output_dir
        )
        # Resume processing in case of failure
        if (all(.raster_is_valid(block_file))) {
            return(block_file)
        }
        values <- .rasterize_block_values(
            chunk = chunk, vector = vector, field = field, init = init
        )
        .raster_write_block(
            files = block_file, block = block, bbox = .bbox(chunk),
            values = values, data_type = .data_type(band_conf),
            missing_value = .miss_value(band_conf), crop_block = NULL
        )
        # Free memory
        gc()
        # Returned value
        block_file
    }, progress = progress)
    # Merge blocks into a new class_cube tile
    class_tile <- .tile_derived_merge_blocks(
        file = out_file,
        band = band,
        labels = labels,
        base_tile = tile,
        block_files = block_files,
        derived_class = "class_cube",
        multicores = .jobs_multicores(),
        update_bbox = FALSE
    )
    # Update tile labels
    .tile_update_label(
        tile = class_tile, labels = labels,
        multicores = multicores, memsize = memsize
    )
}
