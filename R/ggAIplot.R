# AI friendly plot----
options(bitmapType = 'cairo')

#' Deep copy a ggplot object
#'
#' Create a complete independent copy of a ggplot object via serialization.
#' This avoids reference semantics that can cause unintended side effects
#' when modifying plot layers.
#'
#' @param p A ggplot object to copy.
#'
#' @return A new ggplot object that is a deep copy of the input.
#'
#' @export
deepcopy <- function(p) {
  unserialize(serialize(p, NULL))
}

gg0point <- function(plot){
  newplot <- deepcopy(plot)
  newplot$layers[[1]]$aes_params$size <- -1
  return(newplot)
}

#' Raster points in UMAP for AI-compatible PDF output
#'
#' Convert the point layer of a ggplot to a raster image and annotate it back,
#' producing PDF files that are small and easily loaded by AI / vector graphics
#' software. This function is suitable for plots with a single coordinate system
#' (no facets).
#'
#' @param plot A ggplot object, typically a UMAP/tSNE scatter plot.
#' @param calibration Numeric vector of length 4 specifying offsets for the
#'   raster image placement: c(xmin, xmax, ymin, ymax). Default is c(0,0,0,0).
#' @param width Width of the temporary PNG raster in inches. Default is 10.
#' @param height Height of the temporary PNG raster in inches. Default is 10.
#' @param dpi Resolution of the temporary PNG raster. Default is 300.
#'
#' @return A ggplot object with point layer replaced by a rasterized image.
#'
#' @author Li Ziyi
#'
#' @importFrom cowplot theme_nothing
#' @importFrom ggplot2 ggplot_build annotation_raster ggsave
#' @importFrom png readPNG
#'
#' @export
ggAIplot <- function(plot, calibration = c(0,0,0,0), width = 10, height = 10, dpi = 300){
  plot.png <- plot + cowplot::theme_nothing()
  ggsave(plot.png, filename = "./temp.png", width = width, height = height, dpi = dpi)
  img <- png::readPNG("./temp.png")
  file.remove("./temp.png")
  blank.plot <- gg0point(plot)
  range.values <- c(
    ggplot_build(plot = blank.plot)$layout$panel_params[[1]]$x.range,
    ggplot_build(plot = blank.plot)$layout$panel_params[[1]]$y.range
  )
  plot.pdf <- blank.plot +
    annotation_raster(img, 
                      xmin = range.values[1] + calibration[1], 
                      xmax = range.values[2] + calibration[2],
                      ymin = range.values[3] + calibration[3], 
                      ymax = range.values[4] + calibration[4])
  return(plot.pdf)
}

annotation_raster.grid <- 
  function (raster, xmin, xmax, ymin, ymax, interpolate = FALSE, data) {
    raster <- grDevices::as.raster(raster)
    layer(data = data, mapping = NULL, stat = StatIdentity, 
          position = PositionIdentity, geom = GeomRasterAnn, inherit.aes = FALSE, 
          params = list(raster = raster, xmin = xmin, xmax = xmax, 
                        ymin = ymin, ymax = ymax, interpolate = interpolate))
  }
#' Raster points in multi-facet UMAP for AI-compatible PDF output
#'
#' Rasterize point layers in a multi-facet ggplot to produce AI-friendly PDFs.
#' This function is suitable for plots with faceted coordinates.
#'
#' @param plot A ggplot object with facets.
#' @param facet.by Character string naming the column in the plot data that
#'   defines the facets.
#' @param calibration Numeric vector of length 4 specifying offsets for the
#'   raster image placement: c(xmin, xmax, ymin, ymax). Default is c(0,0,0,0).
#' @param width Width of each temporary PNG raster in inches. Default is 10.
#' @param height Height of each temporary PNG raster in inches. Default is 10.
#' @param dpi Resolution of each temporary PNG raster. Default is 300.
#'
#' @return A ggplot object with facet point layers replaced by rasterized
#'   images.
#'
#' @author Li Ziyi
#'
#' @importFrom cowplot theme_nothing
#' @importFrom ggplot2 ggplot_build ggsave
#' @importFrom png readPNG
#'
#' @export
ggAIplot.grid <- function(plot, facet.by, calibration = c(0,0,0,0), width = 10, height = 10, dpi = 300){
  plot.data <- plot$data
  plot.pdf <- gg0point(plot)
  range.values <- c(
    ggplot_build(plot = plot.pdf)$layout$panel_params[[1]]$x.range,
    ggplot_build(plot = plot.pdf)$layout$panel_params[[1]]$y.range
  )
  for(variable in unique(plot.data[,facet.by])){
    temp.plot.png <- plot + cowplot::theme_nothing()
    temp.plot.png$data <- temp.plot.png$data[temp.plot.png$data[,facet.by] == variable,]
    ggsave(temp.plot.png, filename = "./temp.png", width = width, height = height, dpi = dpi)
    img <- png::readPNG("./temp.png")
    file.remove("./temp.png")
    ggimg <- annotation_raster.grid(img, 
                                    xmin = range.values[1] + calibration[1], 
                                    xmax = range.values[2] + calibration[2],
                                    ymin = range.values[3] + calibration[3], 
                                    ymax = range.values[4] + calibration[4],
                                    data = temp.plot.png$data[1,])
    plot.pdf <- plot.pdf + ggimg
  }
  return(plot.pdf)
}
