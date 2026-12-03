#' Fit von Bertalanffy growth model with ADMB
#' @param run_vb_out Output list returned by \code{run_vb} function
#' @param plot_type Type of plot to draw. Options are "scatter" or "hex" (see Details)
#' @param col_points Color of points plotted when `plot_type = scatter`.
#' @param scale_points Scaling factor to multiply by point size (`cex`) values when `plot_type = scatter` to decrease or increase point size.
#' @param col_line Color of fitted lines
#' @param lwd Line width of fitted lines
#' @param nbins_hex Number of bins when `plot_type = hex`, passed to the `bins` argument of \code{\link[ggplot2]{geom_hex}}.
#' @param col_hex_palette Name of color palette to used to set colors of hexagons when `plot_type = hex`, passed to the `options` argument of \code{\link[ggplot2]{scale_fill_viridis_c}}.
#' @param col_hex_alpha Alpha value used to set transparency of colors of hexagons when `plot_type = hex`, passed to the `alpha` argument of \code{\link[ggplot2]{scale_fill_viridis_c}}.
#' @param xlab X-axis label
#' @param ylab Y-axis label
#' @param main Main plot title
#' @returns Draws a plot in the active device. When `plot_type = hex`, the function invisibly returns the standard ggplot output object.
#' @keywords bam stock assessment fisheries
#' @author Nikolai Klibansky
#' @details If `plot_type = scatter`, the function will plot observed ages versus lengths using \code{base::plot}, with point size scaled by the inverse weights provided. If `plot_type = hex`, the function will bin observations into hexagonal polygons, shaded based on `col_hex_palette`, to show the density of data. For either `plot_type`, the predicted lengths from fitted von Bertalanffy growth model and lower and upper confidence bands will be overlain.
#' @export
#' @examples
#' \dontrun{
#' # Run von Bertalanffy growth model, fitting to default data set for gray triggerfish.
#' vb_out <- run_vb()
#' # plot results as scatterplot
#' plot_vb(vb_out)
#' # change some plotting parameters
#' plot_vb(vb_out,col_points=rgb(0.5,0,1,0.2),scale_points = 1.2,lwd=3)
#' # plot results as hex plot
#' plot_vb(vb_out,plot_type="hex")
#' # Change some plotting parameters
#' plot_vb(vb_out,plot_type="hex",col_hex_palette = "magma",nbins_hex = 100,col_line = "green2")
#' # When plot_type="hex", you can also use standard ggplot coding to modify the plot further
#' p <- plot_vb(vb_out,plot_type="hex")
#' p + theme_dark() # Change the theme if you like that sort of thing.
#' }
#'

plot_vb <- function(run_vb_out,
                    plot_type="scatter",
                    col_points=rgb(0,0,1,0.1),
                    scale_points=.5,
                    col_line="black",
                    lwd=1,
                    nbins_hex=50,
                    col_hex_palette="plasma",
                    col_hex_alpha=0.7,
                    xlab="age",
                    ylab="length (mm)",
                    main="von Bertalanffy growth model fit"){
  ob <- run_vb_out$data_ob
  pr <- run_vb_out$data_pr

  # scatterplot with point size to indicate inverse weights
  if(plot_type=="scatter"){
    plot(ob$age,ob$length,cex=scale_points+ob[,4]/max(ob[,4]),col=col_points,pch=16,
         xlab=xlab,ylab=ylab,main=main)
    points(pr$age,pr$len,type="l",   lty=1,lwd=lwd,col=col_line)
    points(pr$age,pr$len_lo,type="l",lty=2,lwd=lwd,col=col_line)
    points(pr$age,pr$len_up,type="l",lty=2,lwd=lwd,col=col_line)
  } else if(plot_type=="hex"){
    # hexplots showing density of points
    ggplot2::ggplot() +
      ggplot2::geom_hex(data=ob, ggplot2::aes(x = age, y = length), bins = nbins_hex) +
      ggplot2::scale_fill_viridis_c(option = col_hex_palette,alpha=col_hex_alpha) +
      ggplot2::geom_line(data = pr, ggplot2::aes(x = age, y = len),
                         color = col_line, linewidth = lwd) +
      ggplot2::geom_line(data = pr, ggplot2::aes(x = age, y = len_lo),
                         color = col_line, linewidth = lwd,linetype = "dashed") +
      ggplot2::geom_line(data = pr, ggplot2::aes(x = age, y = len_up),
                         color = col_line, linewidth = lwd,linetype = "dashed") +
      ggplot2::theme_minimal() +
      ggplot2::labs(
        title = main,
        x = xlab,
        y = ylab
      )
  }
}
