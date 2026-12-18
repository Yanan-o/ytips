#' @title Color palette helper
#' @description Generates a color vector from one of three preset palettes.
#'
#' @param n Positive integer number of colors, or an integer index vector.
#' @param colbar Integer palette ID: `1`, `2`, or `3`.
#' @return A character vector of colors.
#' @examples
#' color_y(4)
#' color_y(4:5, colbar = 2)
#' @family plot-tools
#' @export
#'

color_y <- function(n, colbar = 3){
  if(colbar == 1){c("black", "steelblue2", "#FF1493") -> cols}
  if(colbar == 2){c("#A9D179", "#F5AE6B", "#4387B5", "#CC79A7", "#BCB8D3", "#84CAC0", "#fc9272") -> cols}
  if(colbar == 3){c("#15983DFF", "#149BEDFF", "#EC579AFF", "#FA6B09FF", "#8F2F8BFF", "#EE0011FF", "#F9B90AFF") -> cols}
  if(length(n) == 1){if(n > 7){grDevices::colorRampPalette(c("steelblue2", "white", "#FF1493"))(n) -> cols};
    if(n == 1){"black" -> cols}; if(n == 2){cols[c(2, 3)] -> cols}; if(n > 2 & n < 8){cols[1:n] -> cols}
  } else{cols[n] -> cols}; return(cols) }



#' @title Default clean ggplot theme
#' @description Creates the package's default white-background theme.
#'
#' @param base.size Positive numeric base font size; default `11`.
#' @return A ggplot2 theme object.
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_y()
#' @family plot-tools
#' @export
#'

theme_y <- function(base.size = 11){
  theme_bw(base_size = base.size) +
  theme(panel.grid = element_blank()) + theme(legend.background = element_blank()) +
  theme(axis.text = element_text(colour = 1), plot.title = element_text(hjust = .5, face = "bold", size = 9))
  }


no_legend <- theme(legend.position = "none")
no_axis_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank())
no_axis_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
no_axis_y_title <- theme(axis.title.y = element_blank())
no_axis_x_title <- theme(axis.title.x = element_blank())



#' @title Add panel-relative labels to a ggplot
#' @description Adds one or more plotmath or plain-text labels using 0--1 panel
#' coordinates.
#'
#' @param plot A ggplot object.
#' @param labels Character vector of labels.
#' @param loc Numeric vector of length two giving panel-relative x/y coordinates.
#' @param inc Numeric panel-relative vertical spacing between labels.
#' @param cols Character vector of label colours.
#' @param size Numeric label size in millimetres.
#' @param parse Logical; `TRUE` parses labels as plotmath expressions.
#' @return A ggplot object with the labels added.
#' @export
#'

y_add_labels <- function(plot, labels, loc = c(.02, .98), inc = .1, cols = "black", size = 2.8, parse = TRUE){
  labels <- as.character(labels); labels <- labels[!is.na(labels) & labels != " "]
  if(length(labels) == 0){return(plot)}; labels <- if(parse){parse(text = labels)} else{labels}
  cols <- rep(cols, length.out = length(labels)); y <- loc[2] - (seq_along(labels) - 1)*inc
  rr <- grid::textGrob(labels, x = grid::unit(rep(loc[1], length(labels)), "npc"), y = grid::unit(y, "npc"),
                       just = c(0, 1), gp = grid::gpar(fontsize = size*2.85, col = cols))
  plot + ggplot2::annotation_custom(rr, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
}



#' @title Save or print a ggplot or patchwork figure
#' @description Prints a ggplot or patchwork figure, or saves it as a TIFF.
#'
#' @param p A ggplot object or a list of ggplot objects.
#' @param nrow Positive integer number of plot rows.
#' @param width Numeric figure width in inches.
#' @param height Numeric figure height in inches.
#' @param spacer Optional integer positions at which to insert blank panels.
#' Spacer cells do not affect shared-axis or title placement.
#' @param xlim,ylim Optional numeric vectors of length two for shared axis limits.
#' @param x.axis,y.axis Logical; `FALSE` removes axis text and ticks from all
#' but the bottom-most or left-most real panels.
#' @param x.lab,y.lab Logical; `FALSE` removes axis titles from all but the
#' bottom-most or left-most real panels.
#' @param lab.collect Patchwork axis-title collection setting.
#' @param title.p Optional character vector of titles assigned to real panels
#' in order.
#' @param save Output path without `.tiff`; `NULL` prints the figure.
#' @param tag.levels Optional panel-label scheme accepted by patchwork.
#' @param dpi Positive numeric output resolution; default `300`.
#' @param show.legend One of `"collect"` (combine legends), `"none"` (hide all),
#' `"keep"` (preserve panel legends), `"all"` (retain each panel legend), or
#' `"last"` (retain the last panel legend), or an integer vector of final panel
#' positions, including spacers, whose legends are retained.
#' @param legend.position Character or numeric legend position accepted by
#' ggplot2.
#' @param ... Additional theme elements passed to [theme()].
#' @return The figure invisibly when printing; otherwise the output path
#' invisibly.
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg)) + geom_point()
#' y_ggsave(p)
#' @family plot-tools
#' @export
#'

y_ggsave <- function(p, save = NULL, nrow = NULL, width = NULL, height = NULL, spacer = NULL, ylim = NULL, xlim = NULL,
                     x.axis = TRUE, y.axis = TRUE, x.lab = TRUE, y.lab = TRUE, lab.collect = NULL, title.p = NULL, title.hjust = .5,
                     tag.levels = NULL, dpi = 300, show.legend = c("collect", "none", "keep", "all"), legend.position = "right", ...){

  if(inherits(p, "list") == FALSE){
    if(is.null(width)){4 -> width}; if(is.null(height)){3 -> height}
    if(!is.null(title.p)){p + labs(title = title.p) -> p}
    } else{
    rep(FALSE, length(p)) -> is.spacer
    if(!is.null(spacer)){for(i in rev(spacer)){append(p, patchwork::plot_spacer(), after = i - 1) -> p;
      append(is.spacer, TRUE, after = i - 1) -> is.spacer}}

    length(p) -> n; if(is.null(nrow)){ceiling(sqrt(n)) -> nrow}; if(n/nrow < 1){1 -> nrow}; ceiling(n/nrow) -> ncol;
    if(is.null(width)){4*ncol -> width}; if(is.null(height)){3*nrow -> height}

    seq_along(p) -> pos.id; (pos.id - 1)%/%ncol + 1 -> row.id; (pos.id - 1)%%ncol + 1 -> col.id
    which(!is.spacer) -> plot.id
    plot.id[row.id[plot.id] == ave(row.id[plot.id], col.id[plot.id], FUN = max)] -> x.keep
    plot.id[col.id[plot.id] == ave(col.id[plot.id], row.id[plot.id], FUN = min)] -> y.keep
    setdiff(plot.id, x.keep) -> hide.x; setdiff(plot.id, y.keep) -> hide.y

    if(!x.axis){map(p[hide.x], ~.x + no_axis_x) -> p[hide.x]}; if(!x.lab){map(p[hide.x], ~.x + no_axis_x_title) -> p[hide.x]}
    if(!y.axis){map(p[hide.y], ~.x + no_axis_y) -> p[hide.y]}; if(!y.lab){map(p[hide.y], ~.x + no_axis_y_title) -> p[hide.y]}

    if(is.numeric(show.legend)|show.legend[1] %in% c('all', 'last')){
      if(show.legend[1] == 'all'){seq_along(p) -> show.legend} else if(show.legend[1] == 'last'){length(p) -> show.legend}
      if(any(!show.legend %in% seq_along(p))){stop("`show.legend` must use panel positions from 1 to ", length(p), ".", call. = FALSE)}
      setdiff(seq_along(p), show.legend) -> hide; map(p[hide], ~.x + no_legend) -> p[hide]
      map(show.legend, ~p[[.]] + theme(legend.position = legend.position)) -> p[show.legend]}

    if(!is.null(title.p)){min(length(title.p), length(plot.id)) -> k; if(k > 0){
      map(1:k, function(i){p[[plot.id[i]]] + labs(title = title.p[i])}) -> p[plot.id[1:k]]}};
    patchwork::wrap_plots(p, ncol = ncol, axis_titles = lab.collect) -> p }

  p + patchwork::plot_annotation(tag_levels = tag.levels) -> p;
  if(!is.null(xlim)){p & xlim(xlim) -> p}; if(!is.null(ylim)){p & ylim(ylim) -> p};
  if(show.legend[1] == "collect" & length(legend.position) == 1){p + patchwork::plot_layout(guides = "collect") -> p};
  if(show.legend[1] == "collect"){p & theme(legend.position = legend.position) -> p}; if(show.legend[1] == "none"){p & no_legend -> p}
  p & theme(plot.tag = element_text(face = "bold", size = 11), plot.title = element_text(hjust = title.hjust, face = "bold", size = 9), legend.background = element_blank(), ...) -> p
  if(!is.null(save)){dir.create(dirname(paste0(save, ".tiff")), recursive = TRUE, showWarnings = FALSE);
    ggsave(paste0(save, ".tiff"), p, width = width, height = height, dpi = dpi, units = "in")}; print(p)
}
