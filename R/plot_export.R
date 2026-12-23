# ==============================================================================
# Shared figure style and export
# ==============================================================================
#
# The one place ggsave() is called and the one place the house theme is built.
#
# This is not a `*_plots.R` sibling because it belongs to no module: three plot
# modules (evaluate_generator_plots.R, warm_filtering_plots.R, wavelet_plots.R)
# plus the writer for generator.R consume it, and putting it in any one sibling
# would make the other two depend on an unrelated module's file. Centralizing it
# is also what lets generator.R hold no ggsave() and evaluate_generator.R hold no
# ggplot2 object -- both are computational files that previously did.

# ------------------------------------------------------------------------------
# Theme
# ------------------------------------------------------------------------------

#' weathergenr house theme
#'
#' @description
#' A \code{\link[ggplot2]{theme_light}} wrapper applied to every figure this
#' package draws, so the PNGs a run writes share one look.
#'
#' \code{evaluate_weather_generator()} returns its diagnostic plots as ggplot
#' objects, so this is exported: without it, a caller re-rendering one of those
#' plots cannot reproduce the package's styling.
#'
#' @details
#' \code{base_size} is 12 rather than \code{theme_light()}'s native 11 because 12
#' is what the evaluation pipeline has always produced. The title and subtitle
#' sizes are \code{\link[ggplot2]{rel}} rather than absolute points so they track
#' \code{base_size}; they were previously fixed at 14 and 10 and would have been
#' stranded by any change to it.
#'
#' Legend text is deliberately not set here. Exactly one exported figure has a
#' visible legend, so its styling stays local to that plot rather than becoming a
#' package-wide rule inferred from a single case.
#'
#' @param base_size Numeric. Base font size in points. Default 12.
#' @param base_family Character. Base font family. Default \code{""}, the
#'   device default.
#'
#' @return A ggplot2 theme object.
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point() +
#'   theme_weathergenr()
#'
#' @export
#' @import ggplot2
theme_weathergenr <- function(base_size = 12, base_family = "") {

  if (!is.numeric(base_size) || length(base_size) != 1L || !is.finite(base_size) ||
      base_size <= 0) {
    stop("base_size must be a single positive number.", call. = FALSE)
  }

  theme_light(base_size = base_size, base_family = base_family) +
    theme(
      plot.title    = element_text(size = rel(1.2)),
      plot.subtitle = element_text(size = rel(0.85))
    )
}


# ------------------------------------------------------------------------------
# Figure geometry
# ------------------------------------------------------------------------------

#' Base font size for a figure of a given geometry
#'
#' @description
#' Scales the type size with the linear extent of the figure, so text reads at a
#' similar size once figures are placed at a common width. Used for plots that do
#' not carry a size of their own; the package's diagnostics have a fixed page and
#' fixed type.
#'
#' @param size Numeric vector \code{c(width, height)} in inches.
#'
#' @return Numeric scalar. Base font size in points: 12 for a 2 x 2 grid of square
#'   panels, and 9 to 16 for other shapes.
#'
#' @keywords internal
#' @noRd
.base_size_for <- function(size) {
  extent <- sqrt(max(1e-6, size[[1L]] * size[[2L]]))
  min(max(12 * extent / sqrt(8 * 9.1), 9), 16)
}


#' Infer a plot's panel grid
#'
#' @description
#' Returns the number of panel columns and rows a plot will draw.
#'
#' @details
#' The grid comes from the *built* layout rather than from the facet
#' specification. Reading \code{p$facet$params$ncol} / \code{$nrow} instead is
#' what made \code{facet_grid} figures fall through to a hardcoded 2x2: those
#' fields are populated by \code{facet_wrap} only, so a three-row
#' \code{facet_grid} was being written into a two-row canvas. One
#' \code{ggplot_build()} call resolves \code{facet_wrap} (with or without
#' explicit \code{ncol}/\code{nrow}), \code{facet_grid}, and the unfaceted case
#' alike, and costs nothing next to the render that follows it.
#'
#' @param p A ggplot or patchwork object.
#'
#' @return Named integer vector \code{c(ncol, nrow)}.
#'
#' @keywords internal
#' @noRd
.panel_dims <- function(p) {

  # A patchwork governs its own internal split through plot_layout(), so the
  # outer canvas does not need to know how many plots are inside it. This needs
  # its own branch because a patchwork is also class "ggplot", and because
  # patchwork exposes no stable accessor for its grid: attr(p, "patches") is
  # NULL, p@patches errors, and p[["patches"]] raises "Patchworks can only be
  # indexed with numeric indices". Those call sites pass `size` explicitly.
  if (inherits(p, "patchwork")) return(c(ncol = 1L, nrow = 1L))

  tryCatch({
    lay <- ggplot_build(p)$layout$layout
    c(ncol = max(as.integer(lay$COL)), nrow = max(as.integer(lay$ROW)))
  }, error = function(e) c(ncol = 1L, nrow = 1L))
}


# ------------------------------------------------------------------------------
# Export
# ------------------------------------------------------------------------------

# The single ggsave() call site. size: width and height in inches.
.write_figure <- function(plot, path, size, dpi, device, bg) {
  args <- list(filename = path, plot = plot, width = unname(size[[1L]]),
               height = unname(size[[2L]]), units = "in", dpi = dpi, bg = bg)

  # Only pass `device` when set: ggsave() infers it from the extension
  # otherwise, and an explicit NULL is not the same as omitting it.
  if (!is.null(device)) args$device <- device

  # Bare `ggsave` (via import(ggplot2)), never ggplot2::ggsave. The qualified
  # form bypasses testthat's local_mocked_bindings(.package = "weathergenr").
  do.call(ggsave, args)
}

# Validate the deliberately small, consumer-independent presentation contract.
.validate_plot_style <- function(plot_style) {
  if (is.null(plot_style)) return(invisible(NULL))
  if (is.list(plot_style) && !length(plot_style)) return(invisible(plot_style))
  fields <- c("theme", "colors", "ensemble_palette", "power_palette")
  if (!is.list(plot_style) || is.null(names(plot_style)) ||
      anyNA(names(plot_style)) || anyDuplicated(names(plot_style)) ||
      any(!names(plot_style) %in% fields)) {
    stop("plot_style must be a named list of theme, colors, ensemble_palette or power_palette.",
         call. = FALSE)
  }
  th <- plot_style$theme
  if (!is.null(th) && (!inherits(th, "theme") || isTRUE(attr(th, "complete")))) {
    stop("plot_style$theme must be a partial ggplot2 theme.", call. = FALSE)
  }
  colors <- plot_style$colors
  if (!is.null(colors) && (is.null(names(colors)) || anyNA(names(colors)) ||
      anyDuplicated(names(colors)) ||
      any(!names(colors) %in% c("observed", "simulated", "reference", "baseline", "perturbed")))) {
    stop("plot_style$colors must have unique names drawn from observed, simulated, reference, baseline or perturbed.",
         call. = FALSE)
  }
  for (field in c("colors", "ensemble_palette", "power_palette")) {
    values <- plot_style[[field]]
    if (is.null(values)) next
    if (!is.character(values) || !length(values) || anyNA(values) ||
        any(!nzchar(values))) {
      stop(paste0("plot_style$", field, " must contain color strings."), call. = FALSE)
    }
    tryCatch(grDevices::col2rgb(values), error = function(e) {
      stop(paste0("plot_style$", field, " contains an invalid color."), call. = FALSE)
    })
  }
  invisible(plot_style)
}

.plot_color <- function(plot_style, role, default) {
  if (!role %in% names(plot_style$colors)) return(default)
  unname(plot_style$colors[[role]])
}

# Add partial themes after local layout choices; patchwork's & reaches all panels.
.add_plot_theme <- function(p, th) {
  if (is.null(th)) return(p)
  if (inherits(p, "patchwork")) p & th else p + th
}

.style_plot <- function(p, plot_style) {
  p <- .add_plot_theme(p, plot_style$theme)
  if (!is.null(plot_style$theme)) {
    attr(p, "weathergenr_style_theme") <- plot_style$theme
  }
  if (is.null(attr(p, "weathergenr_text_size"))) {
    attr(p, "weathergenr_text_size") <- p$theme$text$size
  }
  p
}

.scale_plot_text <- function(p, size) {
  custom <- attr(p, "weathergenr_style_theme")
  previous <- attr(p, "weathergenr_text_size")
  # A caller's subsequent text-size edit also wins over automatic scaling.
  automatic <- is.null(p$theme$text$size) ||
    (!is.null(previous) && identical(p$theme$text$size, previous))
  if (automatic && is.null(custom$text$size)) {
    p <- p + theme(text = element_text(size = .base_size_for(size)))
  }
  attr(p, "weathergenr_text_size") <- p$theme$text$size
  p
}

#' Export a weather diagnostic figure
#'
#' Saves a returned ggplot or patchwork using the package's automatic geometry,
#' or explicit dimensions in millimetres. No scientific data are recomputed.
#'
#' @param plot A ggplot or patchwork object.
#' @param filename Output path, including extension. Its parent must exist.
#' @param width,height Positive dimensions in millimetres. Either may be omitted
#'   to use that dimension from automatic geometry: the page size of a package
#'   diagnostic, or square panels for other plots. Without the caption: see
#'   `caption`.
#' @param dpi Positive raster resolution. Default 300.
#' @param device Graphics device function or name; NULL infers from extension.
#' @param bg Background color. Default white; use "transparent" for transparency.
#' @param caption Whether to draw the figure's caption below it. The page grows by
#'   the height of the text and the panels keep their size. Default FALSE; see
#'   [figure_captions()] for the text itself.
#'
#' @section Plot styles:
#' Plotting entry points accept \code{plot_style = NULL} or a named list with:
#' \describe{
#'   \item{theme}{A partial \code{ggplot2::theme()}. Applied after local settings,
#'     so unspecified layout choices survive. Explicit font sizes win over
#'     automatic export scaling. A blank \code{plot.title} hides the title of the
#'     figure, not the headings of its panels. No global theme or options are changed.}
#'   \item{colors}{A named character vector, with any of \code{observed},
#'     \code{simulated}, \code{reference}, \code{baseline}, or \code{perturbed}. Observed covers measured series
#'     and the agreement and zero lines of comparisons; simulated covers points,
#'     ensemble summaries, monochrome members and ribbons; reference covers
#'     significance thresholds and the limit of reliable wavelet periods. Baseline and perturbed apply to the paired
#'     climate perturbation plots. Omitted roles retain each plot's original
#'     colors, which can differ between figures.}
#'   \item{ensemble_palette}{Color vector for the realizations in
#'     `warm_annual_precip`, interpolated when there are more realizations than
#'     colors, or for the scenarios in [plot_perturbation_ensemble()]. Omitted roles use each plot's default colors.}
#'   \item{power_palette}{Color vector interpolated across log2 wavelet power.
#'     Omitted: the viridis C scale.}
#' }
#' These are presentation settings only. YAML parsing and any consumer-specific
#' translation belong to the caller. Unknown fields and color roles are errors.
#'
#' @section Saved diagnostics:
#' [generate_weather()], [evaluate_weather_generator()] and
#' [run_weather_generator()] save their diagnostics at fixed page sizes with 7 pt
#' labels: 180 mm wide or less. A page grows with its number of panels, so that
#' panels and text keep the same proportion. Figures of one type share
#' their panel proportions, and all figures share their line widths and point sizes.
#' The figures are the returned plots. Their captions are written to
#' `figure_captions.md` in the same folder, and also below each figure with
#' `plot_caption = TRUE`.
#'
#' @return The exported plot, invisibly, with effective export typography.
#' @examples
#' p <- plot_wavelet_global_spectrum(1:4, rep(2, 4), c(1, 3, 2, 1))
#' export_weather_plot(p, tempfile(fileext = ".png"), width = 160, height = 100)
#' @export
export_weather_plot <- function(plot, filename, width = NULL, height = NULL,
                                dpi = 300, device = NULL, bg = "white",
                                caption = FALSE) {
  if (!inherits(plot, "ggplot")) {
    stop("plot must be a ggplot or patchwork object.", call. = FALSE)
  }
  for (value in list(width, height, dpi)) {
    if (!is.null(value) && (!is.numeric(value) || length(value) != 1L ||
        !is.finite(value) || value <= 0)) {
      stop("width, height and dpi must be single positive numbers.", call. = FALSE)
    }
  }
  if (is.null(dpi)) stop("dpi must be a single positive number.", call. = FALSE)
  if (!is.logical(caption) || length(caption) != 1L || is.na(caption)) {
    stop("caption must be TRUE or FALSE.", call. = FALSE)
  }
  text <- attr(plot, "weathergenr_caption")
  if (caption && is.null(text)) warning("This plot has no caption.", call. = FALSE)
  geometry <- attr(plot, "weathergenr_geometry")
  size <- geometry$size
  if (is.null(size)) {
    # Square 4 in panels. ggsave() stops above 50 in, so cap well below it.
    dims <- .panel_dims(plot)
    size <- pmin(c(4 * dims[["ncol"]], 4 * dims[["nrow"]] + 0.5), 30)
  }
  if (!is.null(width)) size[[1L]] <- width / 25.4
  if (!is.null(height)) size[[2L]] <- height / 25.4
  if (!isTRUE(geometry$fixed_text) &&
      (!is.null(attr(plot, "weathergenr_text_size")) || is.null(plot$theme$text$size))) {
    plot <- .scale_plot_text(plot, size)
  }
  drawn <- plot
  if (caption && !is.null(text)) {
    # Wrap the text to the page it is drawn on.
    attr(drawn, "weathergenr_geometry")$size <- size
    pdf <- if (is.function(device)) identical(device, grDevices::pdf) else {
      type <- if (is.null(device)) tools::file_ext(filename) else device
      tolower(type) %in% c("pdf", "eps", "ps")
    }
    drawn <- .annotate_figure(drawn, caption = text, pdf = pdf)
    size <- attr(drawn, "weathergenr_geometry")$size
  }
  .write_figure(drawn, filename, size, dpi, device, bg)
  invisible(plot)
}
