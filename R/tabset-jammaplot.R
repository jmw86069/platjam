
# JammaplotTabset

#' Markdown tabset iterator for JammaPlot MA-plots
#' 
#' Markdown tabset iterator for JammaPlot MA-plots, currently
#' work-in-progress, not ready for production use.
#' 
#' This function provides a convenient way to apply markdown
#' tabset logic via `rmd_tab_iterator()` using a series of
#' options relevant to MA-plots.
#' 
#' It is intended to compare normalized data to raw data, or to
#' compare "all genes" to "detected genes" after some filtering.
#' 
#' It may also be useful to compare signal MA-plot versus
#' rank-difference MA-plot, for data with non-linear response.
#' Note that rank-MA-plots should not use multiple `use_assay_names`
#' when the methods do not alter the rank-order of values in
#' the data. Most methods do not change the rank-order, however
#' methods such as batch adjustment or covariate adjustment
#' do change the rank order.
#' 
#' @family Markdown Tabsets
#' 
#' @returns `list` of return values from `jamma::jammaplot()`.
#' 
#' @param se `SummarizedExperiment` data
#' @param use_assay_names `character` or NULL uses all assay names
#'    in reverse order, so the most recent addition is shown first.
#' @param use_centerby_list `list` of `colnames()` in `colData(se)`,
#'    using NULL to indicate no centering groups.
#'    * Common default is `list('by All'=NULL, 'by Group'='Group')`.
#' @param use_controls_list `list` of values in `colnames(se)` to
#'    use as controls during centering. Default NULL uses all
#'    columns within each centering group.
#'    * Common default is to use samples with 'control' in the name:
#'    `vigrep("control", colnames(se))`.
#'    * In future, options such as 'Non-outlier' may be used to use
#'    samples not determined to be outliers, which in itself requires
#'    a two-pass review.
#' @param use_ranked `character` vector with valid options:
#'    * 'no': no ranked values, standard MA-plot
#'    * 'yes': use ranked values, rank-difference MA-plot
#' @param use_genes_list `list` of `character` vectors, whose values
#'    are in `rownames(se)`. Default NULL uses all rows.
#'    * Common default: `list(Detected=detected_genes, All=rownames(se))`.
#' @param highlight_list `list` of `character` values in `rownames(se)`
#'    to define points to be highlighted, drawn as real points on top
#'    of the density scatterplot.
#'    * Default NULL does not highlight points.
#'    * A `list` named by `colnames(se)` will highlight points in each panel.
#'    * Otherwise, a `list` defines groups of points to highlight in each
#'    panel, see `jammaplot()` and `ggjammaplot()`. It is intended to
#'    highlight control genes, for example:
#'    positive and negative controls in a NanoString codeset;
#'    housekeeper genes used for normalization.
#' @param label_list `list` named by `colnames(se)` or a single `character`
#'    vector to apply to all samples, to indicate genes to label.
#'    Use an `integer` value to label up to `n` genes in each panel based
#'    upon 'outlier' style logic.
#' @param plot_style `character` string with style of plot:
#'    * 'gg': Default uses `ggplot2` output of `jamma::ggjammaplot()`
#'    * 'base': Default uses base R output of `jamma::jammaplot()`.
#'    Note it cannot label points.
#' @param heading_level `integer` with initial heading level, default
#'    `1` starts with markdown Heading 1. When `1` it will always
#'    define a `render_title` to ensure the tabset has a proper
#'    reference point.
#' @param render_title `character` string as the overall title, or use
#'    NULL for no title. When `heading_level=1` it will always define
#'    a `character` value, to ensure there is one parent heading.
#'    * Otherwise, when `NULL` it assumes the document already has the
#'    appropriate title, for 'RMarkdown' it assumes '{.tabset}' has
#'    already been placed into the document.
#' @param ... additional arguments are passed to corresponding `jamma`
#'    function.
#' 
#' @export
JammaplotTabset <- function(
   se,
   use_assay_names = NULL,
   use_centerby_list = NULL,
   use_controls_list = NULL,
   use_ranked = c("no", "yes"),
   use_genes_list = NULL,
   highlight_list = NULL,
   label_list = NULL,
   plot_style = c("gg", "base"),
   heading_level = 1,
   render_title = "MA-plots",
   ...
) {
   # Logic:
   # - iterate assay_names (normalized, raw - in reverse)
   # - iterate centerby_list for centering (global, by group)
   # - iterate use_ranked (no, yes)
   # - iterate genes (detected, all)
   # Additional:
   # - apply point highlights
   # - apply point labels
   # Output:
   # - plot_style: ggplot2 by default
   # - return jammaplot() output

   # Other ideas:
   # - consider how to use spliced and unspliced gene from RNA-seq
   # - consider how to define control genes from NanoString

   # - make sure rmd_tab_iterator()
}