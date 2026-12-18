
#' Define the first group per center group
#' 
#' Define the first group per center group
#' 
#' This function provides the samples in the first group,
#' given a set of `factor_colnames`.
#' When also providing `centerby_colnames`, it returns the
#' samples in the first group within each centerby group.
#' The purpose is to define values usable for centering
#' with `jamma::centerGeneData` specifically with argument
#' `controlSamples`.
#' 
#' The intent is to use this function in Rmarkdown workflows
#' to create heatmaps that center versus the first group.
#' 
#' @returns `character` samples using `colnames(se)`, or custom
#'    object format as described for argument `return_type`.
#' 
#' @param se `SummarizedExperiment`
#' @param factor_colnames `character` vector with one or more factors
#'    used to group samples.
#'    * When `factor_colnames` is NULL, all samples are considered the
#'    control samples.
#' @param centerby_colnames `character` with optional colnames used
#'    to subdivide the columns in `se`. When `NULL` all samples
#'    are assumed to be in the same grouping.
#' @param return_type `character` string with return format:
#'    * `'samples'`: (default) returns the samples using `colnames(se)`.
#'    * `'groups'`: returns the unique group names.
#'    * `'list'`: returns the full `list`, mainly for internal processing.
#'    It is named by each centerby group, each of which contain
#'    a `factor` vector with the first control group, those values are
#'    named by samples using `colnames(se)`.
#'    Using the names will give the equivalent of `'samples'`.
#'    Using the values will give the equivalent of `'groups'`.
#' @param ... additional arguments are ignored.
#' 
#' @export
first_centerby_group <- function(
   se,
   factor_colnames=NULL,
   centerby_colnames=NULL,
   return_type=c(
      "samples",
      "groups",
      "list"
   ),
   ...
) {
   # validate arguments
   return_type <- match.arg(return_type);
   if (!inherits(se, "SummarizedExperiment")) {
      cli::cli_abort(c(
         "Input {.var se} must be {.cls SummarizedExperiment}"
      ))
   }
   colData_colnames <- colnames(SummarizedExperiment::colData(se));
   if (
      length(centerby_colnames) > 0 &&
      !all(centerby_colnames %in% colData_colnames)
   ) {
      missing_colnames <- setdiff(centerby_colnames, colData_colnames)
      cli::cli_abort(c(
         "Not all {.var centerby_colnames} were found in",
         "{.var colData(se)}: {.val {missing_colnames}}"
      ))
   }
   if (
      length(factor_colnames) > 0 &&
      !all(factor_colnames %in% colData_colnames)
   ) {
      missing_colnames <- setdiff(factor_colnames, colData_colnames)
      cli::cli_abort(c(
         "Not all {.var factor_colnames} were found in",
         "{.var colData(se)}: {.val {missing_colnames}}"
      ))
   }
   if (length(factor_colnames) == 0) {
      return(colnames(se));
   }

   # cbcols <- centerby_patterns[[centerby_tab]];
   cbgroups <- jamba::pasteByRowOrdered(
      SummarizedExperiment::colData(se)[, factor_colnames, drop=FALSE]
   )
   names(cbgroups) <- colnames(se);

   if (length(centerby_colnames) == 0) {
      cbsets <- rep_len("overall", ncol(se))
   } else {
      cbsets <- jamba::pasteByRowOrdered(
         SummarizedExperiment::colData(se)[, centerby_colnames, drop=FALSE]
      )
   }
   use_controlSamples_list <- lapply(split(cbgroups, cbsets), function(i){
      i[as.numeric(factor(i)) == 1]
   })
   if ("samples" %in% return_type) {
      return(
         unlist(lapply(unname(use_controlSamples_list), names))
      )
   } else if ("groups" %in% return_type) {
      return(
         as.character(unlist(lapply(unname(use_controlSamples_list), unique)))
      )
   }
   return(use_controlSamples_list)
}