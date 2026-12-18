
#' Define heatmap gaps using factor column levels
#' 
#' @returns `numeric` vector equal to one less than the number
#'    of unique groups defined by `factor_colnames`, suitable
#'    to use with `jamses::heatmap_se()` when also using
#'    `column_split=factor_colnames`.
#' 
#' @param se `SummarizedExperiment`
#' @param factor_colnames `character` vector with one or more factors
#'    used to group samples, and used as `column_split`.
#' @param gap_steps `numeric` vector, extended to `length(factor_colnames)`
#'    and used to apply a gap width to each factor in order.
#' @param ... additional arguments are ignored.
#' 
#' @export
gaps_by_factor_colnames <- function(
   se,
   factor_colnames,
   gap_steps=c(1),
   ...
) {
   # validate input
   if (!inherits(se, "SummarizedExperiment")) {
      cli::cli_abort(c(
         "Input {.var se} must be {.cls SummarizedExperiment}"
      ))
   }
   if (length(factor_colnames) == 0) {
      return(NULL);
   }
   colData_colnames <- colnames(SummarizedExperiment::colData(se));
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
   if (length(factor_colnames) > length(gap_steps)) {
      addn <- length(factor_colnames) - length(gap_steps);
      gap_steps <- c(
         gap_steps,
         rep_len(tail(gap_steps, 1), addn)
      )
   } else {
      gap_steps <- head(gap_steps, length(factor_colnames))
   }
   factordf <- unique(data.frame(
      check.names=FALSE,
      SummarizedExperiment::colData(se)[, factor_colnames, drop=FALSE]
   ));
   if (ncol(factordf) == 1) {
      use_gaps <- rep_len(gap_steps, nrow(factordf) - 1)
   } else {
      use_gaps <- rowSums(sapply(seq_len(ncol(factordf)), function(i) {
         (head(factordf[[i]], -1) != tail(factordf[[i]], -1)) * gap_steps[i]
      }))
   }
   return(use_gaps)
}