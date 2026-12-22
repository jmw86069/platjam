
#' Make nested tab list for tab iterator
#' 
#' Make nested tab list for tab iterator, used for Rmarkdown
#' or Quarto output.
#' 
#' @family jam markdown functions
#' 
#' @param tab_list `list` as provided to `rmd_tab_iterator()`
#' @param base_fn `function` as provided to `rmd_tab_iterator()`.
#'    * When this function has argument `test`, it will test visibility
#'    and prune any branches which are entirely FALSE.
#'    * Otherwise, this function assumes all tabs are visible.
#' 
#' @returns `list` with nested tabs, using the following format:
#'    * The first `names()` is the name of the variable, and it
#'    contains a `list` whose `names()` are the variable values.
#'    * Any subsequent level in the `list` contains the
#'    variable name, then the next level `names()` contain the value,
#'    and so on.
#' 
#' @examples
#' tab_list <- list(
#'    assay_name=c(
#'       "counts",
#'       "jammanorm_counts",
#'       "quantile_counts"),
#'    formatting=c(
#'       "tab-delimited",
#'       "RData"),
#'    centerby_name=c(
#'       "global",
#'       "first"))
#' base_fn <- function(..., test=FALSE){
#'    if (isTRUE(test)) {
#'       if ("counts" %in% assay_name && "RData" %in% formatting) {
#'          return(FALSE)
#'       }
#'       return(TRUE)
#'    }
#'    plot(x=c(0, 3), y=c(0, 3), asp=1, pch=".")
#'    text(x=c(1, 1.5, 2), y=c(1, 1.5, 2),
#'       c(paste0("assay_name:\n", assay_name),
#'       paste0("formatting:\n", formatting),
#'       paste0("centerby_name:\n", centerby_name)))
#' }
#' nested_tab_list <- make_nested_tab_list(tab_list, base_fn)
#' str(nested_tab_list)
#' 
#' @export
make_nested_tab_list <- function
(
   tab_list,
   base_fn
) {
   #
   baseenv <- new.env();
   # create copy of the function to isolate its environment
   cp_base_fn <- base_fn;
   environment(cp_base_fn) <- baseenv;

   # nested function to define nested visibility
   make_tabviz_list <- function(tab_list)
   {
      tabname1 <- names(tab_list)[1];
      new_tab_list <- tail(tab_list, -1);
      outlist <- lapply(jamba::nameVector(tab_list[[1]]), function(iname){
         assign(tabname1, iname, envir=baseenv);
         if (length(new_tab_list) > 0) {
            outlist1 <- make_tabviz_list(new_tab_list);
            # names(outlist1) <- iname;
            outlist1;
         } else {
            if (
               "test" %in% names(formals(cp_base_fn)) &&
               isFALSE(cp_base_fn(test=TRUE))
            ) {
               return(NULL)
            }
            return(TRUE)
         }
      })
      outlist_noNULL <- jamba::rmNULL(outlist);
      if (length(outlist_noNULL) == 0) {
         return(NULL)
      }
      outlist_out <- list(outlist_noNULL);
      names(outlist_out) <- tabname1;
      return(outlist_out)
   }
   make_tabviz_list(tab_list)
}
