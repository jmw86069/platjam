
#' RMarkdown tab iterator
#'
#' RMarkdown tab iterator
#'
#' This function is intended to help automate the process of generating
#' tabs in RMarkdown output, particularly when there may be multiple
#' layers of tabs. The driving example plots a figure at the lowest level
#' of tabs, using the options defined by the tabs collectively.
#'
#' While tabs can be created using `for` loops or `lapply()` methods,
#' the RMarkdown code quickly becomes complicated and difficult to maintain.
#'
#' Each layer of tabs is iterated, and a preparatory function can be called,
#' for example to update data to be used downstream.
#' Any layer is free to create a figure, table, or text output, however
#' it is usually recommended to create output at the lowest layer.
#'
#' Output can be defined in the final `fn_list` layer, however it is cleaner
#' to use the argument `base_fn` to generate final output such as figure
#' or table. The functions in `fn_list` should be limited to those required
#' for updates during the process.
#'
#' ## Helpful Tips
#'
#' * To store data objects generated within each call to `base_fn()`:
#'
#'    * First define an output object as `list()` upfront.
#'    For example, this call beforehand: `output_heatmap_list <- list()`
#'    * Then inside `base_fn` assign data to that object using variables
#'    in `tab_list`, using `<<-` parent environment assignment.
#'    For example:
#'    `output_heatmap_list[[tab_name1]][[tab_name2]] <<- hm_drawn`
#'    * Of course, multiple types of data can be stored by using different
#'    `list` objects.
#'
#' * It may be helpful to catch errors, then display the error message
#' for debugging. (Error handling is being implemented but may still be
#' helpful in context of `base_fn` to indicate the specific step.)
#'
#'    * For example:
#'    ```R
#'    tryCatch(
#'       {
#'          x
#'       },
#'       error=function(e){
#'          jamba::printDebugHtml("Error during x:");
#'          jamba::printDebugHtml(e);
#'       })
#'    ```
#'    * The function `jamba::printDebugHtml()` will output HTML formatted
#'    text suitable for use in RMarkdown being rendered into HTML.
#'    An alternative is to use `print()` or `jamba::printDebug()`,
#'    however the output may not render legibly in HTML format (but in
#'    that case the text will still be readable in the HTML source).
#'
#' ## TODO
#'
#' * Implement tab visibility within `fn_list` so that tabs can be
#' hidden at the corresponding level of particular tab values.
#' In this case it should also hide all child tabs.
#'
#'    * Consider a situation with three layers of tabs, a particular
#'    value in the second layer may be hidden, in which case all values
#'    in the third layer will also be hidden.
#'
#' @returns `NULL` invisibly, this function is called for the by-product
#'    of printing RMarkdown-compatible output.
#'
#' @family jam markdown functions
#'
#' @param tab_list `list` of `character` or `list` objects.
#'   * each `list` entry represents a layer of tabs
#'   * `names(tab_list)` defines the variable name to which each element
#'   in the `list` is assigned.
#'   For example `tab_list=list(use_gene=c("ACTB", "GAPDH")` will create
#'   a layer of tabs, with tabs `"ACTB"`, and `"GAPDH"`. For the `"ACTB"`
#'   tab it will assign `use_gene <- "ACTB"` for use in the tab.
#'   * the names of the `list` should match `names(prep_list)`
#'   * each `character` vector contains the tabs to display
#' @param nested_tab_list `list` as output from `make_nested_tab_list()`,
#'    or in the same format.
#'    * The `names()` should contain one value, used as a variable name.
#'    * It should be a `list` whose `names()` are values to assign to
#'    the variable.
#'    * It should be a `list` with one name, the name of another variable.
#'    * That should be a `list` with values to assign to that variable.
#'    * And so on. See `make_nested_tab_list()` for an example.
#' @param fn_list `list` of `functions` to apply to corresponding
#'    layers of tabs.
#'    * `names(prep_list)` must match `names(tab_list)`, and provides
#'    the function to be applied at the specified layer of tabs.
#'    This function should create the tab content, and should not print
#'    the tab header itself.
#' @param base_fn `function` called at the bottom layer of tabs.
#'    * Note that this function is typically the only function recommended,
#'    and will be called for each combination of values in `tab_list`.
#'    * If `fn_list` is also defined, then the corresponding function is
#'    called first, then `base_fn` is called if defined.
#'    * `base_fn` is typically defined with format `base_fn <- function(...){}`
#'    * `base_fn` can contain argument `test` for example in this format
#'    `base_fn <- function(..., test=FALSE){}`.
#'    * When argument `test` is defined in `base_fn` then for each tab,
#'    a call is made to `base_fn(..., test=TRUE)` which should return
#'    `logical` indicating whether to print the corresponding tab.
#'    Only when it returns `TRUE` will the tab be displayed, otherwise the
#'    tab is skipped.
#' @param tab_labels `list` whose names match `names(tab_list)` with
#'    `character` vectors with labels to use. These `character` vectors
#'    should also be named consistent with names in `tab_list`,
#'    see examples.
#' @param heading_level `numeric` heading level to use, where
#'    `heading_level=2` will use the markdown heading `"##"`, and
#'    tabs beneath this depth will use `"###"` and so no.
#' @param display_tabs `logical` default TRUE, whether to print tabs
#'    at all. Use FALSE as a convenient way to call the `base_fn` for
#'    all conditions and not print any markdown tabs, for example if
#'    the processing does not produce any output.
#'    It may be useful to refactor `base_fn` to do less work, by preparing
#'    data in early steps, then create plots in subsequent steps.
#'    That process may be useful because Rmarkdown cache can be used
#'    for the preparation step, allowing iterative updates to the steps
#'    which create plots without invalidating the cache used for preparation.
#' @param verbose `logical` indicating whether to print verbose output.
#'    Note that output will honor `htmlOut` which encodes output in
#'    HTML format.
#' @param quiet `logical`, default FALSE, whether to silent all messages.
#'    The default is to show messages only when relevant, because they
#'    are helpful to confirm the correct behavior of the function.
#'    and verbose output. When `quiet=TRUE` it also sets `verbose=FALSE`,
#'    and silences error messages.
#' @param htmlOut `logical` passed to `jamba::printDebug()` when `verbose=TRUE`
#' @param envir `environment` used for internal iterative calls, used
#'    to pass each layer of tab value when iterating the different values
#'    in `tab_list`.
#' @param ... additional arguments are ignored but passed to iterative
#'    calls to this function.
#'
#' @examples
#' # start with example base_fn
#' base_fn <- function(...){
#'    if (isTRUE(test)) {
#'       return(TRUE)
#'    }
#'    plot(x=c(0, 3), y=c(0, 3), asp=1, pch=".")
#'    text(x=c(1, 1.5, 2), y=c(1, 1.5, 2),
#'       c(paste0("assay_name:\n", assay_name),
#'       paste0("formatting:\n", formatting),
#'       paste0("centerby_name:\n", centerby_name)))
#' }
#' # create tab_list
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
#' # assign optional tab_labels
#' tab_labels <- list(
#'    assay_name=c(
#'       counts="raw counts",
#'       jammanorm_raw="log-ratio normalized",
#'       quantile_raw="quantile normalized"),
#'    centerby_name=c(
#'       global="Global-centered",
#'       `first`="vs first group")
#'    )
#' rmd_tab_iterator(
#'    tab_list=tab_list,
#'    base_fn=base_fn,
#'    tab_labels=tab_labels)
#' 
#' # example using argument test
#' test_base_fn <- function(..., test=FALSE){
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
#' rmd_tab_iterator(
#'    tab_list=tab_list,
#'    base_fn=test_base_fn,
#'    tab_labels=tab_labels)
#' 
#' @export
rmd_tab_iterator <- function(
   tab_list=NULL,
   nested_tab_list=NULL,
   fn_list=NULL,
   base_fn=NULL,
   tab_labels=NULL,
   heading_level=2,
   display_tabs=TRUE,
   verbose=FALSE,
   quiet=FALSE,
   htmlOut=TRUE,
   envir=NULL,
   ...
) {
   #
   if (TRUE %in% quiet) {
      verbose <- FALSE;
   }

   # create a specific environment to hold iterated variables
   if (!inherits(envir, "environment")) {
      if (verbose) {
         jamba::printDebug("rmd_tab_iterator(): ",
            "created new environment ", "envir")
      }
      envir <- new.env();
   }
   # attach(envir)
   # suppressWarnings(attach(envir))

   if (length(nested_tab_list) == 0) {
      nested_tab_list <- make_nested_tab_list(tab_list, base_fn);
   }
   ## New logic
   tab_name <- names(nested_tab_list)[1];
   tab_values <- names(nested_tab_list[[tab_name]]);
   ## Old logic
   # tab_values <- tab_list[[1]];
   # tab_name <- head(names(tab_list), 1);
   tab_label_set <- NULL;
   if (tab_name %in% names(tab_labels)) {
      tab_label_set <- tab_labels[[tab_name]];
   }

   heading_string <- paste0(rep("#", heading_level), collapse="");
   for (tab_value in tab_values) {
      if (tab_value %in% names(tab_label_set)) {
         tab_label <- jamba::cPaste(sep=" ", tab_label_set[[tab_value]]);
      } else {
         tab_label <- jamba::cPaste(sep=" ", tab_value);
      }
      tab_suffix <- "{.tabset}";
      # 23apr2026: terminal tabs are no longer tabset-free,
      # to enable people adding their own sub-tabs if needed.
      # if (length(tab_list) == 1) {
      #    tab_suffix <- "";
      # }
      # print the tab header
      # TODO: suppress the header when no content is present,
      # which probably requires assembling each sub-component to determine
      # whether there is any output... Not going to happen for now.
      # check for argument 'test' in base_fn()
      # display_tab <- TRUE;
      # display_tab_header <- TRUE;
      # test_tab_visibility <- FALSE;
      ## 22dec2026: no longer need to test for nested_tab_list
      # if (
      #    inherits(base_fn, "function") &&
      #    "test" %in% names(formals(base_fn))
      # ) {
      #    display_tab <- FALSE;
      #    # display_tab_header <- FALSE;
      #    test_tab_visibility <- TRUE;
      # }

      # assign value to the environment
      assign(x=tab_name,
         value=tab_value,
         envir=envir)

      if (verbose) {
         jamba::printDebug("rmd_tab_iterator(): ",
            tab_name, " <- ",
            c("c(",
               jamba::cPaste(paste0("'", tab_value, "'"), sep=", "),
               ")"),
            sep="")
         # "tab_name: ", tab_name,
         # ", tab_value: ", tab_value);
      }

      # perform tab function
      if (tab_name %in% names(fn_list)) {
         tab_fn <- fn_list[[tab_name]];
         environment(tab_fn) <- envir;
         # call this function
         if (verbose) {
            jamba::printDebug("rmd_tab_iterator(): ",
               "calling the tab function");
         }
         # tryCatch()
         tryCatch({
            tab_fn(...)
         }, error=function(e){
            if (!TRUE %in% quiet) {
               jamba::printDebug("rmd_tab_iterator(): ",
                  c("Error during: ", "tab_fn(...)",
                     ". The error message is shown below:"),
                  sep="");
               jamba::printDebug(e);
            }
         })
      }

      ## define the next iterator
      ## Old logic
      # new_tab_list <- tail(tab_list, -1);
      ## New logic
      new_tab_list <- nested_tab_list[[tab_name]][[tab_value]];
      if (length(new_tab_list) > 0 && is.list(new_tab_list)) {
         # there are more layers of tabs to render also
         # render this tab layer
         if (isTRUE(display_tabs)) {
            cat(paste0("\n\n",
               heading_string, " ",
               tab_label, " ",
               tab_suffix,
               "\n\n"))
         }

         # new_fn_list <- fn_list[!names(fn_list) %in% tab_name]
         # new_tab_labels <- tab_labels[!names(tab_labels) %in% tab_name]
         new_heading_level <- heading_level + 1;
         # define function so it inherits this enclosing environment
         next_iterator <- function(
            # tab_list=new_tab_list,
            tab_list1=NULL,
            nested_tab_list1=new_tab_list,
            base_fn1=base_fn,
            fn_list1=fn_list,
            tab_labels1=tab_labels,
            # fn_list=new_fn_list,
            # tab_labels=new_tab_labels,
            heading_level1=new_heading_level,
            htmlOut1=htmlOut,
            verbose1=verbose,
            quiet1=quiet,
            ...
         ) {
            rmd_tab_iterator(
               tab_list=tab_list1,
               nested_tab_list=nested_tab_list1,
               fn_list=fn_list1,
               base_fn=base_fn1,
               tab_levels=tab_levels1,
               heading_level=heading_level1,
               htmlOut=htmlOut1,
               verbose=verbose1,
               quiet=quiet1,
               envir=envir,
               ...
            )
         }
         if (verbose) {
            jamba::printDebug("rmd_tab_iterator(): ",
               "calling the next layer of tabs");
         }
         next_iterator(...)
      } else if (inherits(base_fn, "function")) {
         # this is the final layer of tabs

         # in order to test visibility we must set the environment
         environment(base_fn) <- envir;

         ## Skip test for visibility
         # so we test visibility here
         # if (TRUE %in% test_tab_visibility) {
         #    # call base_fn(test=TRUE)
         #    if (verbose) {
         #       jamba::printDebug("rmd_tab_iterator(): ",
         #          "calling ", "base_fn(..., test=TRUE)");
         #    }
         #    # tryCatch()
         #    display_tab <- tryCatch({
         #       base_fn(..., test=TRUE)
         #    }, error=function(e){
         #       if (!TRUE %in% quiet) {
         #          jamba::printDebug("rmd_tab_iterator(): ",
         #             c("Error during: ", "base_fn()",
         #                ". The error message is shown below:"),
         #             sep="");
         #          jamba::printDebug(e);
         #       }
         #       return(FALSE);
         #    })
         #    # empty return value is assumed to be FALSE
         #    if (length(display_tab) == 0) {
         #       display_tab <- FALSE
         #    }
         #    if (verbose) {
         #       jamba::printDebug("rmd_tab_iterator(): ",
         #          "display_tab: ", display_tab);
         #    }
         #    if (TRUE %in% display_tab && TRUE %in% display_tabs) {
         #       cat(paste0("\n\n",
         #          heading_string, " ",
         #          tab_label, " ",
         #          tab_suffix,
         #          "\n\n"))
         #    }
         # } else {
            # if we are testing visibility, then display the tab
         # }
         if (isTRUE(display_tabs)) {
            cat(paste0("\n\n",
               heading_string, " ",
               tab_label, " ",
               tab_suffix,
               "\n\n"));
         }
         # display_tab <- TRUE;

         if (verbose) {
            jamba::printDebug("rmd_tab_iterator(): ",
               "calling ", "base_fn(...)");
         }
         # tryCatch()
         tryCatch({
            base_fn(..., test=FALSE)
         }, error=function(e){
            if (!TRUE %in% quiet) {
               jamba::printDebug("rmd_tab_iterator(): ",
                  c("Error during: ", "base_fn()",
                  ". The error message is shown below:"),
                  sep="");
               jamba::printDebug(e);
            }
         })
         # if present, call the final function
         # call this function
         # if (isTRUE(display_tab)) {
         # } else {
         #    if (verbose) {
         #       jamba::printDebug("rmd_tab_iterator(): ",
         #          "(a tab was skipped)");
         #    }
         # }
      }
   }
   return(invisible(NULL))
}
