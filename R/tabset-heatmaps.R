# tabset-heatmaps.R

# Ideas for HeatmapTabset:
# - use 'test' logic to allow hiding some?
#    - what criteria?
# - display expression/correlation
#    - correlation disabled when sestats is defined
#    - expression_padding: 1cm default
#    - correlation_padding: c(4, 1, 1, 1) cm default?
# - params
#    - color_max
#    - rowData_colnames
#    - top_colnames
#    - column_split
#    - apply_hm_column_title
#    - data_type
#    - column_cex, row_cex
#    - cluster_columns, cluster_rows
#    - useMedian
#    - sample_color_list
#    - adjust_annotation_extension=TRUE
#    - others passed via '...'
# - optional max_rows to include
# - iterate assay_names
# - rows list
#    - all rows
#    - detected rows
#    - mgm thresholds
#    - stat hits (sestats)
# - sestats
#    - iterate contrast subsets?
# - iterate row_subcluster
#    - toggle TRUE/FALSE whether to expand row_split
# - row_split options
#    - integer number
#    - by sestats subgroups?
#    - by character vector of rowData colnames
# - iterate centerby_colnames to use
#    - vs All Samples
#    - per group (or via factor_colnames)
# - iterate controlSamples to use
#    - Global
#    - "First Group" by default
#    - specific to each centerby_colnames?
#    - apply control_label
#
# - other notes
#    - make column group labels work consistently:
#       apply_hm_column_title
#       column_split
#       heatmap_column_group_labels()
#       hm_title_buffer
#       y_offset_lines
#       font_cex
#    - assign column_gaps using gaps_by_factor_colnames()
#    - add asterisk to control samples when partial
#    - consider control mean as rowData_colnames?
#    - assign hm_drawn to a list for reference
