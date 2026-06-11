here::i_am("4_event_timeline.R")
library(tidyverse)

# make_event_timeline() and format_timeline_markdown() live in 3_AERP_analysis.R.
REPORT_MODE <- TRUE
source(here::here("3_AERP_analysis.R"))

._interactive_timeline <- function() {
    if (._report_mode()) {
        return()
    }
    inp <- here::here("input_data")
    timeline <- make_event_timeline(
        file.path(inp, "timeseries_data.tsv"),
        file.path(inp, "AERP_data.tsv"),
        here::here("output_data/timeseries_analysis/data/summary_by_subject_and_treatment.tsv")
    )
    cat(format_timeline_markdown(timeline), "\n")
    write_tsv(timeline, here::here("output_data", "event_timeline.tsv"))
}

REPORT_MODE <- FALSE
._interactive_timeline()
