here::i_am("3_AERP_analysis.R")
library(tidyverse)

source(here::here("1_sanitize_data.R"))

._interactive_testing <- function() {
    # don't run interactive testing when building the HTML report
    if (._report_mode()) {
        return
    }

    timeseries_data_ <- read_data(here::here("input_data/timeseries_data.tsv"))
    timeseries_data_wide_ <- sanitize_data(timeseries_data_)
    # timeseries_data_wide_

    aerp_data_ <- read_data(here::here("input_data/AERP_data.tsv"))
    aerp_data_ %>% full_join()
}

._interactive_testing()
