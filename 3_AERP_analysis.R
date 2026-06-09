here::i_am("3_AERP_analysis.R")
library(tidyverse)

source(here::here("1_sanitize_data.R"))

`convert_m/d/yyyy_to_d/m/yyyy` <- function(x) {
    format(as.Date(x, format = "%m/%d/%Y"), "%-d/%-m/%Y")
}

._interactive_testing <- function() {
    # don't run interactive testing when building the HTML report
    if (._report_mode()) {
        return
    }

    timeseries_data_ <- read_data(here::here("input_data/timeseries_data.tsv"))
    timeseries_data_wide_ <- sanitize_data(timeseries_data_)
    # timeseries_data_wide_ %>% print()

    aerp_data_ <- read_data(here::here("input_data/AERP_data.tsv")) %>%
        rename(subject = Paard, meting = Dag) %>%
        mutate(Datum = `convert_m/d/yyyy_to_d/m/yyyy`(Datum))
    # aerp_data_ %>% print()

    joined_ <- full_join(aerp_data_, timeseries_data_wide_, by = c("subject", "Datum", "meting", "Lead", "AERP meting S1S1 (ms)"))

    differs <- which(!mapply(identical, joined_$`AERP meting S1S2 (ms).x`, joined_$`AERP meting S1S2 (ms).y`))
    stopifnot(length(differs) == 0)

    cleaned_ <- joined_ %>% select(
        subject,
        date = Datum, peroid = Periode, measurement = meting, lead = Lead,
        AERP_s1s1 = `AERP meting S1S1 (ms)`,
        AERP_s1s2 = `AERP meting S1S2 (ms).x`,
        AERP_resp = `longest interval without capture`,
        conversion = `Conversie.x`
    )
    cleaned_ %>% filter(subject %>% stringr::str_detect("^Periode*"))
}

._interactive_testing()
