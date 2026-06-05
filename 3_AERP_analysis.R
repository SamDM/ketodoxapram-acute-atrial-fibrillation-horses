here::i_am("3_AERP_analysis.R")
library(tidyverse)

source(here::here("1_sanitize_data.R"))

`convert_m/d/yyyy_to_d/m/yyy` <- function(x) {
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
        rename(subject = Paard) %>%
        mutate(Datum = `convert_m/d/yyyy_to_d/m/yyy`(Datum))
    # aerp_data_ %>% print()

    joined_ <- full_join(aerp_data_, timeseries_data_wide_, by = c("subject", "Datum", "Lead", "AERP meting S1S1 (ms)"))
    # Problem discovered: combination of "Datum", "Lead" and "AERP S1S1" is not unique.
    # Also, column "Dag" sometimes increases, while "Datum" stays the same.

    differs <- which(!mapply(identical, joined_$`AERP meting S1S2 (ms).x`, joined_$`AERP meting S1S2 (ms).y`))
    joined_sel_ <- select(joined_, subject, Datum, Lead, `AERP meting S1S1 (ms)`, `AERP meting S1S2 (ms).x`, `AERP meting S1S2 (ms).y`)
    options(dplyr.width = 10000)
    joined_sel_ %>% slice(differs)
    
    aerp_data_ %>% select(subject, Datum, Lead, `AERP meting S1S1 (ms)`) %>% slice(139)
    timeseries_data_wide_ %>% select(subject, Datum, Lead, `AERP meting S1S1 (ms)`) %>% slice(418)

    # mapply(identical())
    # which joined_$`AERP meting S1S2 (ms).x` == joined_$`AERP meting S1S2 (ms).y`

    # joined_
    # colnames(joined_)

    # foo <- timeseries_data_wide_ %>% select(subject, Datum, Lead, `AERP meting S1S1 (ms)`) %>% distinct %>% filter(!is.na(Lead)) %>% arrange
    # bar <- aerp_data_ %>% select(subject, Datum, Lead, `AERP meting S1S1 (ms)`) %>% distinct %>% filter(!is.na(Lead)) %>% arrange

    # foo$subject == bar$subject
    # foo$Datum == bar$Datum

    # foo
    # bar
    # foo == bar
}

._interactive_testing()
