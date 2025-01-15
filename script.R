library(tidyverse)
raw_data <- read_tsv("raw_data.tsv")
with_timestamps <- raw_data %>%
    rename(subject = `...1`) %>%
    mutate(
        time_hm = lubridate::hm(str_replace(`Tijdstip exact`, "u", ":")),
        time_date = lubridate::dmy(`Datum`),
        time = time_date + time_hm
    ) %>%
    group_by(subject) %>%
    mutate(
        run = cumsum(replace_na(`Activatie ECG`, 0)),
    ) %>%
    ungroup() %>%
    mutate(run = as_factor(run))
with_timestamps %>% select(time_date, time_hm, run)
with_timestamps %>%
    filter(!is.na(time_hm)) %>%
    ggplot(aes(x = time_hm, colour = subject, shape = run)) +
    geom_point(aes(y = `AFCL  (ms)`))
