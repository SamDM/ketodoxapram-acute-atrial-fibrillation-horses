library(tidyverse)

read_data <- function() {
    raw_data <- read_tsv("raw_data.tsv", show_col_types = FALSE)
    raw_data %>%
        rename(subject = `...1`) %>%
        mutate(
            time_hm = lubridate::hm(str_replace(`Tijdstip exact`, "u", ":"), quiet = TRUE),
            time_date = lubridate::dmy(`Datum`),
            time = time_date + time_hm
        ) %>%
        group_by(subject) %>%
        mutate(
            time_a = ifelse(`Product A/B` == "A", time, NA),
            time_b = ifelse(`Product A/B` == "B", time, NA),
        ) %>%
        fill(time_a, .direction = "downup") %>%
        fill(time_b, .direction = "downup") %>%
        mutate(
            time_a = lubridate::as_datetime(time_a),
            time_b = lubridate::as_datetime(time_b),
            delta_a = time - time_a,
            delta_b = time - time_b,
            treatment = case_when(
                is.na(delta_a) ~ "B",
                is.na(delta_b) ~ "A",
                abs(delta_a) <= abs(delta_b) ~ "A",
                abs(delta_a) > abs(delta_b) ~ "B",
            ),
            treatment_timedelta = lubridate::duration(ifelse(treatment == "A", delta_a, delta_b), units = "seconds")
        ) %>%
        fill(treatment, .direction = "downup") %>%
        mutate(treatment = ifelse(is.na(time_hm), NA, treatment)) %>%
        ungroup()
}

plot_data <- function(completed_data, column, time_limit_hours = 1) {
    completed_data %>%
        filter(!is.na(time_hm)) %>%
        filter(abs(treatment_timedelta) < lubridate::duration(time_limit_hours, units = "hour")) %>%
        ggplot(aes(x = treatment_timedelta, colour = treatment)) +
        geom_vline(xintercept = 0) +
        geom_point(aes(y = {{ column }})) +
        facet_grid(rows = vars(subject)) +
        scale_x_time() +
        xlab("time before/after treatment")
}

completed_data <- read_data()
# plot_data(completed_data, column = `AFCL  (ms)`)
plot_data(completed_data, column = `Syst BP`)

# time_series <- completed_data %>%
#     filter(!is.na(time_hm)) %>%
#     # filter(subject == "Costa") %>%
#     select(subject, time_date, time_hm, time, time_a, delta_a, time_b, delta_b, treatment_timedelta, treatment)
# time_series %>% print(width = Inf)
