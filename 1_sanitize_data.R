here::i_am("1_sanitize_data.R")
library(tidyverse)

._report_mode <- function() {
    if (!exists("REPORT_MODE")) {
        REPORT_MODE <<- FALSE
    }
    REPORT_MODE
}

variables_of_interest <- c("AFCL  (ms)", "Syst BP", "Dias BP", "MAP", "PP", "Adem freq", "Hart freq")
variables_of_interest <- setNames(variables_of_interest, variables_of_interest)

# display-only, spelled-out names (with units) for the raw (partly Dutch-derived)
# variable column names; the underlying "measurement_name" values are left untouched
# everywhere else — used only in prose/table display text
variable_display_names <- c(
    "AFCL  (ms)" = "Atrial fibrillation cycle length (ms)",
    "Syst BP" = "Systolic blood pressure (mmHg)",
    "Dias BP" = "Diastolic blood pressure (mmHg)",
    "MAP" = "Mean arterial blood pressure (mmHg)",
    "Adem freq" = "Respiratory rate (min⁻¹)",
    "Hart freq" = "Heart rate (min⁻¹)"
)

# same as variable_display_names, but for use in figures only, where "MAP" is
# shortened to "Mean blood pressure" (the "arterial" qualifier is kept in prose)
variable_display_names_figure <- replace(
    variable_display_names,
    "MAP", "Mean blood pressure (mmHg)"
)

# Canonical horse order (alphabetical), used to assign fixed display numbers.
HORSE_ORDER <- c("Bagada", "Costa", "Ilon", "Lancel", "Max Frisco", "Newt")
# display-only numbered alias; the underlying "subject" values (real horse names)
# are left untouched everywhere else — used only in table/figure display text
horse_numbers <- setNames(paste0("Horse ", seq_along(HORSE_ORDER)), HORSE_ORDER)
# combined "<real name> (Horse N)" label, for tables that must show both
horse_table_label <- function(x) paste0(x, " (", horse_numbers[as.character(x)], ")")

read_data <- function(fpath) {
    suppressMessages(read_tsv(fpath, show_col_types = FALSE))
}

ggsave_all <- function(path_without_ext, plot, ...) {
    for (ext in c("png", "pdf", "svg")) {
        ggsave(paste0(path_without_ext, ".", ext), plot, ...)
    }
}

#' Parse raw data to add treatment (A or B) and
#' dose application timing in a consistent format at the front of the table.
#'
#' - No filerting is done.
#' - All "old" columns are kept.
#' - Output is in "wide" format, i.e. many measured variables per row.
sanitize_data <- function(raw_data) {
    raw_data %>%
        # cleanup column names and time format
        rename(subject = `...1`) %>%
        mutate(
            time_hm = lubridate::hm(str_replace(`Tijdstip exact`, "u", ":"), quiet = TRUE),
            time_date = lubridate::dmy(`Datum`),
            time = time_date + time_hm
        ) %>%
        # assign treatment window per subject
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
        ungroup() %>%
        # calculate time since last dose injection per subject
        group_by(subject, treatment) %>%
        mutate(time_last_dose = lubridate::as_datetime(ifelse(`Tijdstip Fysio. P.` == -1, time, NA))) %>%
        fill(time_last_dose, .direction = "down") %>%
        mutate(last_dose_timedelta = time - time_last_dose) %>%
        ungroup() %>%
        # add indicator column to separate new columns from old
        mutate(old_columns_right = "|") %>%
        # remove temporary columns
        select(-time_hm, -time_date, -time_a, -time_b, -delta_a, -delta_b, -time_last_dose) %>%
        # group relevant columns at the front
        select(
            subject, treatment, time, treatment_timedelta, last_dose_timedelta,
            all_of(variables_of_interest),
            old_columns_right, everything()
        )
}
