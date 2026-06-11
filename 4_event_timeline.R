here::i_am("4_event_timeline.R")
library(tidyverse)

# Reuse data_cleanup() (and its treatment/conversion logic) from the AERP analysis.
# REPORT_MODE suppresses that script's interactive testing block when sourced.
REPORT_MODE <- TRUE
source(here::here("3_AERP_analysis.R"))

# Canonical horse order used throughout the study.
HORSE_ORDER <- c("Bagada", "Ilon", "Costa", "Lancel", "Max Frisco", "Newt")

#' Build a per-horse timeline interleaving AERP measurement timeslots (recorded in sinus
#' rhythm, before dosing) with the dose events (taken from the part-1 time-series schedule).
#'
#' The treatment of each period is reconciled between the two datasets by mapping the part-1
#' A/B schedule onto the AERP periods: ordering the doses within each horse gives
#' A = placebo, B = ketodoxapram. Conversion is attached to the dose row, since it is the
#' outcome of administering the drug.
make_event_timeline <- function(timeseries_fpath, aerp_fpath, schedule_fpath) {
    aerp_data <- data_cleanup(timeseries_fpath, aerp_fpath)

    # AERP measurement events: one row per horse / period / timeslot (with its date).
    aerp_events <- aerp_data$aerp %>%
        mutate(date = lubridate::dmy(date)) %>%
        # fix an obvious year typo (Newt period 1 was entered as 2014 instead of 2024);
        # the year is not used in any analysis, only in this timeline.
        mutate(date = if_else(lubridate::year(date) == 2014, date + lubridate::years(10), date)) %>%
        distinct(subject, period, measurement, date) %>%
        transmute(
            subject, date,
            period = as.character(period),
            timeslot = as.character(measurement),
            dose = NA_character_, converted = NA_character_,
            kind = 0L # AERP events sort before dose events on a shared date
        )

    # Dose events: from the part-1 A/B dosing schedule, mapped to placebo / ketodoxapram and
    # joined to the per-period conversion outcome.
    conversion_lookup <- aerp_data$converted %>% select(subject, period, treatment, converted)
    dose_events <- read_data(schedule_fpath) %>%
        transmute(
            subject, date = as.Date(time),
            treatment = if_else(treatment == "A", "placebo", "ketodoxapram")
        ) %>%
        left_join(conversion_lookup, by = c("subject", "treatment")) %>%
        transmute(
            subject, date, period,
            timeslot = NA_character_,
            dose = treatment,
            converted = dplyr::case_when(
                converted == 1 ~ "Yes",
                converted == 0 ~ "No",
                .default = NA_character_
            ),
            kind = 1L
        )

    bind_rows(aerp_events, dose_events) %>%
        mutate(subject = factor(subject, levels = HORSE_ORDER)) %>%
        arrange(subject, date, kind) %>%
        select(-kind) %>%
        mutate(across(c(period, timeslot, dose, converted), ~replace_na(., ""))) %>%
        mutate(date = format(date, "%Y-%m-%d"))
}

#' Render the timeline as a GitHub-flavoured markdown table, blanking repeated horse names
#' so each horse's block reads as one visual group (as embedded in the README).
format_timeline_markdown <- function(timeline) {
    header <- c(
        "| Horse | Date | AERP period | Timeslot | Dose given | Converted |",
        "|-------|------|:-----------:|:--------:|------------|:---------:|"
    )
    timeline <- timeline %>%
        mutate(subject = as.character(subject)) %>%
        mutate(horse_shown = if_else(subject == lag(subject, default = ""), "", subject))
    rows <- with(timeline, sprintf(
        "| %s | %s | %s | %s | %s | %s |",
        horse_shown, date, period, timeslot, dose, converted
    ))
    paste(c(header, rows), collapse = "\n")
}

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
    # This script has a single output, so write it top-level in output_data/.
    write_tsv(timeline, here::here("output_data", "event_timeline.tsv"))
}

# Running this script prints the markdown table embedded in section 2 of the README.
REPORT_MODE <- FALSE
._interactive_timeline()
