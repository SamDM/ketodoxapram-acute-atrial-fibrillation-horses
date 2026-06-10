here::i_am("3_AERP_analysis.R")
library(tidyverse)
library(nlme)

source(here::here("1_sanitize_data.R"))

`convert_m/d/yyyy_to_d/m/yyyy` <- function(x) {
    format(as.Date(x, format = "%m/%d/%Y"), "%-d/%-m/%Y")
}

data_cleanup <- function(fpath_old, fpath_new) {
    # First dataset with timeseries data
    timeseries_data_ <- read_data(fpath_old)
    timeseries_data_wide_ <- sanitize_data(timeseries_data_)
    # timeseries_data_wide_ %>% print()

    # New dataset with AERP response measurements
    aerp_data_ <- read_data(fpath_new) %>%
        rename(subject = Paard, meting = Dag) %>%
        mutate(Datum = `convert_m/d/yyyy_to_d/m/yyyy`(Datum))
    # aerp_data_ %>% print()

    # Join both datasets
    joined_ <- full_join(aerp_data_, timeseries_data_wide_, by = c("subject", "Datum", "meting", "Lead", "AERP meting S1S1 (ms)"))

    # And check if the existing data still matches
    differs <- which(!mapply(identical, joined_$`AERP meting S1S2 (ms).x`, joined_$`AERP meting S1S2 (ms).y`))
    stopifnot(length(differs) == 0) # it does

    # Select relevant columns only
    cleaned_ <- joined_ %>%
        select(
            subject,
            date = Datum, period = Periode, measurement = meting, lead = Lead,
            AERP_s1s1 = `AERP meting S1S1 (ms)`,
            AERP_s1s2 = `AERP meting S1S2 (ms).x`,
            AERP_resp = `longest interval without capture`,
            conversion = `Conversie.x`
        ) %>%
        mutate(
            # don't treat measurement as numeric
            measurement = as.factor(measurement),
            # don't treat stimulation time as numeric
            AERP_s1s1 = as.factor(AERP_s1s1),
            # fix spelling errors / remove VN and NM suffixes
            lead = lead %>%
                stringr::str_remove("\\s*(VM|NM)\\s*$") %>%
                stringr::str_trim() %>%
                dplyr::case_when(
                    stringr::str_detect(., "^[Aa]tr?i") ~ "Atriaal",
                    stringr::str_detect(., "^[Vv]entri") ~ "Ventriculair",
                    .default = .
                )
        )

    # output object
    tbbls <- list()

    # The subject column contains period identifiers,
    # and the `conversion` column contains wether or not a horse converted
    # during that period.
    # Also, the first row of each subject contains if the horse converted
    # in any of the two periods (i.e. redundant information)
    #
    # I will pull the column apart into a subject and period columns again,
    # and check if the conversion logic holds
    conversion_ <- cleaned_ %>%
        filter(
            stringr::str_detect(subject, "^Periode \\d") | # get rows where subject is "Period \\d"
                lead(stringr::str_detect(subject, "^Periode \\d")) # and the row above that
        ) %>%
        filter(is.na(lead)) %>% # exclude actual measurement rows
        select(subject, conversion) %>%
        mutate(period = ifelse( # pull subject column apart
            stringr::str_detect(subject, "Periode 1"),
            yes = "1", no = ifelse(
                stringr::str_detect(subject, "Periode 2"), yes = "2", no = "either"
            )
        )) %>%
        # remove "Periode \\d" values from subject column, and fill in subject name instead
        mutate(subject = ifelse(stringr::str_detect(subject, "Periode \\d"), yes = NA, no = subject)) %>%
        tidyr::fill(subject, .direction = "down") %>%
        select(subject, period, conversion)
    tbbls$conversion <- conversion_ %>%
        filter(period != "either") %>%
        left_join(
            conversion_ %>%
                filter(period == "either") %>%
                select(subject, conversion_any_period = conversion),
            by = "subject"
        )

    # join cleaned conversion data with AERP measuerements
    tbbls$aerp <- cleaned_ %>%
        filter(!is.na(period)) %>%
        select(-conversion) %>%
        mutate(period = as.character(period)) %>%
        left_join(tbbls$conversion, by = c("subject", "period"))

    tbbls
}

plot_aerp_data <- function(aerp_tbbl) {
    padding <- 10
    offsets <- setNames(
        seq(-padding, padding, length.out = nlevels(aerp_tbbl$measurement)),
        levels(aerp_tbbl$measurement)
    )
    plot_data <- aerp_tbbl %>%
        mutate(
            x_pos = as.numeric(as.character(AERP_s1s1)) + offsets[as.character(measurement)],
            y_pos = AERP_resp + offsets[as.character(measurement)] / 100
        )

    ggplot(
        plot_data,
        aes(
            x = x_pos, y = y_pos,
            colour = period, group = interaction(measurement, period)
        )
    ) +
        geom_vline(
            xintercept = as.numeric(levels(aerp_tbbl$AERP_s1s1)),
            colour = "gray40", linetype = "dotted"
        ) +
        geom_point(aes(shape = period)) +
        geom_line() +
        scale_shape_manual(values = c("1" = 16, "2" = 1)) +
        facet_grid(rows = vars(lead), cols = vars(subject))
}

test_differences <- function(aerp_tbbl) {
    model_main <- lme(
        AERP_resp ~ AERP_s1s1 + period + lead,
        random = ~ 1 | subject/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    model_interaction <- lme(
        AERP_resp ~ AERP_s1s1 + period * lead,
        random = ~ 1 | subject/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    list(
        summary = summary(model_main),
        lrt = anova(model_main, model_interaction)
    )
}

._interactive_testing <- function() {
    # don't run interactive testing when building the HTML report
    if (._report_mode()) {
        return
    }
    options(dplyr.width = 10000)

    aerp_data_ <- data_cleanup(
        here::here("input_data/timeseries_data.tsv"),
        here::here("input_data/AERP_data.tsv")
    )

    aerp_data_ %>% print()
    aerp_data_$aerp %>%
        plot_aerp_data() %>%
        print()
    aerp_data_$aerp %>%
        test_differences() %>%
        print()
}

._interactive_testing()
