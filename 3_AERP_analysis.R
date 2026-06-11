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
            AERP = `longest interval without capture`,
            converted = `Conversie.x`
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
                    stringr::str_detect(., "^[Aa]tr?i") ~ "Atrial",
                    stringr::str_detect(., "^[Vv]entri") ~ "Ventricular",
                    .default = .
                )
        )

    # output object
    tbbls <- list()

    # The subject column contains period identifiers,
    # and the `converted` column contains wether or not a horse converted
    # during that period.
    # Also, the first row of each subject contains if the horse converted
    # in any of the two periods (i.e. redundant information)
    #
    # I will pull the column apart into a subject and period columns again,
    # and check if the converted logic holds
    converted_ <- cleaned_ %>%
        filter(
            stringr::str_detect(subject, "^Periode \\d") | # get rows where subject is "Period \\d"
                lead(stringr::str_detect(subject, "^Periode \\d")) # and the row above that
        ) %>%
        filter(is.na(lead)) %>% # exclude actual measurement rows
        select(subject, converted) %>%
        mutate(period = ifelse( # pull subject column apart
            stringr::str_detect(subject, "Periode 1"),
            yes = "1", no = ifelse(
                stringr::str_detect(subject, "Periode 2"), yes = "2", no = "either"
            )
        )) %>%
        # remove "Periode \\d" values from subject column, and fill in subject name instead
        mutate(subject = ifelse(stringr::str_detect(subject, "Periode \\d"), yes = NA, no = subject)) %>%
        tidyr::fill(subject, .direction = "down") %>%
        select(subject, period, converted)
    tbbls$converted <- converted_ %>%
        filter(period != "either") %>%
        left_join(
            converted_ %>%
                filter(period == "either") %>%
                select(subject, converted_any_period = converted),
            by = "subject"
        )

    # join cleaned converted data with AERP measuerements
    tbbls$aerp <- cleaned_ %>%
        filter(!is.na(period)) %>%
        select(-converted) %>%
        mutate(period = as.character(period)) %>%
        left_join(tbbls$converted, by = c("subject", "period"))

    tbbls
}

make_phase_dash_segs <- function(data, x_col, y_col, dash_period, on_len, phase) {
    data <- data[!is.na(data[[y_col]]), ]
    n <- nrow(data)
    if (n < 2L) return(data.frame())
    segs <- list()
    for (i in seq_len(n - 1L)) {
        x1 <- data[[x_col]][i];  x2 <- data[[x_col]][i + 1L]
        y1 <- data[[y_col]][i];  y2 <- data[[y_col]][i + 1L]
        dx <- x2 - x1;  dy <- y2 - y1
        for (k in seq.int(floor((x1 - phase) / dash_period), ceiling((x2 - phase) / dash_period))) {
            sx1 <- max(phase + k * dash_period,           x1)
            sx2 <- min(phase + k * dash_period + on_len,  x2)
            if (sx1 >= sx2) next
            t1 <- (sx1 - x1) / dx;  t2 <- (sx2 - x1) / dx
            segs[[length(segs) + 1L]] <- data.frame(
                x = sx1, xend = sx2, y = y1 + t1 * dy, yend = y1 + t2 * dy
            )
        }
    }
    if (length(segs) == 0L) return(data.frame())
    do.call(rbind, segs)
}

plot_aerp_data <- function(aerp_tbbl) {
    n_meas      <- nlevels(aerp_tbbl$measurement)
    dash_period <- 30  # ms — tune to taste
    gap         <- 1   # ms — visual buffer on each side of each dash
    slot        <- dash_period / n_meas
    on_len      <- slot - 2 * gap
    phases      <- setNames(
        (seq_len(n_meas) - 1L) * slot + gap,
        levels(aerp_tbbl$measurement)
    )

    plot_data <- aerp_tbbl %>%
        mutate(x_num = as.numeric(as.character(AERP_s1s1))) %>%
        arrange(subject, period, measurement, lead, x_num)

    dash_segs <- plot_data %>%
        group_by(subject, period, measurement, lead) %>%
        group_modify(~make_phase_dash_segs(
            .x, "x_num", "AERP", dash_period, on_len,
            phases[as.character(.y$measurement)]
        )) %>%
        ungroup()

    ggplot() +
        geom_vline(
            xintercept = as.numeric(levels(aerp_tbbl$AERP_s1s1)),
            colour = "gray40", linetype = "dotted"
        ) +
        geom_line(
            data = plot_data,
            aes(x = x_num, y = AERP, colour = period, group = interaction(measurement, period)),
            alpha = 0.33
        ) +
        geom_segment(
            data = dash_segs,
            aes(x = x, xend = xend, y = y, yend = yend, colour = period)
        ) +
        geom_point(
            data = plot_data,
            aes(x = x_num, y = AERP, colour = period, shape = period)
        ) +
        scale_shape_manual(values = c("1" = 16, "2" = 1)) +
        facet_grid(rows = vars(lead), cols = vars(subject)) +
        xlab("S1S1 cycle length (ms)") +
        ylab("Atrial Effective Refractory Period (ms)") +
        guides(colour = guide_legend(direction = "horizontal"), shape = guide_legend(direction = "horizontal")) +
        theme(legend.position = "bottom")
}

test_differences <- function(aerp_tbbl) {
    model_main <- lme(
        AERP ~ AERP_s1s1 + period + lead,
        random = ~ 1 | subject/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    model_interaction <- lme(
        AERP ~ AERP_s1s1 + period * lead,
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

test_conversion <- function(aerp_data) {
    aerp_data$aerp
    aerp_data$conversion
}

._interactive_testing <- function() {
    # don't run interactive testing when building the HTML report
    if (._report_mode()) {
        return()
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
