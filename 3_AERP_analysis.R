here::i_am("3_AERP_analysis.R")
library(tidyverse)
library(nlme)
library(ggtext)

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
            converted = `Conversie.x`,
            ketodoxapram, Placebo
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
        select(subject, converted, ketodoxapram, Placebo) %>%
        mutate(period = ifelse( # pull subject column apart
            stringr::str_detect(subject, "Periode 1"),
            yes = "1", no = ifelse(
                stringr::str_detect(subject, "Periode 2"), yes = "2", no = "either"
            )
        )) %>%
        # which treatment was given in this period (encoded on the "Periode \\d" rows)
        mutate(treatment = dplyr::case_when(
            Placebo == 1 ~ "placebo",
            ketodoxapram == 1 ~ "ketodoxapram"
        )) %>%
        # remove "Periode \\d" values from subject column, and fill in subject name instead
        mutate(subject = ifelse(stringr::str_detect(subject, "Periode \\d"), yes = NA, no = subject)) %>%
        tidyr::fill(subject, .direction = "down") %>%
        select(subject, period, treatment, converted)
    tbbls$converted <- converted_ %>%
        filter(period != "either") %>%
        left_join(
            converted_ %>%
                filter(period == "either") %>%
                select(subject, converted_any_period = converted),
            by = "subject"
        ) %>%
        # The study is a crossover: every horse gets ketodoxapram in one period and placebo
        # in the other. Two periods (Ilon p2, Max Frisco p1) are encoded as Placebo = 0 with
        # a blank ketodoxapram column, leaving treatment missing. Both are the placebo
        # complement of that horse's keto period, so we impute them as placebo. Periods
        # where conversion itself was not measured (Costa p2) are left untouched.
        # This whole treatment assignment was cross-checked against the A/B dosing schedule
        # of report 2 (output_data/timeseries_analysis/data/summary_by_subject_and_treatment.tsv):
        # ordering the doses within each horse gives A = placebo, B = ketodoxapram for all 11
        # dose events with no contradictions, and confirms both imputed placebo periods.
        mutate(treatment = ifelse(
            is.na(treatment) & !is.na(converted), "placebo", treatment
        )) %>%
        # placebo is the reference level throughout (so model coefficients are relative to it)
        mutate(treatment = factor(treatment, levels = c("placebo", "ketodoxapram")))

    # join cleaned converted data with AERP measuerements
    tbbls$aerp <- cleaned_ %>%
        filter(!is.na(period)) %>%
        select(-converted, -ketodoxapram, -Placebo) %>%
        mutate(period = as.character(period)) %>%
        left_join(tbbls$converted, by = c("subject", "period")) %>%
        relocate(treatment, .after = period)

    tbbls
}

make_phase_dash_segs <- function(data, x_col, y_col, dash_period, on_len, phase) {
    data <- data[!is.na(data[[y_col]]), ]
    n <- nrow(data)
    if (n < 2L) return(data.frame())

    xs <- data[[x_col]]; ys <- data[[y_col]]
    dxs <- diff(xs); dys <- diff(ys)
    # parameterise by data-coordinate arc length so dash length and gap are
    # constant along the line regardless of slope
    seg_arcs <- sqrt(dxs^2 + dys^2)
    cum_arc  <- c(0, cumsum(seg_arcs))

    segs <- list()
    for (i in seq_len(n - 1L)) {
        arc_s1 <- cum_arc[i]; arc_s2 <- cum_arc[i + 1L]
        arc_seg <- seg_arcs[i]
        dx <- dxs[i]; dy <- dys[i]
        x1 <- xs[i];  y1 <- ys[i]

        for (k in seq.int(floor((arc_s1 - phase) / dash_period),
                          ceiling((arc_s2 - phase) / dash_period))) {
            a1 <- max(phase + k * dash_period,           arc_s1)
            a2 <- min(phase + k * dash_period + on_len,  arc_s2)
            if (a1 >= a2) next
            t1 <- (a1 - arc_s1) / arc_seg
            t2 <- (a2 - arc_s1) / arc_seg
            segs[[length(segs) + 1L]] <- data.frame(
                x = x1 + t1 * dx, xend = x1 + t2 * dx,
                y = y1 + t1 * dy, yend = y1 + t2 * dy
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
        mutate(
            x_num = as.numeric(as.character(AERP_s1s1)),
            # Costa p2 has NA treatment; treat as placebo so colour scale doesn't drop those rows
            treatment = fct_na_value_to_level(treatment, "placebo")
        ) %>%
        arrange(subject, period, measurement, lead, x_num)

    dash_segs <- plot_data %>%
        group_by(subject, period, measurement, lead) %>%
        group_modify(~make_phase_dash_segs(
            .x, "x_num", "AERP", dash_period, on_len,
            phases[as.character(.y$measurement)]
        )) %>%
        ungroup() %>%
        left_join(distinct(plot_data, subject, period, treatment), by = c("subject", "period"))

    facet_labels <- aerp_tbbl %>%
        distinct(subject, period, treatment, converted) %>%
        mutate(
            treat_short = dplyr::case_when(
                as.character(treatment) == "ketodoxapram" ~ "keto",
                is.na(treatment)                          ~ "NA",
                .default                                  = as.character(treatment)
            ),
            mark = dplyr::case_when(
                is.na(converted) ~ "",
                converted == 1   ~ "✓",
                TRUE             ~ "✗"
            ),
            colour = dplyr::case_when(
                as.character(treatment) == "ketodoxapram" ~ "#F8766D",
                .default = "#00BFC4"
            ),
            line = ifelse(
                period == "2",
                paste0("<span style='font-family:mono'><b>period ", period, ": <span style='color:", colour, "'>", treat_short, " ", mark, "</span></b></span>"),
                paste0("<span style='font-family:mono'>period ", period, ": <span style='color:", colour, "'>", treat_short, " ", mark, "</span></span>")
            )
        ) %>%
        arrange(subject, period) %>%
        group_by(subject) %>%
        summarise(
            label = paste0(
                subject[1],
                "<br><span style='font-size:4pt'><br></span>",
                paste(line, collapse = "<br>")
            ),
            .groups = "drop"
        )

    non_converters <- aerp_tbbl %>%
        filter(converted_any_period == 0) %>%
        distinct(subject)

    ggplot() +
        geom_rect(
            data = non_converters,
            aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = "black", inherit.aes = FALSE, alpha = 0.1
        ) +
        geom_vline(
            xintercept = as.numeric(levels(aerp_tbbl$AERP_s1s1)),
            colour = "gray40", linetype = "dotted"
        ) +
        geom_line(
            data = plot_data,
            aes(x = x_num, y = AERP, colour = treatment, linewidth = period, group = interaction(measurement, period)),
            alpha = 0.33
        ) +
        geom_segment(
            data = dash_segs,
            aes(x = x, xend = xend, y = y, yend = yend, colour = treatment, linewidth = period)
        ) +
        geom_point(
            data = plot_data,
            aes(x = x_num, y = AERP, colour = treatment, shape = period)
        ) +
        scale_colour_manual(values = c("placebo" = "#00BFC4", "ketodoxapram" = "#F8766D")) +
        scale_shape_manual(values = c("1" = 16, "2" = 1)) +
        scale_linewidth_manual(values = c("1" = 0.5, "2" = 1.2)) +
        facet_grid(
            rows = vars(lead), cols = vars(subject),
            labeller = labeller(subject = setNames(
                facet_labels$label,
                facet_labels$subject
            ))
        ) +
        xlab("S1S1 cycle length (ms)") +
        ylab("Atrial Effective Refractory Period (ms)") +
        guides(colour = guide_legend(direction = "horizontal"), shape = guide_legend(direction = "horizontal")) +
        theme(
            legend.position = "bottom",
            strip.text.x = element_markdown(hjust = 0)
        )
}

test_differences <- function(aerp_tbbl) {
    # Random effects: subject / period / measurement, matching test_conversion(). The
    # subject:period level is the honest unit for the horse-period-level `period` term: it
    # is tested against between-horse-period variation rather than the (pseudoreplicated)
    # individual measurements. It does not conflict with `period` as a fixed effect -- the
    # fixed effect is the average period shift, the random intercept is the variance of
    # individual horse-periods around it (a standard split-plot structure). The period
    # conclusion is null either way; the deeper structure just makes it correct.
    model_main <- lme(
        AERP ~ AERP_s1s1 + period + lead,
        random = ~ 1 | subject/period/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    model_interaction <- lme(
        AERP ~ AERP_s1s1 + period * lead,
        random = ~ 1 | subject/period/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    list(
        summary_main = summary(model_main),
        summary_interaction = summary(model_interaction),
        lrt = anova(model_main, model_interaction)
    )
}

test_conversion <- function(aerp_tbbl) {
    # Does the baseline AERP differ between trials that converted and those that did not?
    #
    # We model AERP as the response (keeping all measurements and the random-effects
    # structure), with `treatment` as a covariate. Treatment must be conditioned on
    # because no horse ever converted on placebo: the three observed cells are
    # placebo/not-converted, keto/not-converted and keto/converted (placebo/converted is
    # empty). The additive `treatment + converted` therefore saturates those cells, and the
    # `converted` coefficient is the AERP difference between keto-converters and
    # keto-non-converters -- exactly the research question.
    #
    # Random effects: subject / period / measurement. The subject:period level is essential.
    # Both `treatment` and `converted` take a single value per horse-period, so the ~18 AERP
    # measurements within a horse-period are NOT independent evidence about conversion.
    # Without a subject:period random intercept the model treats them as such
    # (pseudoreplication): it borrows the many measurement rows as if they were independent
    # trials and produces an implausibly small p-value. With it, the conversion effect is
    # tested against the ~11 independent horse-periods, as it should be. (test_differences()
    # uses the same subject/period/measurement structure for consistency; there the
    # horse-period-level term `period` is non-significant either way, but here the term of
    # interest sits at that level and is near significance, so the level is essential.)
    #
    # Restrict to complete cases so both models are fit on identical data (otherwise the
    # likelihood-ratio test is invalid). This drops the rows where conversion was not
    # measured (Costa, period 2) and the few rows with a missing AERP value.
    aerp_tbbl <- aerp_tbbl %>%
        filter(!is.na(converted), !is.na(treatment), !is.na(AERP)) %>%
        mutate(converted = as.factor(converted))
    model_null <- lme(
        AERP ~ AERP_s1s1 + lead + treatment,
        random = ~ 1 | subject/period/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    model_conversion <- lme(
        AERP ~ AERP_s1s1 + lead + treatment + converted,
        random = ~ 1 | subject/period/measurement,
        data = aerp_tbbl,
        method = "ML",
        na.action = na.omit
    )
    list(
        summary_null = summary(model_null),
        summary_conversion = summary(model_conversion),
        lrt = anova(model_null, model_conversion)
    )
}

test_conversion_keto_only <- function(aerp_tbbl) {
    # The "trait" version of the conversion question: among ketodoxapram trials ONLY, do the
    # horses that converted have a higher baseline AERP than the horses that did not? Because
    # every horse has exactly one ketodoxapram period, this is a purely BETWEEN-horse contrast
    # (4 converters vs 2 non-converters) -- it asks whether convertibility is a stable horse
    # trait. There is only one period per horse here, so the subject:period level collapses and
    # we use subject/measurement.
    #
    # Contrast with test_conversion(): that model also uses the placebo periods, which lets the
    # conversion effect be identified largely from WITHIN-horse contrasts (a converter's
    # ketodoxapram period vs its own placebo period) -- the "state" version of the question.
    keto <- aerp_tbbl %>%
        filter(treatment == "ketodoxapram", !is.na(converted), !is.na(AERP)) %>%
        mutate(converted = as.factor(converted))
    model_null <- lme(
        AERP ~ AERP_s1s1 + lead,
        random = ~ 1 | subject/measurement,
        data = keto,
        method = "ML",
        na.action = na.omit
    )
    model_conversion <- lme(
        AERP ~ AERP_s1s1 + lead + converted,
        random = ~ 1 | subject/measurement,
        data = keto,
        method = "ML",
        na.action = na.omit
    )
    list(
        summary_null = summary(model_null),
        summary_conversion = summary(model_conversion),
        lrt = anova(model_null, model_conversion)
    )
}

summarise_keto_vs_placebo <- function(aerp_tbbl) {
    # Per horse, the mean AERP in its ketodoxapram period vs its placebo period, and the
    # difference, split by whether the horse ever converted. This exposes the within-horse
    # signal that drives test_conversion(): converters tend to have a higher AERP in their
    # (converting) ketodoxapram period than in their own placebo period, while non-converters
    # do not. Costa has no placebo period, so its difference is undefined.
    aerp_tbbl %>%
        filter(!is.na(AERP), !is.na(treatment)) %>%
        group_by(subject, converted_any_period, treatment) %>%
        summarise(mean_AERP = mean(AERP), .groups = "drop") %>%
        tidyr::pivot_wider(names_from = treatment, values_from = mean_AERP) %>%
        mutate(
            converter = ifelse(converted_any_period == 1, "converted", "did not convert"),
            keto_minus_placebo = ketodoxapram - placebo
        ) %>%
        arrange(desc(converted_any_period), subject) %>%
        select(subject, converter, ketodoxapram, placebo, keto_minus_placebo)
}

summarise_aerp_dose_gap <- function(aerp_tbbl, schedule_fpath) {
    # Days between the last AERP measurement of a horse-period and the dose actually given in
    # that period. Dose dates come from the part-1 schedule (A = placebo, B = ketodoxapram).
    # This matters for the conversion question: the AERP is measured well before the dose, so
    # it cannot reflect a momentary state at the time of conversion.
    last_aerp <- aerp_tbbl %>%
        mutate(date = lubridate::dmy(date)) %>%
        # fix the obvious year typo (Newt period 1 entered as 2014 instead of 2024)
        mutate(date = if_else(lubridate::year(date) == 2014, date + lubridate::years(10), date)) %>%
        group_by(subject, period, treatment) %>%
        summarise(last_aerp = max(date, na.rm = TRUE), .groups = "drop")
    doses <- read_data(schedule_fpath) %>%
        transmute(
            subject,
            treatment = if_else(treatment == "A", "placebo", "ketodoxapram"),
            dose_date = as.Date(time)
        )
    last_aerp %>%
        inner_join(doses, by = c("subject", "treatment")) %>%
        mutate(gap_days = as.integer(dose_date - last_aerp)) %>%
        arrange(subject, period)
}

summarise_within_horse_evidence <- function(aerp_tbbl, schedule_fpath) {
    # The full exploratory picture for the within-horse ("state") reading: per horse, the mean
    # AERP in each treatment period, their difference, AND the AERP-to-dose gap in each period.
    # The gaps expose the confound -- the within-horse AERP difference is partly a matter of how
    # long before the dose each period happened to be measured (e.g. converters whose converting
    # period was measured much closer to its dose than their placebo period).
    gaps <- summarise_aerp_dose_gap(aerp_tbbl, schedule_fpath) %>%
        select(subject, treatment, gap_days) %>%
        tidyr::pivot_wider(names_from = treatment, values_from = gap_days,
                           names_glue = "{treatment}_gap_days")
    summarise_keto_vs_placebo(aerp_tbbl) %>%
        left_join(gaps, by = "subject")
}

HORSE_ORDER <- c("Bagada", "Ilon", "Costa", "Lancel", "Max Frisco", "Newt")

make_event_timeline <- function(timeseries_fpath, aerp_fpath, schedule_fpath) {
    aerp_data <- data_cleanup(timeseries_fpath, aerp_fpath)

    aerp_events <- aerp_data$aerp %>%
        mutate(date = lubridate::dmy(date)) %>%
        # fix an obvious year typo (Newt period 1 was entered as 2014 instead of 2024)
        mutate(date = if_else(lubridate::year(date) == 2014, date + lubridate::years(10), date)) %>%
        distinct(subject, period, measurement, date) %>%
        transmute(
            subject, date,
            period = as.character(period),
            timeslot = as.character(measurement),
            dose = NA_character_, converted = NA_character_,
            kind = 0L
        )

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
    aerp_data_$aerp %>%
        test_conversion() %>%
        print()
    aerp_data_$aerp %>%
        test_conversion_keto_only() %>%
        print()
    schedule_fpath <- here::here(
        "output_data", "timeseries_analysis", "data", "summary_by_subject_and_treatment.tsv"
    )
    if (file.exists(schedule_fpath)) {
        aerp_data_$aerp %>%
            summarise_within_horse_evidence(schedule_fpath) %>%
            print()
    }
}

._interactive_testing()
