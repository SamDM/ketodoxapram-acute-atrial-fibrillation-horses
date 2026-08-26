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
            # display-only labels for the figure's facet strips; the underlying "treatment"
            # values ("placebo"/"ketodoxapram") are left untouched
            treat_short = dplyr::case_when(
                as.character(treatment) == "ketodoxapram" ~ "ketodoxapram",
                is.na(treatment)                          ~ "NA",
                as.character(treatment) == "placebo"      ~ "placebo",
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
                paste0("<span style='font-family:mono'><b>p", period, ": <span style='color:", colour, "'>", treat_short, " ", mark, "</span></b></span>"),
                paste0("<span style='font-family:mono'>p", period, ": <span style='color:", colour, "'>", treat_short, " ", mark, "</span></span>")
            )
        ) %>%
        arrange(subject, period) %>%
        group_by(subject) %>%
        summarise(
            label = paste0(
                horse_numbers[[subject[1]]],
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
            aes(x = x_num, y = AERP, colour = treatment, shape = period, size = period)
        ) +
        scale_colour_manual(
            values = c("placebo" = "#00BFC4", "ketodoxapram" = "#F8766D"),
            labels = c("placebo" = "placebo", "ketodoxapram" = "ketodoxapram")
        ) +
        scale_shape_manual(values = c("1" = 16, "2" = 1)) +
        scale_linewidth_manual(values = c("1" = 0.5, "2" = 1.2)) +
        scale_size_manual(values = c("1" = 1.5, "2" = 2.2)) +
        facet_grid(
            rows = vars(lead), cols = vars(subject),
            labeller = labeller(
                subject = setNames(
                    facet_labels$label,
                    facet_labels$subject
                ),
                # display-only rename for the figure's row strips; the underlying "lead"
                # values ("Atrial"/"Ventricular") are left untouched everywhere else. Both
                # leads were in fact placed in the atrium (at slightly different locations),
                # so "Ventricular" is relabelled "Atrial'" for display.
                lead = c("Atrial" = "Atrial", "Ventricular" = "Atrial'")
            )
        ) +
        xlab("S1S1 cycle length (ms)") +
        ylab("Atrial Effective Refractory Period (ms)") +
        guides(colour = guide_legend(direction = "horizontal"), shape = guide_legend(direction = "horizontal")) +
        theme(
            legend.position = "bottom",
            strip.text.x = element_markdown(hjust = 0)
        )
}

compute_contrast_cis <- function(model, contrasts, alpha) {
    # contrasts: named list of numeric vectors, each named to match names(fixef(model)).
    fixed_effects <- nlme::fixef(model)
    vcov_matrix <- vcov(model)
    df <- summary(model)$tTable[1, "DF"] # constant across fixed-effect rows for this model
    t_crit <- qt(1 - alpha / 2, df)

    map_dfr(names(contrasts), function(label) {
        c_vec <- contrasts[[label]][names(fixed_effects)]
        # c_vec picks out which coefficients to sum (e.g. Intercept + AERP_s1s1500),
        # so this is just the weighted sum c'beta_hat for those coefficients.
        estimate <- as.numeric(t(c_vec) %*% fixed_effects)
        # Var(c'beta_hat) = c' V c, correctly accounting for covariance between coefficients.
        se <- as.numeric(sqrt(t(c_vec) %*% vcov_matrix %*% c_vec))
        tibble(
            contrast = label,
            estimate = estimate,
            lower = estimate - t_crit * se,
            upper = estimate + t_crit * se
        )
    })
}

# Population-level expected AERP (95% CI) at each S1S1 cycle length, holding period and
# lead at their reference levels (period 1, Atrial) — the same reference condition as
# model_main's intercept. 330 ms is the reference level itself (intercept only); 500 and
# 800 ms add their respective AERP_s1s1 coefficient.
compute_s1s1_expected_values <- function(model_main, alpha) {
    coef_names <- names(nlme::fixef(model_main))
    zero_vec <- setNames(rep(0, length(coef_names)), coef_names)
    make_contrast <- function(...) {
        v <- zero_vec
        v[c("(Intercept)", ...)] <- 1
        v
    }
    contrasts <- list(
        "330" = make_contrast(),
        "500" = make_contrast("AERP_s1s1500"),
        "800" = make_contrast("AERP_s1s1800")
    )
    compute_contrast_cis(model_main, contrasts, alpha) %>%
        rename(s1s1_ms = contrast) %>%
        mutate(s1s1_ms = as.integer(s1s1_ms))
}

test_differences <- function(aerp_tbbl, alpha) {
    # AERP ~ S1S1 + period + lead, with subject/period/measurement random effects.
    # subject:period provides the between-horse-period variance that `period` is tested against.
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
        model_main = model_main,
        summary_main = summary(model_main),
        summary_interaction = summary(model_interaction),
        ci_main = intervals(model_main, level = 1 - alpha, which = "fixed"),
        ci_interaction = intervals(model_interaction, level = 1 - alpha, which = "fixed"),
        lrt = anova(model_main, model_interaction)
    )
}

test_conversion <- function(aerp_tbbl, alpha) {
    # Exploratory within-horse model: AERP ~ S1S1 + lead + treatment + converted on all data.
    # `treatment` is conditioned on because placebo/converted never occurs; subject:period
    # random intercept prevents pseudoreplication (treatment and converted are horse-period-level).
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
        ci_null = intervals(model_null, level = 1 - alpha, which = "fixed"),
        ci_conversion = intervals(model_conversion, level = 1 - alpha, which = "fixed"),
        lrt = anova(model_null, model_conversion)
    )
}

test_conversion_keto_only <- function(aerp_tbbl, alpha) {
    # Primary between-horse test: ketodoxapram trials only, AERP ~ S1S1 + lead + converted.
    # One period per horse, so random structure is subject/measurement (no subject:period level).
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
        ci_null = intervals(model_null, level = 1 - alpha, which = "fixed"),
        ci_conversion = intervals(model_conversion, level = 1 - alpha, which = "fixed"),
        lrt = anova(model_null, model_conversion)
    )
}

summarise_keto_vs_placebo <- function(aerp_tbbl) {
    # Per horse: mean AERP in each treatment period and their difference (keto − placebo).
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

summarise_aerp_dose_gap <- function(aerp_tbbl, schedule_tbbl) {
    # Days between the last AERP measurement of a horse-period and the dose date.
    last_aerp <- aerp_tbbl %>%
        mutate(date = lubridate::dmy(date)) %>%
        # fix the obvious year typo (Newt period 1 entered as 2014 instead of 2024)
        mutate(date = if_else(lubridate::year(date) == 2014, date + lubridate::years(10), date)) %>%
        group_by(subject, period, treatment) %>%
        summarise(last_aerp = max(date, na.rm = TRUE), .groups = "drop")
    doses <- schedule_tbbl %>%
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

summarise_within_horse_evidence <- function(aerp_tbbl, schedule_tbbl) {
    # keto_vs_placebo joined with AERP-to-dose gaps; the gaps expose the timing confound.
    gaps <- summarise_aerp_dose_gap(aerp_tbbl, schedule_tbbl) %>%
        select(subject, treatment, gap_days) %>%
        tidyr::pivot_wider(names_from = treatment, values_from = gap_days,
                           names_glue = "{treatment}_gap_days")
    summarise_keto_vs_placebo(aerp_tbbl) %>%
        left_join(gaps, by = "subject")
}

make_event_timeline <- function(aerp_data, schedule_tbbl) {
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
    dose_events <- schedule_tbbl %>%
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
        test_differences(alpha = 0.05) %>%
        print()
    aerp_data_$aerp %>%
        test_conversion(alpha = 0.05) %>%
        print()
    aerp_data_$aerp %>%
        test_conversion_keto_only(alpha = 0.05) %>%
        print()
    schedule_fpath <- here::here(
        "output_data", "timeseries_analysis", "data", "summary_by_subject_and_treatment.tsv"
    )
    if (file.exists(schedule_fpath)) {
        schedule_tbbl_ <- read_data(schedule_fpath)
        aerp_data_$aerp %>%
            summarise_within_horse_evidence(schedule_tbbl_) %>%
            print()
        make_event_timeline(aerp_data_, schedule_tbbl_) %>% print()
    }
}

._interactive_testing()
