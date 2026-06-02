here::i_am("data_analysis.R")
library(tidyverse)
library(nlme)

variables_of_interest <- c("AFCL  (ms)", "Syst BP", "Dias BP", "MAP", "PP", "Adem freq", "Hart freq")
variables_of_interest <- setNames(variables_of_interest, variables_of_interest)

read_data <- function(fpath) {
    suppressMessages(read_tsv(fpath, show_col_types = FALSE))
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

#' Create a "long" form dataset with only valid entries for each measurement (e.g. "AFCL  (ms)").
#' I.e. all measurements of interest are collapsed into a single column.
#' A second column is added to indicate which measurement is applicable.
#'
#' The output of this function can be used for modelling and plotting,
#' using the same logic for each measurement (e.i. "AFCL  (ms)", "Syst BP", ...).
cleanup_filter_and_transform_data <- function(sanitized_data, time_limit_hours) {
    map_dfr(variables_of_interest, function(variable_of_interest) {
        sanitized_data %>%
            select(subject, treatment, time, treatment_timedelta, last_dose_timedelta, measurement = all_of(variable_of_interest)) %>%
            mutate(
                # keep only rows where both the measurement and precise timestamp is available
                has_sane_data = !is.na(treatment) & is.finite(treatment_timedelta) & is.finite(measurement),
                # and only the data points inside the relevant time window
                in_time_window = abs(treatment_timedelta) <= lubridate::duration(time_limit_hours, units = "hour"),
                # or the specific timepoints where a dose is given
                at_dosage_time = last_dose_timedelta == 0,
                # keep valid data in time window, but doseage timepoint is always included
                keep = (has_sane_data & in_time_window) | at_dosage_time,
            ) %>%
            filter(keep) %>%
            select(-has_sane_data, -in_time_window, -at_dosage_time, -keep) %>%
            # encode variables for applying modelling and plotting
            mutate(
                # treat subject as discrete variable
                subject = factor(subject),
                # create dummy variables for treatment history
                treatment_applied = as.numeric(treatment_timedelta > 0),
                treatment_a_applied = ifelse(treatment == "A" & treatment_applied > 0, 1, 0),
                treatment_b_applied = ifelse(treatment == "B" & treatment_applied > 0, 1, 0),
            ) %>%
            mutate(
                # create dummy variables for treatment history,
                # specifically to model short time window after dose application
                shock = 60 <= last_dose_timedelta & last_dose_timedelta <= 240,
                shock = as.numeric(replace_na(shock, FALSE)),
                shock_a = as.numeric(treatment_a_applied & shock),
                shock_b = as.numeric(treatment_b_applied & shock),
            ) %>%
            mutate(
                # create discrete variable for every subject x treatment combination
                run = fct_inorder(str_c(subject, treatment, sep = "."))
            ) %>%
            group_by(subject) %>%
            mutate(time_minute = as.double(time - min(time)) / 60) %>%
            mutate(measurement_name = variable_of_interest) %>%
            ungroup()
    }) %>%
        arrange(subject, time) %>%
        select(
            subject, treatment, run,
            time, treatment_timedelta, last_dose_timedelta,
            measurement, measurement_name,
            everything()
        )
}


first_dose_timedelta_str <- "time before/after first dose"
treatment_colors <- c("A" = "#00BFC4", "B" = "#F8766D")

plot_variable_of_subject <- function(clean_longform_data, x_limits = NULL, y_limits = NULL) {
    # assert single subject and single measurement
    variable_of_interest <- unique(clean_longform_data$measurement_name)
    if (length(variable_of_interest) != 1) {
        stop("measurement variable must be unique", variable_of_interest)
    }
    subject <- unique(clean_longform_data$subject)
    if (length(subject) != 1) {
        stop("subject must be unique", subject)
    }

    # Make sure for this subject specifically that the factor levels
    # are in chronological order.
    # Note that this is impossible across subjects,
    # i.e. this is just for displaying legend names chronologically during plotting.
    clean_longform_data <- clean_longform_data %>%
        mutate(treatment_fct = fct_reorder(treatment, time))

    # create a guide for the legend labels
    time_of_first_treatment <- clean_longform_data %>%
        filter(treatment_timedelta == 0) %>%
        mutate(
            time_str = format(time, format = "%Y-%m-%d %H:%M:%S"),
            label = glue::glue("{treatment}: {time_str}")
        )
    legend_labels <- setNames(time_of_first_treatment$label, time_of_first_treatment$treatment)

    # create a dataset for drawing vertical lines on each dose application
    time_of_treatment_data <- clean_longform_data %>%
        filter(last_dose_timedelta == 0) %>%
        arrange(treatment_fct, treatment_timedelta)

    # create empty base plot, no layers yet
    p <- ggplot(
        aes(x = treatment_timedelta, colour = treatment_fct),
        # the filter below is because some horses don't have a measurement at time 0
        data = clean_longform_data %>% filter(is.finite(measurement))
    )

    # draw line and C.I. if model predictions are available
    if ("Estimate" %in% colnames(clean_longform_data)) {
        tbbl_bands <- clean_longform_data %>%
            filter(!is.na("Estimate")) %>%
            mutate(
                # prevent artifical linear slopes created by ggplot interpolation,
                # these do not exist in the model and are purely a visualization artifact
                pred_group = fct_inorder(as.character(consecutive_id(Estimate))),
            )
        p <- p +
            geom_ribbon(aes(ymin = `Q2.5`, ymax = `Q97.5`, fill = treatment_fct, group = pred_group),
                data = tbbl_bands, alpha = 0.3, color = NA
            ) +
            geom_line(aes(y = Estimate, group = pred_group), data = tbbl_bands) +
            scale_fill_manual(values = treatment_colors, labels = legend_labels, name = "treatment")
    }

    p <- p +
        # draw solid vertical line on each dose
        geom_vline(
            aes(xintercept = treatment_timedelta, colour = treatment_fct),
            data = time_of_treatment_data,
            show.legend = FALSE
        ) +
        # draw dashed vertical line only for "A"
        # if "A" and "B" are both applied at the same time point (on another day of course), then
        # - the dashed line colour for "A" draw on top of the solid "B",
        #   resulting in a two-color dashed line.
        # - the solid lines for "B" remain unaffected.
        # - the dashed lines for "A" draw on top of the solid lines for "A",
        #   which has no visual effect due to having the same color.
        geom_vline(
            aes(xintercept = treatment_timedelta, colour = treatment_fct),
            data = time_of_treatment_data %>% filter(treatment == "A"),
            linetype = "44",
            show.legend = FALSE
        ) +
        geom_point(aes(y = measurement)) +
        scale_color_manual(values = treatment_colors, labels = legend_labels, name = "treatment") +
        scale_x_time(limits = x_limits) +
        scale_y_continuous() +
        coord_cartesian(ylim = y_limits) +
        xlab(first_dose_timedelta_str)
    p
}

plot_variable_across_subjects <- function(clean_longform_data, title_space = 0.02) {
    # assert single measurement
    variable_of_interest <- unique(clean_longform_data$measurement_name)
    if (length(variable_of_interest) != 1) {
        stop("measurement variable must be unique", variable_of_interest)
    }

    x_limits <- c(
        lubridate::duration(min(clean_longform_data$treatment_timedelta, na.rm = TRUE)),
        lubridate::duration(max(clean_longform_data$treatment_timedelta, na.rm = TRUE))
    )
    y_limits <- c(
        min(clean_longform_data$measurement, na.rm = TRUE),
        max(clean_longform_data$measurement, na.rm = TRUE)
    )
    plot_list <- clean_longform_data %>%
        group_by(subject) %>%
        group_map(function(subject_data, grp_vars) {
            plot_variable_of_subject(
                subject_data,
                x_limits = x_limits, y_limits = y_limits
            ) +
                annotate("text",
                    x = Inf, y = Inf,
                    hjust = 1.0, vjust = 1.5,
                    label = glue::glue("{grp_vars$subject} "),
                ) +
                theme(
                    axis.title.x = element_blank(),
                    axis.title.y = element_blank()
                )
        }, .keep = TRUE)
    facets_plot <- cowplot::plot_grid(plotlist = plot_list, ncol = 1, align = "h")
    figure <- cowplot::ggdraw() +
        cowplot::draw_plot(
            facets_plot,
            x = title_space, y = title_space,
            width = 1 - title_space, height = 1 - title_space
        ) +
        cowplot::draw_label(variable_of_interest, x = title_space / 2, y = 0.5, angle = 90, vjust = 1, hjust = 0.5, size = 10) +
        cowplot::draw_label(first_dose_timedelta_str, x = 0.4, y = title_space / 2, vjust = 0, hjust = 0.5, size = 10)
    figure
}

build_model <- function(clean_longform_data) {
    # assert single measurement
    variable_of_interest <- unique(clean_longform_data$measurement_name)
    if (length(variable_of_interest) != 1) {
        stop("measurement variable must be unique", variable_of_interest)
    }

    clean_longform_data_nona <- clean_longform_data %>%
        filter(is.finite(measurement))

    # model difference between
    # - treatment A and intercept
    # - treatment B and intercept
    model1_full <- nlme::lme(
        measurement ~ 1 + treatment_a_applied + treatment_b_applied +
            shock_a + shock_b,
        random = list(subject = ~ treatment_a_applied + treatment_b_applied - 1, run = ~1),
        correlation = nlme::corCAR1(0.3, ~ time_minute | subject / run),
        data = nlme::groupedData(measurement ~ 1 | subject, as.data.frame(clean_longform_data_nona)),
        control = nlme::lmeControl(opt = "optim") # convergence failure with default optimizer
    )

    # model difference between
    # - any treatment and intercept
    # - treatment A and B
    clean_longform_data_renamed_vars <- clean_longform_data_nona %>% rename(
        treatment_b_versus_a = treatment_b_applied,
        shock_b_versus_a = shock_b,
    )
    model2_full <- nlme::lme(
        measurement ~ 1 + treatment_applied + treatment_b_versus_a +
            shock + shock_b_versus_a,
        random = list(subject = ~ treatment_applied + treatment_b_versus_a - 1, run = ~1),
        correlation = nlme::corCAR1(0.3, ~ time_minute | subject / run),
        data = nlme::groupedData(measurement ~ 1 | subject, as.data.frame(clean_longform_data_renamed_vars)),
        control = nlme::lmeControl(opt = "optim") # convergence failure with default optimizer
    )

    # Both models above are equivalent,
    # i.e. they predict the same values and confidence intervals.
    # But by specifying the model differently,
    # we can get a direct estimate of the difference between treatment A and B.
    # For completeness, we save a reference to both models,
    # but except for treatment_b_versus_a and shock_b_versus_a, both models are numerically identical.

    tbbl1 <- as_tibble(rownames_to_column(as.data.frame(coef(summary(model1_full))), var = "coefficient")) %>%
        mutate(model = "1")

    tbbl2 <- as_tibble(rownames_to_column(as.data.frame(coef(summary(model2_full))), var = "coefficient")) %>%
        mutate(model = "2")
    tbbl <- bind_rows(tbbl1, tbbl2)
    tbbl <- tbbl %>%
        mutate(measurement_name = variable_of_interest) %>%
        select(measurement_name, model, everything())
    list(model1 = model1_full, model2 = model2_full, data = tbbl)
}

plot_model <- function(clean_longform_data, model, title_space = 0.02) {
    # assert single measurement
    variable_of_interest <- unique(clean_longform_data$measurement_name)
    if (length(variable_of_interest) != 1) {
        stop("measurement variable must be unique", variable_of_interest)
    }

    preds_tmp <- nlraa::predict_nlme(model, interval = "conf", plevel = 2)
    preds_tmp <- bind_cols(
        time = model$data$time,
        as_tibble(preds_tmp)
    )
    expanded_data <- clean_longform_data %>%
        left_join(preds_tmp, by = "time")
    figure <- plot_variable_across_subjects(expanded_data, title_space = title_space)
    figure
}

._report_mode <- function() {
    if (!exists("REPORT_MODE")) {
        REPORT_MODE <<- FALSE
    }
    REPORT_MODE
}

._interactive_testing <- function() {
    # don't run interactive testing when building the HTML report
    if (._report_mode()) {
        return
    }

    raw_data_ <- read_data(here::here("input_data/raw_data.tsv"))
    sanitized_data_wide_ <- sanitize_data(raw_data_)
    cleaned_data_long_ <- cleanup_filter_and_transform_data(sanitized_data_wide_, time_limit_hours = 24)
    # plot_variable_of_subject(
    #     cleaned_data_long_ %>% filter(subject == "Ilon", measurement_name == variables_of_interest[1])
    # )
    # plot_variable_across_subjects(
    #     cleaned_data_long_ %>% filter(measurement_name == variables_of_interest[1])
    # )
    data_subset <- cleaned_data_long_ %>%
        filter(measurement_name == variables_of_interest[1])
    result <- build_model(data_subset %>% filter(is.finite(measurement)))
    figure1 <- plot_model(data_subset, result$model1)
}

._interactive_testing()
