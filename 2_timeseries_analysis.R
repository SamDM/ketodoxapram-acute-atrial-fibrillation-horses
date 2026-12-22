here::i_am("2_timeseries_analysis.R")
library(tidyverse)
library(nlme)

source(here::here("1_sanitize_data.R"))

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
                keep = (has_sane_data | at_dosage_time) & in_time_window,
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
# display-only names for figures; underlying "A"/"B" treatment codes are left untouched everywhere else
treatment_display_names <- c("A" = "placebo", "B" = "ketodoxapram")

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
            label = glue::glue("{treatment_display_names[treatment]} \n{time_str}")
        )
    legend_labels <- setNames(time_of_first_treatment$label, time_of_first_treatment$treatment)

    # create a dataset for drawing vertical lines on each dose application
    time_of_treatment_data <- clean_longform_data %>%
        filter(last_dose_timedelta == 0) %>%
        arrange(treatment, treatment_timedelta)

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
        xlab(first_dose_timedelta_str) +
        # tighten the "\n" line break within a legend label, but add extra space between
        # the two treatment entries themselves, so they remain visually distinct
        theme(
            legend.text = element_text(lineheight = 0.85),
            legend.key.spacing.y = unit(0.6, "lines")
        )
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
                    label = glue::glue("{horse_numbers[[as.character(grp_vars$subject)]]} "),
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
        cowplot::draw_label(
            variable_display_names_figure[[variable_of_interest]],
            x = title_space / 2, y = 0.5, angle = 90, vjust = 1, hjust = 0.5, size = 10
        ) +
        cowplot::draw_label(first_dose_timedelta_str, x = 0.4, y = title_space / 2, vjust = 0, hjust = 0.5, size = 10)
    figure
}

#' Diagnostic check, independent of the main models: was the pre-dose baseline level
#' the same in the placebo period and in the ketodoxapram period, within a horse?
#'
#' This exists because the cross-over design intends the two periods of a horse to be
#' comparable apart from the treatment itself. It is a property of the *design*, not a
#' treatment effect, so it is deliberately NOT estimated inside the main models: there,
#' a per-period baseline shift within a horse is absorbed by the random intercept
#' `b_{I, h_i, t_i}` (the `run = ~1` random effect). Adding a population-level baseline
#' term to the main models would change every reported coefficient and every
#' Bonferroni-corrected p-value, so the question is answered here on baseline data only.
#'
#' Only measurements strictly before the first dose (`treatment_timedelta < 0`) are used.
#' Two independent tests are reported per variable:
#'  - a mixed model on the individual baseline measurements, with a random intercept per
#'    horse AND per session (`~ 1 | subject / run`) and the same CAR(1) residual
#'    correlation as the main models, and
#'  - a paired t-test on the per-horse baseline means, reported as a sanity check.
#'
#' The session-level random intercept is essential, not optional. The quantity being
#' tested is itself a per-session offset, and there are only 11 sessions (6 horses on
#' ketodoxapram, 5 on placebo). Without `run` in the random structure the contrast is
#' tested against *within-session* residual variance, which claims ~103 residual degrees
#' of freedom for a contrast that has 4; that inflates significance by roughly an order
#' of magnitude. Note this is not a question of whether CAR(1) is adequate: at the ~1
#' minute spacing of the baseline measurements the estimated phi is only 0.06-0.49 for
#' every variable except respiratory rate, so autocorrelation absorbs little. It is a
#' question of which variance the contrast is judged against.
#'
#' With `run` included, the mixed model and the paired t-test both test at session level
#' and both report 4 degrees of freedom, so they agree closely by construction. The
#' paired test needs no assumption about the within-period correlation at all: it
#' collapses each session to one mean and takes its standard error from the between-horse
#' spread of the 5 differences, so however noisy a session mean is, that noise is already
#' reflected in the interval.
compare_baselines <- function(clean_longform_data, alpha = 0.05) {
    baseline_data <- clean_longform_data %>%
        filter(is.finite(measurement), treatment_timedelta < 0) %>%
        # drop unused run levels, so the session-level random effect has exactly the
        # 11 levels that actually have baseline data
        mutate(run = droplevels(run))

    variables <- unique(baseline_data$measurement_name)

    # per-horse baseline means, used for the paired test and for the per-horse table
    per_subject <- baseline_data %>%
        group_by(measurement_name, subject, treatment) %>%
        summarise(n = n(), mean = mean(measurement), .groups = "drop")

    per_subject_wide <- per_subject %>%
        select(-n) %>%
        pivot_wider(names_from = treatment, values_from = mean) %>%
        mutate(difference = B - A) %>%
        rename(placebo = A, ketodoxapram = B)

    tests <- map_dfr(variables, function(variable_of_interest) {
        data_subset <- baseline_data %>%
            filter(measurement_name == variable_of_interest) %>%
            as.data.frame()

        model <- nlme::lme(
            measurement ~ treatment,
            # the session (`run`) level is what the contrast lives at: see note above
            random = ~ 1 | subject / run,
            correlation = nlme::corCAR1(0.3, ~ time_minute | subject / run),
            data = data_subset,
            control = nlme::lmeControl(opt = "optim") # as in the main models
        )
        tTable <- summary(model)$tTable
        model_ci <- intervals(model, level = 1 - alpha, which = "fixed")$fixed["treatmentB", ]

        # paired t-test on the per-horse baseline means; only horses with both periods
        paired_data <- per_subject_wide %>%
            filter(measurement_name == variable_of_interest, !is.na(placebo), !is.na(ketodoxapram))
        paired_test <- t.test(
            paired_data$ketodoxapram, paired_data$placebo,
            paired = TRUE, conf.level = 1 - alpha # same level as the model CI
        )

        # one row per test, so the rendered table says plainly which number came from
        # which test rather than leaving the reader to infer it from column names
        tibble::tribble(
            ~test, ~n, ~estimate, ~lower, ~upper, ~df, ~`p-value`,
            "mixed model (baseline measurements)",
            nrow(data_subset),
            tTable["treatmentB", "Value"],
            model_ci[["lower"]],
            model_ci[["upper"]],
            tTable["treatmentB", "DF"],
            tTable["treatmentB", "p-value"],
            "paired t-test (per-horse means)",
            nrow(paired_data),
            unname(paired_test$estimate),
            paired_test$conf.int[[1]],
            paired_test$conf.int[[2]],
            unname(paired_test$parameter),
            paired_test$p.value
        ) %>%
            mutate(measurement_name = variable_of_interest, .before = 1)
    })

    list(per_subject = per_subject_wide, tests = tests)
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

add_confidence_intervals <- function(result, alpha) {
    lower_ci_name <- sprintf("%.2g%% CI lower", 100 * (1 - alpha))
    upper_ci_name <- sprintf("%.2g%% CI upper", 100 * (1 - alpha))

    get_ci <- function(model, model_id) {
        intervals(model, level = 1 - alpha, which = "fixed")$fixed |>
            as.data.frame() |>
            rownames_to_column("coefficient") |>
            as_tibble() |>
            mutate(model = model_id) |>
            select(-`est.`) |> # estimate already present in result$data
            rename(!!lower_ci_name := lower, !!upper_ci_name := upper)
    }

    ci_tbbl <- bind_rows(
        get_ci(result$model1, "1"),
        get_ci(result$model2, "2")
    )

    result$data <- result$data |>
        left_join(ci_tbbl, by = c("coefficient", "model")) |>
        relocate(!!lower_ci_name, !!upper_ci_name, .after = `Std.Error`)

    result
}

compute_contrast_cis <- function(model, contrasts, alpha) {
    # contrasts: named list of numeric vectors, each named to match names(fixef(model)).
    fixed_effects <- nlme::fixef(model)
    vcov_matrix <- vcov(model)
    df <- summary(model)$tTable[1, "DF"] # constant across fixed-effect rows for this model
    t_crit <- qt(1 - alpha / 2, df)

    map_dfr(names(contrasts), function(label) {
        c_vec <- contrasts[[label]][names(fixed_effects)]
        # c_vec picks out which coefficients to sum (e.g. Intercept + treatment_a_applied),
        # so this is just the weighted sum c'beta_hat for those coefficients.
        estimate <- as.numeric(t(c_vec) %*% fixed_effects)
        # Var(c'beta_hat) = c' V c (variance of a linear combination, in matrix form),
        # which expands to sum(Var(beta_i)) + 2*sum(Cov(beta_i, beta_j)) over the picked terms.
        # Using this instead of summing individual Std.Errors correctly accounts for the
        # covariance between coefficients (they are not independent here).
        se <- as.numeric(sqrt(t(c_vec) %*% vcov_matrix %*% c_vec))
        tibble(
            contrast = label,
            estimate = estimate,
            lower = estimate - t_crit * se,
            upper = estimate + t_crit * se
        )
    })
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

# Star tiers for significance brackets, capped at 3 stars to keep the figure readable.
# The first tier (0.002) sits just above the Bonferroni-corrected threshold used to decide
# whether a bracket is drawn at all (currently 0.05/30 =~ 0.00167, see coef_tbbls$mtc in the
# Rmd), so every displayed bracket is guaranteed to earn at least one star.
significance_stars <- function(p_value) {
    dplyr::case_when(
        p_value < 0.00001 ~ "***",
        p_value < 0.0001 ~ "**",
        p_value < 0.002 ~ "*",
        TRUE ~ ""
    )
}

# Draws one significance bracket (two ticks + a connecting bar) either above (direction = "above")
# or below (direction = "below") the whiskers, with significance stars centered on the bar.
add_significance_bracket <- function(figure, x1, x2, y, p_value, direction, tick_height) {
    tick_sign <- if (direction == "above") -1 else 1
    label_sign <- -tick_sign # label sits on the side away from the data
    label_vjust <- if (direction == "above") 0 else 1
    label_offset <- 0.4 * tick_height
    figure +
        annotate("segment", x = x1, xend = x1, y = y, yend = y + tick_sign * tick_height) +
        annotate("segment", x = x2, xend = x2, y = y, yend = y + tick_sign * tick_height) +
        annotate("segment", x = x1, xend = x2, y = y, yend = y) +
        annotate("text", x = (x1 + x2) / 2, y = y + label_sign * label_offset, label = significance_stars(p_value), vjust = label_vjust)
}

# Stacks a set of same-direction brackets above/below the data: narrower (smaller x-span)
# brackets are placed closer to the data, wider ones further out, so nested brackets
# (e.g. baseline-vs-sustained spanning a shock-vs-sustained bracket) don't overlap.
add_significance_brackets <- function(figure, brackets, direction, y_start, step, tick_height) {
    brackets <- brackets %>%
        filter(direction == !!direction) %>%
        mutate(span = abs(x2 - x1)) %>%
        arrange(span)
    sign <- if (direction == "above") 1 else -1
    for (i in seq_len(nrow(brackets))) {
        row <- brackets[i, ]
        y <- y_start + sign * (i - 1) * step
        figure <- add_significance_bracket(figure, row$x1, row$x2, y, row$p_value, direction, tick_height)
    }
    figure
}

# Requires model1-style fixed effects (Intercept), treatment_a_applied, treatment_b_applied,
# shock_a, shock_b) for the point estimates/CIs, and model2's treatment_b_versus_a coefficient
# for the A-vs-B significance bracket (model1 has no single coefficient for that comparison).
plot_expected_values <- function(clean_longform_data, model1, model2, alpha = 0.05, significance_threshold = 0.05) {
    # assert single measurement
    variable_of_interest <- unique(clean_longform_data$measurement_name)
    if (length(variable_of_interest) != 1) {
        stop("measurement variable must be unique", variable_of_interest)
    }

    coef_names <- names(nlme::fixef(model1))
    zero_vec <- setNames(rep(0, length(coef_names)), coef_names)
    make_contrast <- function(...) {
        v <- zero_vec
        v[c("(Intercept)", ...)] <- 1
        v
    }

    contrast_specs <- tibble::tribble(
        ~contrast, ~treatment_group,
        "baseline", "Baseline",
        "treat. A\nshort term", "A",
        "treat. A\nsustained", "A",
        "treat. B\nshort term", "B",
        "treat. B\nsustained", "B",
    )
    contrasts <- list(
        "baseline" = make_contrast(),
        "treat. A\nshort term" = make_contrast("treatment_a_applied", "shock_a"),
        "treat. A\nsustained" = make_contrast("treatment_a_applied"),
        "treat. B\nshort term" = make_contrast("treatment_b_applied", "shock_b"),
        "treat. B\nsustained" = make_contrast("treatment_b_applied")
    )
    # display-only labels for the figure's x-axis; the internal "contrast" keys
    # (used for lookups elsewhere in this function) are left untouched
    contrast_display_labels <- c(
        "baseline" = "baseline",
        "treat. A\nshort term" = "placebo\nshort term\n(4 min)",
        "treat. A\nsustained" = "placebo\nlong term\n(20 min)",
        "treat. B\nshort term" = "ketodoxapram\nshort term\n(4 min)",
        "treat. B\nsustained" = "ketodoxapram\nlong term\n(20 min)"
    )

    ci_tbbl <- compute_contrast_cis(model1, contrasts, alpha) %>%
        left_join(contrast_specs, by = "contrast") %>%
        mutate(contrast = factor(contrast, levels = contrast_specs$contrast))

    # Combined (short term + long term) effect, i.e. the deviation from baseline during
    # the short-term window, without the intercept (unlike the "short term" contrast above,
    # which is an absolute expected value used for the figure). Reported in `data` only,
    # so it does not affect the figure.
    combined_contrasts <- list(
        "treat. A combined effect" = replace(zero_vec, c("treatment_a_applied", "shock_a"), 1),
        "treat. B combined effect" = replace(zero_vec, c("treatment_b_applied", "shock_b"), 1)
    )
    combined_ci_tbbl <- compute_contrast_cis(model1, combined_contrasts, alpha) %>%
        mutate(
            treatment_group = c("treat. A combined effect" = "A", "treat. B combined effect" = "B")[contrast],
            measurement_name = variable_display_names[[variable_of_interest]]
        ) %>%
        select(measurement_name, contrast, treatment_group, estimate, lower, upper)

    point_colors <- c("Baseline" = "black", treatment_colors)
    y_range <- diff(range(c(ci_tbbl$lower, ci_tbbl$upper)))
    ci_label_offset <- 0.02 * y_range
    estimate_label_offset <- 0.06 * y_range
    panel_grey <- "grey92" # ggplot2's default panel.background fill

    figure <- ggplot(ci_tbbl, aes(x = contrast, y = estimate, ymin = lower, ymax = upper, color = treatment_group)) +
        geom_errorbar(width = 0.2) +
        geom_point() +
        # report each whisker's own CI bounds in the gap between it and the bracket area
        geom_text(aes(y = upper + ci_label_offset, label = round(upper)), vjust = 0, show.legend = FALSE) +
        geom_text(aes(y = lower - ci_label_offset, label = round(lower)), vjust = 1, show.legend = FALSE) +
        # expected value, centered just above its dot, overlapping the whisker;
        # a grey92 label background (matching the panel) keeps it readable over the line
        geom_label(aes(y = estimate + estimate_label_offset, label = round(estimate)),
            fill = panel_grey, linewidth = 0, show.legend = FALSE,
            label.padding = margin(0.0, 0.06, 0.0, 0.06, unit = "lines")
        ) +
        scale_color_manual(values = point_colors, guide = "none") +
        scale_x_discrete(labels = contrast_display_labels) +
        ylab(variable_display_names_figure[[variable_of_interest]]) +
        xlab(NULL)

    # Significance brackets: shock-vs-sustained and baseline-vs-sustained come from model1's
    # own coefficients (shock_a/shock_b and treatment_a_applied/treatment_b_applied
    # respectively); the sustained A-vs-B comparison comes from model2's treatment_b_versus_a,
    # since model1 has no single coefficient for that difference.
    tTable1 <- summary(model1)$tTable
    tTable2 <- summary(model2)$tTable
    x_pos <- setNames(seq_along(levels(ci_tbbl$contrast)), levels(ci_tbbl$contrast))
    brackets <- tibble::tribble(
        ~x1, ~x2, ~p_value, ~direction,
        x_pos[["baseline"]], x_pos[["treat. A\nsustained"]], tTable1["treatment_a_applied", "p-value"], "above",
        x_pos[["treat. A\nshort term"]], x_pos[["treat. A\nsustained"]], tTable1["shock_a", "p-value"], "above",
        x_pos[["baseline"]], x_pos[["treat. B\nsustained"]], tTable1["treatment_b_applied", "p-value"], "above",
        x_pos[["treat. B\nshort term"]], x_pos[["treat. B\nsustained"]], tTable1["shock_b", "p-value"], "above",
        x_pos[["treat. A\nsustained"]], x_pos[["treat. B\nsustained"]], tTable2["treatment_b_versus_a", "p-value"], "below",
    ) %>%
        filter(p_value < significance_threshold)

    tick_height <- 0.03 * y_range
    step <- 0.08 * y_range
    # extra clearance so the first bracket doesn't collide with the CI value labels
    base_margin <- ci_label_offset + 0.08 * y_range
    figure <- figure %>%
        add_significance_brackets(brackets, "above", max(ci_tbbl$upper) + base_margin, step, tick_height) %>%
        add_significance_brackets(brackets, "below", min(ci_tbbl$lower) - base_margin, step, tick_height)

    list(
        figure = figure,
        data = bind_rows(
            ci_tbbl %>%
                mutate(
                    # apply the same display renames as the figure's axis labels
                    measurement_name = variable_display_names[[variable_of_interest]],
                    # drop the line break used for the plot's two-line x-axis labels, and
                    # apply the same "sustained" -> "long term" display rename as the figure
                    contrast = str_replace(as.character(contrast), "\n", " "),
                    contrast = str_replace(contrast, "sustained", "long term")
                ) %>%
                select(measurement_name, contrast, treatment_group, estimate, lower, upper),
            combined_ci_tbbl
        )
    )
}

# Builds model1/model2 and the expected-values plot for each of `variables`,
# then arranges them all in a 2-row cowplot grid, panels labelled A, B, C, ... (labels = "AUTO").
# Returns both the combined figure and the combined table of expected values/CIs behind it,
# so reviewers can recreate (or further inspect) the plot from the numbers alone.
plot_all_expected_values <- function(clean_longform_data, alpha = 0.05, significance_threshold = 0.05, variables = variables_of_interest) {
    results <- map(variables, function(variable_of_interest) {
        data_subset <- clean_longform_data |>
            filter(measurement_name == variable_of_interest, is.finite(measurement))
        result <- build_model(data_subset)
        plot_expected_values(data_subset, result$model1, result$model2, alpha, significance_threshold)
    })
    combined_figure <- cowplot::plot_grid(plotlist = map(results, "figure"), ncol = 2, labels = "AUTO")
    # explicit white background (as part of the plot itself, not just the device),
    # since the empty grid cell (7 plots in a 2x4 grid) would otherwise render transparent
    combined_figure <- cowplot::ggdraw(combined_figure) +
        theme(plot.background = element_rect(fill = "white", colour = NA))
    list(
        figure = combined_figure,
        data = bind_rows(map(results, "data"))
    )
}

._interactive_testing <- function() {
    # don't run interactive testing when building the HTML report
    if (._report_mode()) {
        return()
    }

    raw_data_ <- read_data(here::here("input_data/timeseries_data.tsv"))
    sanitized_data_wide_ <- sanitize_data(raw_data_)
    cleaned_data_long_ <- cleanup_filter_and_transform_data(sanitized_data_wide_, time_limit_hours = 24)
    variable_of_interest <- variables_of_interest[1]

    # plot_variable_of_subject(
    #     cleaned_data_long_ %>% filter(subject == "Ilon", measurement_name == variables_of_interest[1])
    # )
    # plot_variable_across_subjects(
    #     cleaned_data_long_ %>% filter(measurement_name == variables_of_interest[1])
    # )
    data_subset <- cleaned_data_long_ %>%
        filter(measurement_name == variable_of_interest)
    result <- build_model(data_subset %>% filter(is.finite(measurement)))
    # result <- add_confidence_intervals(result, 0.05)
    # plot_model(data_subset, result$model1)
    print(plot_expected_values(data_subset, result$model1, result$model2)$figure)
    all_expected_values <- plot_all_expected_values(cleaned_data_long_)
    print(all_expected_values$figure)
}

._interactive_testing()
