here::i_am("script.R")
library(tidyverse)
options(width = Sys.getenv("COLUMNS"))


read_data <- function() {
    raw_data <- read_tsv("raw_data.tsv", show_col_types = FALSE)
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
        ungroup()
}

first_dose_timedelta_str <- "time before/after first dose"
treatment_colors <- c("A" = "#00BFC4", "B" = "#F8766D")

plot_subject <- function(subject_data, column, x_limits = NULL, y_limits = NULL, vline_jitter = 15) {
    time_of_first_treatment <- subject_data %>%
        filter(treatment_timedelta == 0) %>%
        mutate(
            time_str = format(time, format = "%Y-%m-%d %H:%M:%S"),
            label = glue::glue("{treatment}: {time_str}")
        )
    time_of_treatment_data <- subject_data %>%
        filter(`Tijdstip Fysio. P.` == -1) %>%
        arrange(treatment, treatment_timedelta)
    legend_labels <- setNames(time_of_first_treatment$label, time_of_first_treatment$treatment)
    subject_data %>%
        mutate(treatment = fct_reorder(treatment, time)) %>%
        ggplot(aes(x = treatment_timedelta, colour = treatment)) +
        geom_vline(
            aes(xintercept = treatment_timedelta, colour = treatment),
            data = time_of_treatment_data,
            show.legend = FALSE
        ) +
        geom_vline(
            aes(xintercept = treatment_timedelta, colour = treatment),
            data = time_of_treatment_data %>% filter(treatment == "A"),
            linetype = "44",
            show.legend = FALSE
        ) +
        geom_point(aes(y = {{ column }})) +
        scale_color_manual(values = treatment_colors, labels = legend_labels) +
        scale_x_time(limits = x_limits) +
        scale_y_continuous(limits = y_limits) +
        xlab(first_dose_timedelta_str)
}

plot_data <- function(completed_data, column, time_limit_hours = 1, title_space = 0.05) {
    filtered_data <- completed_data %>%
        filter(!is.na(time_hm)) %>%
        filter(abs(treatment_timedelta) < lubridate::duration(time_limit_hours, units = "hour"))
    x_limits <- c(
        lubridate::duration(min(filtered_data$treatment_timedelta, na.rm = TRUE)),
        lubridate::duration(max(filtered_data$treatment_timedelta, na.rm = TRUE))
    )
    y_limits <- c(
        min(filtered_data[[column]], na.rm = TRUE),
        max(filtered_data[[column]], na.rm = TRUE)
    )
    plot_list <- filtered_data %>%
        group_by(subject) %>%
        group_map(function(subject_data, grp_vars) {
            plot_subject(subject_data, .data[[column]], x_limits = x_limits, y_limits = y_limits) +
                annotate("text",
                    x = Inf, y = Inf,
                    hjust = 1.0, vjust = 1.5,
                    label = glue::glue("{grp_vars$subject} "),
                ) +
                theme(
                    axis.title.x = element_blank(),
                    axis.title.y = element_blank()
                )
        })
    facets_plot <- cowplot::plot_grid(plotlist = plot_list, ncol = 1, align = "h")
    y_axis_name <- column
    cowplot::ggdraw() +
        cowplot::draw_plot(
            facets_plot,
            x = title_space, y = title_space,
            width = 1 - title_space, height = 1 - title_space
        ) +
        cowplot::draw_label(y_axis_name, x = title_space / 2, y = 0.5, angle = 90, vjust = 1, hjust = 0.5, size = 10) +
        cowplot::draw_label(first_dose_timedelta_str, x = 0.4, y = title_space / 2, vjust = 0, hjust = 0.5, size = 10)
}

timeseries_columns <- c("AFCL  (ms)", "Syst BP", "Dias BP", "MAP", "PP", "Adem freq", "Hart freq")
out_dpath <- here::here("output_data")
dir.create(out_dpath, showWarnings = FALSE, recursive = TRUE)

plot_all_timeseries <- function(completed_data, time_limit_hours = 24, title_space = 0.02) {
    completed_data <- completed_data %>%
        filter(!if_all(all_of(timeseries_columns), is.na))
    map(timeseries_columns, function(timeseries_column) {
        plot <- plot_data(completed_data, timeseries_column, time_limit_hours, title_space)
        ggsave(glue::glue("{out_dpath}/plot_{timeseries_column}.png"), plot, width = 10, height = 12, bg = "white")
    })
}

get_dataset_for <- function(completed_data, column, time_limit_hours = 24) {
    completed_data %>%
        select(subject, treatment, time, treatment_timedelta, last_dose_timedelta, measurement = all_of(column)) %>%
        filter(!if_any(c(treatment, treatment_timedelta, measurement), is.na)) %>%
        filter(abs(treatment_timedelta) < lubridate::duration(time_limit_hours, units = "hour")) %>%
        mutate(
            subject = as_factor(subject),
            treatment_a_applied = ifelse(treatment == "A" & treatment_timedelta > 0, 1, 0),
            treatment_b_applied = ifelse(treatment == "B" & treatment_timedelta > 0, 1, 0),
        ) %>%
        group_by(subject) %>%
        mutate(time_minute = as.double(time - min(time)) / 60) %>%
        ungroup()
}

completed_data <- read_data()
# plot_data(completed_data, column = timeseries_columns[1])
# plot_all_timeseries(completed_data)

syst_bp_data <- get_dataset_for(completed_data, column = "Syst BP")
# nlme::groupedData(syst_bp_data)
my_model <- nlme::lme(measurement ~ 1, data = nlme::groupedData(measurement ~ 1 | subject, syst_bp_data))
my_model <- nlme::lme(
    measurement ~ 1 + treatment_a_applied + treatment_b_applied,
    random = ~ 1 | subject,
    data = nlme::groupedData(measurement ~ 1 | subject, syst_bp_data)
)
my_model <- nlme::lme(
    measurement ~ 1 + treatment_a_applied + treatment_b_applied,
    random = ~ 1 | subject,
    correlation = nlme::corCAR1(0.1, ~ time_minute),
    data = nlme::groupedData(measurement ~ 1 | subject, as.data.frame(syst_bp_data)),
)

plot(my_model)
summary(my_model)
plot(nlme::intervals(my_model))
nlme::augPred(my_model)
predict(my_model)
predict(my_model, level=0)
predict(my_model, level=1)
predict(my_model, level=c(0, 1))
predict(my_model, level=c(0, 1), asList=True)
nlme::random.effects(my_model)
nlme::pre
# nlme::lme(travel ~ 1, )
# nlme::Rail
