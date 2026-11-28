################################################################################
#  PreLeisH CRA | 04 - Markov chain analysis of temporal stability of results
################################################################################
#
#  Manuscript : "The potential of whole blood interferon-gamma release assay to
#                detect Leishmania exposure in people living with HIV: results
#                from the Ethiopian PreLeisH cohort"
#  Repository : https://github.com/thaothypham/PreLeisH-CRA-IFNg-ALHIV
#  Author     : Thao-Thy Pham, Institute of Tropical Medicine Antwerp
#
#  PURPOSE
#  For each test (CRA IFN-g, IL-2, IP-10, Leish-DB, antigen- and antibody-based
#  Leish-DB components, and their combinations), a first-order Markov chain is
#  fitted to the sequence of POS/NEG results across consecutive visits. The
#  transition matrix gives the probability that a result stays the same or
#  switches at the next visit, conditional only on the current result.
#  This describes the temporal stability of each test RESULT; it does not model
#  changes in underlying infection status.
#
#  OUTPUTS (output/markov/)
#  a) Transition probability heatmaps (pastVL and AL-HIV; see note in Section 2)
#  b) Patient-level trajectory bar plots
#  c) Alluvial plots of POS/NEG states across visits + transition counts (.xlsx)
#
#  INPUT
#  Participant-level data are not included in this repository (see README).
#  Expected input: one Excel workbook with one sheet per study group
#  ("pastvl", "alhiv", "vlhiv"), one row per participant per visit.
#
#  Run from the repository root (e.g. open PreLeisH-CRA-IFNg-ALHIV.Rproj).
################################################################################


# === 0. SETUP =================================================================

library(markovchain)
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(readxl)
library(openxlsx)
library(ggplot2)
library(ggalluvial)
library(patchwork)
library(scales)

# --- Paths --------------------------------------------------------------------
data_dir <- "data"
out_dir  <- file.path("output", "markov")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

longitudinal_file <- file.path(
        data_dir,
        "260526_PreleisH WBA AS Longitudinal Groups_w CRA IFNg in ALHIV.xlsx"
)

# --- Analysis settings --------------------------------------------------------

# Follow-up visits (months after enrolment)
visits_followup <- c("M0", "M3", "M6", "M9", "M12", "M15", "M18", "M21", "M24")
visits_alluvial <- c("M3", "M6", "M9", "M12", "M15", "M18", "M21", "M24")

# VL-HIV: visits expressed as months before VL diagnosis (D0)
visits_vlhiv <- c("- M14", "- M9", "- M6", "- M4", "- M3", "- M2", "- M1", "D0")

# AL-HIV participants with current infection (positive urine KAtex and/or blood PCR)
subjid_alhiv_current <- c(45, 120, 123, 197, 389, 430, 205, 280)

# Trajectory classification (Section 2b):
#   FALSE = classify on the transition series, i.e. each participant's visits
#           EXCLUDING their last visit (behaviour used for the manuscript figures)
#   TRUE  = classify on all visits, including the last visit
INCLUDE_LAST_VISIT <- FALSE

# Tests analysed (column names after add_combined_results())
tests <- c(
        "ifng_result", "il2_result", "ip10_result",
        "ifng_il2_result", "ifng_ip10_result",
        "result_diagnostics", "agtest_result", "abtest_result",
        "DB_ifng_result", "DB_ifng_il2_result", "DB_ifng_ip10_result"
)

test_labels <- c(
        ifng_result         = "CRA IFN-\u03b3",
        il2_result          = "CRA IL-2",
        ip10_result         = "CRA IP-10",
        ifng_il2_result     = "CRA IFN-\u03b3 or IL-2",
        ifng_ip10_result    = "CRA IFN-\u03b3 or IP-10",
        result_diagnostics  = "Leish-DB",
        agtest_result       = "Antigen tests (KAtex or PCR)",
        abtest_result       = "Antibody tests (rK39-RDT, rK39-ELISA or DAT)",
        DB_ifng_result      = "Leish-DB or CRA IFN-\u03b3",
        DB_ifng_il2_result  = "Leish-DB or CRA IFN-\u03b3/IL-2",
        DB_ifng_ip10_result = "Leish-DB or CRA IFN-\u03b3/IP-10"
)

# Short marker codes used in alluvial outputs
marker_codes <- setNames(toupper(str_remove(tests, "_result$")), tests)
marker_codes["result_diagnostics"] <- "DB"

# Tests exported as individual figures
tests_of_interest <- c("ifng_result", "result_diagnostics", "DB_ifng_result")

state_palette <- c(POS = "steelblue", NEG = "firebrick", MISSING = "grey80")

trajectory_levels <- c(
        "Always POS", "Always NEG",
        "NEG \u2192 POS", "POS \u2192 NEG",
        "Multiple state transitions"
)

# --- Study groups -------------------------------------------------------------
# Heatmaps (population-level transition probabilities) are only produced for
# groups with enough transitions per visit pair; current AL-HIV (n = 8) and
# VL-HIV (n = 7) are too small.
groups <- list(
        pastvl = list(
                label = "pastVL", sheet = "pastvl", visit_col = "visit",
                visit_levels = visits_followup, alluvial_visits = visits_alluvial,
                subject_ids = NULL, heatmaps = TRUE, alluvial_width = 7
        ),
        alhiv = list(
                label = "AL-HIV", sheet = "alhiv", visit_col = "visit",
                visit_levels = visits_followup, alluvial_visits = visits_alluvial,
                subject_ids = NULL, heatmaps = TRUE, alluvial_width = 7
        ),
        alhiv_current = list(
                label = "Current AL-HIV", sheet = "alhiv", visit_col = "visit",
                visit_levels = visits_followup, alluvial_visits = visits_alluvial,
                subject_ids = subjid_alhiv_current, heatmaps = FALSE, alluvial_width = 7
        ),
        vlhiv = list(
                label = "VL-HIV", sheet = "vlhiv", visit_col = "new_visit_date",
                visit_levels = visits_vlhiv, alluvial_visits = visits_vlhiv,
                subject_ids = NULL, heatmaps = FALSE, alluvial_width = 6
        )
)


# === 1. FUNCTIONS =============================================================

# --- 1a. Data preparation -----------------------------------------------------

# Add combined-test results. A combination is POS if any component is POS.
add_combined_results <- function(df) {
        df %>%
                mutate(
                        ifng_il2_result  = if_else(ifng_result == "POS" | il2_result == "POS", "POS", "NEG"),
                        ifng_ip10_result = if_else(ifng_result == "POS" | ip10_result == "POS", "POS", "NEG"),
                        # antigen-based Leish-DB components: urine KAtex, blood PCR
                        agtest_result    = if_else(KATEXRES == "Positive" | LEISHRES1 == "Positive", "POS", "NEG"),
                        # antibody-based Leish-DB components: rK39-RDT, rK39-ELISA, DAT
                        abtest_result    = if_else(RK39RES == "Positive" | RK39RES1 == "Positive" |
                                                           DATSRES1 == "Positive", "POS", "NEG"),
                        DB_ifng_result      = if_else(result_diagnostics == "Positive" |
                                                              ifng_result == "POS", "POS", "NEG"),
                        DB_ifng_il2_result  = if_else(result_diagnostics == "Positive" |
                                                              ifng_result == "POS" | il2_result == "POS", "POS", "NEG"),
                        DB_ifng_ip10_result = if_else(result_diagnostics == "Positive" |
                                                              ifng_result == "POS" | ip10_result == "POS", "POS", "NEG"),
                        # harmonise Leish-DB coding with the other tests
                        result_diagnostics  = recode(result_diagnostics, Positive = "POS", Negative = "NEG")
                )
}

# Load one study group and standardise the visit column name to "visit"
load_group <- function(file, sheet, visit_col = "visit", subject_ids = NULL) {
        db <- read_excel(file, sheet = sheet)
        if (visit_col != "visit") {
                db <- db %>%
                        select(-any_of("visit")) %>%
                        rename(visit = all_of(visit_col))
        }
        if (!is.null(subject_ids)) {
                db <- filter(db, subject_id %in% subject_ids)
        }
        add_combined_results(db)
}

# --- 1b. Markov chain ---------------------------------------------------------

# Fit a first-order Markov chain for one test
make_markov_for_test <- function(data, result_col, visit_levels) {
        missing_cols <- setdiff(c("subject_id", "visit", result_col), names(data))
        if (length(missing_cols) > 0) {
                stop("Missing column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
        }

        # full series: every visit with a result (used for plotting)
        data_full <- data %>%
                select(subject_id, visit, all_of(result_col)) %>%
                filter(!is.na(.data[[result_col]])) %>%
                mutate(visit = factor(visit, levels = visit_levels, ordered = TRUE)) %>%
                filter(!is.na(visit)) %>%
                arrange(subject_id, visit)

        # transition series: each visit paired with the result at the next visit
        data_long <- data_full %>%
                group_by(subject_id) %>%
                mutate(next_result = lead(.data[[result_col]])) %>%
                filter(!is.na(next_result)) %>%
                ungroup()

        trans_tab <- table(current = data_long[[result_col]], next_state = data_long$next_result)
        prob_tab  <- prop.table(trans_tab, 1)
        trans_mat <- matrix(
                as.vector(prob_tab),
                nrow = nrow(prob_tab), ncol = ncol(prob_tab),
                dimnames = dimnames(prob_tab)
        )

        list(
                data_full          = data_full,
                data_long          = data_long,
                transition_table   = trans_tab,
                transition_matrix  = trans_mat,
                markov_chain_model = new("markovchain", transitionMatrix = trans_mat)
        )
}

# Fit Markov chains for all tests in one group
run_markov_for_group <- function(db, visit_levels) {
        map(tests, ~ make_markov_for_test(db, .x, visit_levels)) %>%
                set_names(tests)
}

# --- 1c. Heatmaps -------------------------------------------------------------

plot_markov_heatmap <- function(markov_result,
                                title = "Transition probability matrix",
                                label_percent = TRUE) {
        df <- as.data.frame(as.table(markov_result$transition_matrix))
        colnames(df) <- c("from", "to", "prob")

        ggplot(df, aes(x = from, y = to, fill = prob)) +
                geom_tile(colour = "white") +
                scale_fill_gradient(name = "P(transition)", limits = c(0, 1),
                                    low = "white", high = "steelblue") +
                { if (label_percent) geom_text(aes(label = percent(prob, accuracy = 1)), size = 3) } +
                labs(title = title, x = "Current state", y = "Next state") +
                coord_equal() +
                theme_minimal(base_size = 11) +
                theme(
                        panel.grid  = element_blank(),
                        axis.text.x = element_text(angle = 45, hjust = 1),
                        plot.title  = element_text(face = "bold", hjust = 0.5)
                )
}

plot_all_markov_heatmaps <- function(markov_list, group_label, ncol = 3) {
        plot_list <- map(
                names(markov_list),
                ~ plot_markov_heatmap(markov_list[[.x]], title = paste(group_label, "\u2013", test_labels[[.x]]))
        )
        wrap_plots(plotlist = plot_list, ncol = ncol) +
                plot_annotation(
                        title = paste("Transition probability matrices \u2013", group_label),
                        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
                )
}

# --- 1d. Patient-level trajectories -------------------------------------------

# Classify each participant's trajectory:
#   Always POS / Always NEG : one state at all visits considered
#   NEG -> POS / POS -> NEG : first and last state differ (intermediate
#                             switches are possible)
#   Multiple state transitions : first and last state equal, with switches between
classify_trajectories <- function(markov_result, result_col,
                                  include_last_visit = INCLUDE_LAST_VISIT) {
        df <- if (include_last_visit) markov_result$data_full else markov_result$data_long

        per_patient <- df %>%
                group_by(subject_id) %>%
                summarise(
                        first_state   = first(.data[[result_col]]),
                        last_state    = last(.data[[result_col]]),
                        unique_states = n_distinct(.data[[result_col]]),
                        .groups       = "drop"
                ) %>%
                mutate(type = case_when(
                        unique_states == 1 & first_state == "POS" ~ "Always POS",
                        unique_states == 1 & first_state == "NEG" ~ "Always NEG",
                        unique_states > 1 & first_state == "NEG" & last_state == "POS" ~ "NEG \u2192 POS",
                        unique_states > 1 & first_state == "POS" & last_state == "NEG" ~ "POS \u2192 NEG",
                        TRUE ~ "Multiple state transitions"
                ))

        summary <- per_patient %>%
                count(type, name = "n") %>%
                mutate(
                        type       = factor(type, levels = trajectory_levels),
                        percentage = 100 * n / sum(n)
                ) %>%
                complete(type, fill = list(n = 0L, percentage = 0))

        list(per_patient = per_patient, summary = summary)
}

plot_stability_bar <- function(stability_summary,
                               title = "Patient-level response trajectories",
                               use_percentage = TRUE) {
        y_var     <- if (use_percentage) "percentage" else "n"
        y_label   <- if (use_percentage) "Percentage of participants" else "Number of participants"
        label_fun <- if (use_percentage) function(x) sprintf("%.1f%%", x) else identity
        y_max     <- if (use_percentage) 100 else max(stability_summary$n, na.rm = TRUE) * 1.1

        ggplot(stability_summary, aes(x = type, y = .data[[y_var]])) +
                geom_col(fill = "grey70", colour = "grey50") +
                geom_text(aes(label = label_fun(.data[[y_var]])), vjust = -0.5, size = 3.5) +
                scale_x_discrete(drop = FALSE) +
                scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0.05))) +
                labs(title = title, x = "Trajectory type", y = y_label) +
                theme_minimal(base_size = 13) +
                theme(
                        panel.background = element_rect(fill = "white", colour = NA),
                        plot.background  = element_rect(fill = "white", colour = NA),
                        panel.grid.major = element_line(colour = "grey90"),
                        panel.grid.minor = element_blank(),
                        axis.text.x      = element_text(angle = 20, hjust = 1)
                )
}

plot_all_stability_bars <- function(markov_list, group_label, ncol = 3) {
        plot_list <- map(names(markov_list), function(test) {
                stab <- classify_trajectories(markov_list[[test]], test)
                plot_stability_bar(stab$summary, title = paste(group_label, "\u2013", test_labels[[test]]))
        })
        wrap_plots(plotlist = plot_list, ncol = ncol) +
                plot_annotation(
                        title = paste("Patient-level response trajectories \u2013", group_label),
                        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
                )
}

# --- 1e. Alluvial plots -------------------------------------------------------

# Stack the full series of all tests into one long table
build_alluvial_long <- function(markov_list, visit_levels) {
        map_dfr(names(markov_list), function(test) {
                markov_list[[test]]$data_full %>%
                        transmute(
                                subject_id,
                                visit  = factor(as.character(visit), levels = visit_levels, ordered = TRUE),
                                result = .data[[test]],
                                marker = marker_codes[[test]]
                        )
        }) %>%
                filter(!is.na(visit)) %>%
                mutate(marker = factor(marker, levels = marker_codes))
}

# Number of observed transitions per visit pair and marker
count_visit_pair_transitions <- function(long_df) {
        long_df %>%
                arrange(marker, subject_id, visit) %>%
                group_by(marker, subject_id) %>%
                mutate(
                        to_visit = lead(as.character(visit)),
                        to_state = lead(result)
                ) %>%
                filter(!is.na(to_visit), !is.na(to_state), !is.na(result)) %>%
                ungroup() %>%
                mutate(visit_pair = paste0(visit, " \u2192 ", to_visit)) %>%
                count(marker, visit_pair, name = "n_transitions") %>%
                arrange(marker, visit_pair)
}

# Alluvial plot for one marker; visits without a result are shown as MISSING
plot_alluvial_states <- function(df, expected_visits, title, palette = state_palette) {
        dat <- df %>%
                transmute(subject_id, visit = as.character(visit), result) %>%
                complete(subject_id, visit = expected_visits) %>%
                mutate(
                        visit  = factor(visit, levels = expected_visits, ordered = TRUE),
                        result = if_else(is.na(result), "MISSING", result)
                )

        extra_states <- setdiff(unique(dat$result), names(palette))
        palette <- c(palette, setNames(rep("grey60", length(extra_states)), extra_states))

        ggplot(dat, aes(x = visit, stratum = result, alluvium = subject_id,
                        fill = result, label = result)) +
                geom_flow(stat = "alluvium", lode.guidance = "forward", alpha = 0.7) +
                geom_stratum() +
                scale_fill_manual(values = palette) +
                labs(title = title, y = "Number of participants", fill = NULL) +
                theme_minimal() +
                theme(
                        axis.title.x = element_blank(),
                        axis.title.y = element_text(margin = margin(r = 15))
                )
}

plot_alluvial_batch <- function(long_df, expected_visits, group_label) {
        markers <- levels(droplevels(long_df$marker))
        map(markers, ~ plot_alluvial_states(
                filter(long_df, marker == .x), expected_visits,
                title = paste(group_label, "\u2013", .x)
        )) %>%
                set_names(markers)
}

# --- 1f. Saving ---------------------------------------------------------------

save_png <- function(plot_object, name, width, height, dpi = 300) {
        ggsave(file.path(out_dir, paste0(name, ".png")), plot_object,
               width = width, height = height, dpi = dpi, units = "in")
}


# === 2. ANALYSIS ==============================================================

markov_results <- list()

for (group_id in names(groups)) {
        cfg <- groups[[group_id]]
        message("Markov analysis: ", cfg$label)

        db <- load_group(longitudinal_file, cfg$sheet, cfg$visit_col, cfg$subject_ids)
        mk <- run_markov_for_group(db, cfg$visit_levels)
        markov_results[[group_id]] <- mk

        # --- 2a. Transition probability heatmaps ------------------------------
        if (cfg$heatmaps) {
                for (test in tests_of_interest) {
                        p <- plot_markov_heatmap(mk[[test]], title = paste(cfg$label, "\u2013", test_labels[[test]]))
                        save_png(p, paste0("heatmap_", group_id, "_", test), width = 4, height = 3)
                }
                save_png(plot_all_markov_heatmaps(mk, cfg$label),
                         paste0("heatmap_", group_id, "_all"), width = 16, height = 12)
        }

        # --- 2b. Patient-level trajectory bar plots ---------------------------
        for (test in tests_of_interest) {
                stab <- classify_trajectories(mk[[test]], test)
                p <- plot_stability_bar(stab$summary, title = paste(cfg$label, "\u2013", test_labels[[test]]))
                save_png(p, paste0("trajectories_", group_id, "_", test), width = 4, height = 4)
        }
        save_png(plot_all_stability_bars(mk, cfg$label),
                 paste0("trajectories_", group_id, "_all"), width = 16, height = 12)

        # --- 2c. Alluvial plots and transition counts -------------------------
        long_df <- build_alluvial_long(mk, cfg$alluvial_visits)

        write.xlsx(count_visit_pair_transitions(long_df),
                   file.path(out_dir, paste0("transition_counts_", group_id, ".xlsx")),
                   rowNames = FALSE)

        for (test in tests_of_interest) {
                p <- plot_alluvial_states(
                        filter(long_df, marker == marker_codes[[test]]), cfg$alluvial_visits,
                        title = paste(cfg$label, "\u2013", test_labels[[test]])
                )
                save_png(p, paste0("alluvial_", group_id, "_", test), width = cfg$alluvial_width, height = 4)
        }
        alluvial_all <- wrap_plots(plot_alluvial_batch(long_df, cfg$alluvial_visits, cfg$label), ncol = 3)
        save_png(alluvial_all, paste0("alluvial_", group_id, "_all"), width = 16, height = 12)
}

# Transition matrices can be inspected with e.g.:
# markov_results$pastvl$ifng_result$transition_matrix
# markov_results$alhiv$result_diagnostics$transition_table

sessionInfo()
