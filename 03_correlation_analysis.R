################################################################################
#  PreLeisH CRA | 03 - Correlation of CRA IFN-g with clinical and diagnostic
#                      parameters
################################################################################
#
#  Manuscript : "The potential of whole blood interferon-gamma release assay to
#                detect Leishmania exposure in people living with HIV: results
#                from the Ethiopian PreLeisH cohort"
#  Repository : https://github.com/thaothypham/PreLeisH-CRA-IFNg-ALHIV
#  Author     : Thao-Thy Pham, Institute of Tropical Medicine Antwerp
#
#  PURPOSE
#  Spearman rank correlations between CRA IFN-g (pg/mL) and
#    - CD4 count (cells/uL)
#    - rK39-ELISA titre
#    - urine KAtex score (ordinal: NEG = 0, 1+ = 1, 2+ = 2, 3+ = 3)
#    - DAT titre (ordinal: 1/400 = 1 ... >1/3200 = 5)
#    - blood PCR Ct value (PCR-negative samples assigned Ct = 42)
#  CRA IFN-g values of zero are true negatives and are retained.
#  A linear trend line is shown for visualisation only; statistics are Spearman.
#
#  OUTPUTS (output/correlation/)
#  - correlation_results.csv (n, rho, p per comparison)
#  - combined and individual scatter plots (.png)
#
#  INPUT
#  Participant-level data are not included in this repository (see README).
#
#  Run from the repository root (e.g. open PreLeisH-CRA-IFNg-ALHIV.Rproj).
################################################################################


# === 0. SETUP =================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(ggplot2)
library(patchwork)

# --- Paths --------------------------------------------------------------------
data_dir <- "data"
out_dir  <- file.path("output", "correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

m3_file           <- file.path(data_dir, "260309_PreLeisH WBA AS_Suppl Table_M3 CON SLA PHA.xlsx")
cross_file        <- file.path(data_dir, "cba_groups_wba.xlsx")
longitudinal_file <- file.path(data_dir, "260526_PreleisH WBA AS Longitudinal Groups_w CRA IFNg in ALHIV.xlsx")
diagnostics_file  <- file.path(data_dir, "PRELEISH_Leishdiagnostics_merged.xlsx")

# --- Settings -----------------------------------------------------------------
pcr_negative_ct <- 42      # Ct assigned to PCR-negative samples (above max observed Ct)
ifng_cutoff     <- 75.05   # CRA IFN-g positivity cut-off (pg/mL)


# === 1. LOAD DATA =============================================================

df_m3          <- read_excel(m3_file)
df_cross       <- read_excel(cross_file)        # cross-sectional M3, M6, M9 CRA + CD4
df_long        <- read_excel(longitudinal_file)
df_diagnostics <- read_excel(diagnostics_file)

# Participant IDs per analysis
subjids_m3   <- df_m3    %>% filter(visit == "M3") %>% pull(subject_id) %>% unique()
subjids_m6m9 <- df_cross %>% filter(visit %in% c("M6", "M9")) %>% pull(subject_id) %>% unique()
subjids_long <- unique(df_long$subject_id)


# === 2. BUILD ANALYSIS DATASET ================================================

# CD4 counts are available at the cross-sectional M6 visit and at longitudinal
# visits (none at cross-sectional M3 or M9).
select_cd4_ifng <- function(df) {
        df %>%
                select(subject_id, visit, CD4RES2, ifng) %>%
                distinct(subject_id, visit, .keep_all = TRUE) %>%
                arrange(subject_id, visit)
}

df_cd4_m6 <- df_cross %>%
        filter(subject_id %in% c(subjids_m3, subjids_m6m9), visit == "M6") %>%
        select_cd4_ifng()

df_cd4_long <- df_cross %>%
        filter(subject_id %in% subjids_long) %>%
        select_cd4_ifng()

df_merged <- bind_rows(df_cd4_m6, df_cd4_long) %>%
        arrange(subject_id) %>%
        mutate(ifng = ifelse(ifng < 0, 0, ifng))   # negative (background-subtracted) values set to 0

# Check: participant-visits present in both sources would be counted twice
n_dup <- df_merged %>% count(subject_id, visit) %>% filter(n > 1) %>% nrow()
if (n_dup > 0) {
        warning(n_dup, " participant-visit(s) occur more than once in df_merged ",
                "(present in both the M6 and longitudinal subsets).", call. = FALSE)
}

# Add Leish-DB component results
df_merged <- df_merged %>%
        left_join(
                df_diagnostics %>%
                        select(SUBJID, VISITNAME, RK39RES1, RK39RES2, KATEXRES,
                               DATSRES1, DATSRES2, LEISHRES1, LEISHRES2),
                by = c("subject_id" = "SUBJID", "visit" = "VISITNAME")
        )


# === 3. DATA CLEANING =========================================================

df_merged <- df_merged %>%
        mutate(
                # rK39-ELISA: positive results without a titre are above the upper limit (>800)
                RK39RES2 = as.character(RK39RES2),
                RK39RES2 = if_else(RK39RES1 == "Positive" & is.na(RK39RES2), ">800", RK39RES2, missing = RK39RES2),

                # urine KAtex
                KATEXRES = case_when(
                        KATEXRES == "NULL"     ~ NA_character_,
                        KATEXRES == "Negative" ~ "NEG",
                        TRUE                   ~ KATEXRES
                ),

                # DAT ("474817" is a data-entry error for 1/3200 in the source database)
                DATSRES2 = case_when(
                        DATSRES2 == "NULL"   ~ NA_character_,
                        DATSRES2 == "474817" ~ "1/3200",
                        TRUE                 ~ DATSRES2
                ),

                # blood PCR: "Undetermined" treated as negative
                LEISHRES1 = case_when(
                        LEISHRES1 == "NULL"         ~ NA_character_,
                        LEISHRES1 == "Undetermined" ~ "Negative",
                        TRUE                        ~ LEISHRES1
                ),
                pcr_ct = case_when(
                        LEISHRES1 == "Negative" ~ pcr_negative_ct,
                        TRUE                    ~ as.numeric(LEISHRES2)
                )
        )

# Encode semi-quantitative results as ordinal/numeric variables
df_cor <- df_merged %>%
        filter(!is.na(ifng)) %>%
        mutate(
                katex_ord = case_when(
                        KATEXRES == "NEG" ~ 0,
                        KATEXRES == "1+"  ~ 1,
                        KATEXRES == "2+"  ~ 2,
                        KATEXRES == "3+"  ~ 3,
                        TRUE              ~ NA_real_
                ),
                rk39_titre = case_when(
                        str_detect(RK39RES2, "^>") ~ 800,           # ">800" -> 800
                        RK39RES2 == "NEG"          ~ 0,
                        TRUE                       ~ suppressWarnings(as.numeric(RK39RES2))
                ),
                dat_ord = case_when(
                        DATSRES2 == "1/400"   ~ 1,
                        DATSRES2 == "1/800"   ~ 2,
                        DATSRES2 == "1/1600"  ~ 3,
                        DATSRES2 == "1/3200"  ~ 4,
                        DATSRES2 == ">1/3200" ~ 5,
                        TRUE                  ~ NA_real_
                )
        )


# === 4. FUNCTIONS =============================================================

# Spearman correlation on complete, finite pairs (requires n >= 6 and variation)
spearman_stats <- function(df, x, y) {
        d <- df %>%
                select(all_of(c(x, y))) %>%
                filter(is.finite(.data[[x]]), is.finite(.data[[y]]))

        if (nrow(d) < 6 || n_distinct(d[[x]]) < 2 || n_distinct(d[[y]]) < 2) {
                return(list(n = nrow(d), rho = NA_real_, p = NA_real_))
        }

        ct <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE))
        list(n = nrow(d), rho = unname(ct$estimate), p = ct$p.value)
}

fmt_p <- function(p) {
        if (is.na(p)) return("NA")
        if (p < 1e-4) "<1e-4" else formatC(p, format = "g", digits = 3)
}

make_cor_plot <- function(df, x, y, x_lab, y_lab) {
        st  <- spearman_stats(df, x, y)
        ann <- paste0("ρ=", ifelse(is.na(st$rho), "NA", sprintf("%.2f", st$rho)),
                      "\np=", fmt_p(st$p))

        ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
                geom_point(alpha = 0.7, size = 2, na.rm = TRUE) +
                geom_smooth(method = "lm", se = TRUE, formula = y ~ x, na.rm = TRUE) +
                annotate("text", x = -Inf, y = Inf, label = ann,
                         hjust = -0.05, vjust = 1.1, size = 3.5) +
                scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
                coord_cartesian(clip = "off") +
                labs(x = x_lab, y = y_lab) +
                theme_classic(base_size = 12) +
                theme(
                        plot.margin = margin(8, 8, 8, 25),
                        axis.text   = element_text(size = 11, colour = "black"),
                        axis.text.x = element_text(margin = margin(t = 6)),
                        axis.text.y = element_text(margin = margin(r = 6)),
                        axis.title  = element_text(size = 13, face = "bold")
                )
}


# === 5. CORRELATION ANALYSES ==================================================

comparisons <- tribble(
        ~id,     ~variable,   ~comparison,                      ~x_lab,
        "cd4",   "CD4RES2",    "CRA IFN-γ vs CD4 count",      "CD4 count (cells/µL)",
        "rk39",  "rk39_titre", "CRA IFN-γ vs rK39-ELISA",     "rK39-ELISA (units/mL)",
        "katex", "katex_ord",  "CRA IFN-γ vs urine KAtex",    "Urine KAtex score",
        "dat",   "dat_ord",    "CRA IFN-γ vs DAT",            "DAT (titre)",
        "pcr",   "pcr_ct",     "CRA IFN-γ vs blood PCR",      "Blood PCR (Ct)"
)

cor_results <- comparisons %>%
        mutate(stats = map(variable, ~ spearman_stats(df_cor, "ifng", .x))) %>%
        mutate(
                n       = map_int(stats, "n"),
                rho     = round(map_dbl(stats, "rho"), 3),
                p_value = signif(map_dbl(stats, "p"), 3)
        ) %>%
        select(comparison, n, rho, p_value)

print(cor_results)
write.csv(cor_results, file.path(out_dir, "correlation_results.csv"), row.names = FALSE)


# === 6. FIGURES ===============================================================

cor_plots <- pmap(comparisons, function(id, variable, comparison, x_lab) {
        make_cor_plot(df_cor, x = variable, y = "ifng",
                      x_lab = x_lab, y_lab = "CRA IFN-γ (pg/mL)")
}) %>%
        set_names(comparisons$id)

p_all <- (cor_plots$cd4 | cor_plots$rk39 | cor_plots$katex) /
         (cor_plots$dat | cor_plots$pcr  | plot_spacer())

ggsave(file.path(out_dir, "correlation_ifng_all.png"), p_all, width = 12, height = 8, dpi = 300)

iwalk(cor_plots, ~ ggsave(file.path(out_dir, paste0("correlation_ifng_", .y, ".png")),
                          .x, width = 5, height = 4.5, dpi = 300))


# === 7. ADDITIONAL OUTPUT =====================================================

# Lowest CD4 count among samples with a positive CRA IFN-g
min_cd4_ifng_pos <- df_merged %>%
        filter(ifng > ifng_cutoff) %>%
        pull(CD4RES2) %>%
        min(na.rm = TRUE)

cat("Lowest CD4 count with CRA IFN-γ >", ifng_cutoff, "pg/mL:", min_cd4_ifng_pos, "cells/µL\n")

sessionInfo()
