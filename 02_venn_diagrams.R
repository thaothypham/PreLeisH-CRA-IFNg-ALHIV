################################################################################
#  PreLeisH CRA | 02 - Overlap between CRA cytokine and Leish-DB positivity
################################################################################
#
#  Manuscript : "The potential of whole blood interferon-gamma release assay to
#                detect Leishmania exposure in people living with HIV: results
#                from the Ethiopian PreLeisH cohort"
#  Repository : https://github.com/thaothypham/PreLeisH-CRA-IFNg-ALHIV
#  Author     : Thao-Thy Pham, Institute of Tropical Medicine Antwerp
#
#  PURPOSE
#  Cross-sectional (M3 = M0, baseline in this study) overlap diagrams:
#  1) HIV controls: overlap between CRA IFN-g, IL-2 and IP-10 positivity
#  2) pastVL: Leish-DB positivity vs CRA positivity
#  3) HIV controls + AL-HIV: Leish-DB positivity vs CRA positivity
#  For 2) and 3), CRA positivity is shown for IFN-g, IL-2 and IP-10 alone, and
#  for the combinations "IFN-g or IL-2" and "IFN-g or IP-10" (positive if
#  either cytokine is positive).
#
#  OUTPUTS (output/venn/)
#  - venn_HIV_CRA_cytokines.png
#  - euler_<group>_CRA_<cytokine>.png
#
#  INPUT
#  Participant-level data are not included in this repository (see README).
#
#  Run from the repository root (e.g. open PreLeisH-CRA-IFNg-ALHIV.Rproj).
################################################################################


# === 0. SETUP =================================================================

library(readxl)
library(dplyr)
library(VennDiagram)
library(eulerr)
library(grid)

# Stop VennDiagram from writing log files to the working directory
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

# --- Paths --------------------------------------------------------------------
data_dir <- "data"
out_dir  <- file.path("output", "venn")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

m3_cytokine_file <- file.path(data_dir, "260506_M3 cytokine values HIV ALHIV PastVL NEHV.xlsx")

# Use cairo for PNG output where available (more reliable rendering of grid graphics)
png_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType")


# === 1. LOAD DATA =============================================================

df_m3 <- read_excel(m3_cytokine_file)


# === 2. FUNCTIONS =============================================================

# IDs of participants meeting a condition
pos_ids <- function(df, condition) {
        df %>% filter({{ condition }}) %>% pull(subject_id) %>% unique()
}

# Positive sets for one study group
positive_sets <- function(df) {
        list(
                db        = pos_ids(df, result_diagnostics == "Positive"),
                ifng      = pos_ids(df, ifng_result == "POS"),
                il2       = pos_ids(df, il2_result  == "POS"),
                ip10      = pos_ids(df, ip10_result == "POS"),
                ifng_il2  = pos_ids(df, ifng_result == "POS" | il2_result  == "POS"),
                ifng_ip10 = pos_ids(df, ifng_result == "POS" | ip10_result == "POS")
        )
}

# Area-proportional (Euler) diagram of two sets, saved as PNG
save_euler_pair <- function(set_a, set_b, labels, colours, title, file_name) {
        fit <- euler(setNames(list(set_a, set_b), labels))
        p <- plot(
                fit,
                fills      = list(fill = colours, alpha = 0.5),
                edges      = TRUE,
                labels     = FALSE,
                quantities = list(cex = 2),
                main       = list(label = title, cex = 1)
        )
        png(file.path(out_dir, file_name), width = 6, height = 6, units = "in", res = 300, type = png_type)
        grid.newpage()
        grid.draw(p)
        dev.off()
        invisible(fit)
}

cra_comparisons <- list(
        ifng      = list(label = "CRA IFN-γ",          file = "IFNg"),
        il2       = list(label = "CRA IL-2",                file = "IL2"),
        ip10      = list(label = "CRA IP-10",               file = "IP10"),
        ifng_il2  = list(label = "CRA IFN-γ or IL-2",  file = "IFNg-or-IL2"),
        ifng_ip10 = list(label = "CRA IFN-γ or IP-10", file = "IFNg-or-IP10")
)

# Leish-DB vs each CRA readout for one group
run_euler_set <- function(sets, group_label, file_prefix, colours) {
        for (cmp in names(cra_comparisons)) {
                lab <- cra_comparisons[[cmp]]$label
                save_euler_pair(
                        set_a     = sets$db,
                        set_b     = sets[[cmp]],
                        labels    = c("Positive Leish-DB", paste("Positive", lab)),
                        colours   = colours,
                        title     = paste0("Leish-DB and ", lab, " (", group_label, ")"),
                        file_name = paste0("euler_", file_prefix, "_CRA_", cra_comparisons[[cmp]]$file, ".png")
                )
        }
}


# === 3. HIV CONTROLS: CRA IFN-g vs IL-2 vs IP-10 ==============================

sets_hiv <- positive_sets(filter(df_m3, study_group_diagnostics == "hiv"))

png(file.path(out_dir, "venn_HIV_CRA_cytokines.png"),
    width = 7, height = 7, units = "in", res = 300, type = png_type)
grid.newpage()
draw.triple.venn(
        area1    = length(sets_hiv$ifng),
        area2    = length(sets_hiv$il2),
        area3    = length(sets_hiv$ip10),
        n12      = length(intersect(sets_hiv$ifng, sets_hiv$il2)),
        n23      = length(intersect(sets_hiv$il2,  sets_hiv$ip10)),
        n13      = length(intersect(sets_hiv$ip10, sets_hiv$ifng)),
        n123     = length(Reduce(intersect, list(sets_hiv$ifng, sets_hiv$il2, sets_hiv$ip10))),
        category = c("IFN-γ", "IL-2", "IP-10"),
        fontfamily     = "sans",
        cat.fontfamily = "sans",
        cex      = 2.5,
        cat.cex  = 2.5,
        cat.dist = c(0.08, 0.08, 0.08)
)
dev.off()

cat("HIV controls positive for any CRA cytokine:",
    length(unique(c(sets_hiv$ifng, sets_hiv$il2, sets_hiv$ip10))), "\n")


# === 4. pastVL: LEISH-DB vs CRA ===============================================

sets_pastvl <- positive_sets(filter(df_m3, study_group_diagnostics %in% c("past_vl", "pastvl_alhiv")))

run_euler_set(sets_pastvl, group_label = "pastVL", file_prefix = "pastVL",
              colours = c("#005AB5", "#DC3220"))

# Discordant participants: Leish-DB vs CRA IFN-g or IL-2
db_pos_cra_neg <- setdiff(sets_pastvl$db, sets_pastvl$ifng_il2)
cra_pos_db_neg <- setdiff(sets_pastvl$ifng_il2, sets_pastvl$db)
cat("pastVL Leish-DB+ / CRA IFN-γ or IL-2 -:", length(db_pos_cra_neg), "\n")
cat("pastVL CRA IFN-γ or IL-2 + / Leish-DB-:", length(cra_pos_db_neg), "\n")


# === 5. HIV CONTROLS + AL-HIV: LEISH-DB vs CRA ================================

sets_hiv_alhiv <- positive_sets(filter(df_m3, study_group_diagnostics %in% c("hiv", "al_hiv")))

run_euler_set(sets_hiv_alhiv, group_label = "HIV and AL-HIV", file_prefix = "HIV-ALHIV",
              colours = c("#E1BE6A", "#40B0A6"))

sessionInfo()
