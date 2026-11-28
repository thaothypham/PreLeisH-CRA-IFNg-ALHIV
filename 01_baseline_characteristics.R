################################################################################
#  PreLeisH CRA | 01 - Socio-demographic and clinical characteristics
################################################################################
#
#  Manuscript : "The potential of whole blood interferon-gamma release assay to
#                detect Leishmania exposure in people living with HIV: results
#                from the Ethiopian PreLeisH cohort"
#  Repository : https://github.com/thaothypham/PreLeisH-CRA-IFNg-ALHIV
#  Author     : Thao-Thy Pham, Institute of Tropical Medicine Antwerp
#
#  PURPOSE
#  1) Assemble baseline clinical characteristics per participant from the
#     locked PreLeisH database (M0 and M3 visits; M3 = baseline of this study).
#  2) Summarise socio-demographic and clinical characteristics per study group
#     (HIV controls, AL-HIV, pastVL; NEHV for age and sex) and compare groups.
#
#  STATISTICS
#  - Continuous variables: median (IQR); Kruskal-Wallis test
#    (blood PCR Ct: Wilcoxon rank-sum test, AL-HIV vs pastVL only)
#  - Categorical variables: n (%); Fisher's exact test with Monte Carlo
#    simulated p-value (B replicates, fixed seed)
#    (HIV RNA detectable: Pearson's chi-squared test)
#  Percentages use participants with non-missing data as denominator.
#
#  OUTPUTS (output/baseline/)
#  - baseline_characteristics.xlsx (socio-demographic and clinical sheets)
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
library(purrr)
library(writexl)

# --- Paths --------------------------------------------------------------------
data_dir <- "data"
out_dir  <- file.path("output", "baseline")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

socio_file     <- file.path(data_dir, "260310_PreleisH_filtered demographics_all.xlsx")
m3_file        <- file.path(data_dir, "260309_PreLeisH WBA AS_Suppl Table_M3 CON SLA PHA.xlsx")
nehv_file      <- file.path(data_dir, "PreLeisH_NEHV_database_used for wba.xlsx")
locked_db_file <- file.path(data_dir, "230224_PreLeisH_Locked_Final_DBExtracts.xlsx")

# --- Settings -----------------------------------------------------------------
FISHER_B <- 2000          # Monte Carlo replicates for simulated Fisher p-values
set.seed(2026)            # makes simulated p-values reproducible

EXPORT_INTERMEDIATE <- FALSE   # TRUE = also export participant-level clinical tables


# === 1. FUNCTIONS =============================================================

# Values of `var` per study group
values_by_group <- function(df, id_col, var, groups = study_groups) {
        map(groups, ~ df[[var]][df[[id_col]] %in% .x])
}

median_iqr <- function(x) {
        sprintf("%.0f (%.0f-%.0f)",
                median(x, na.rm = TRUE),
                quantile(x, 0.25, na.rm = TRUE),
                quantile(x, 0.75, na.rm = TRUE))
}

n_pct <- function(x, levels) {
        x <- x[!is.na(x)]
        vapply(levels, function(l) {
                n <- sum(x == l)
                sprintf("%d (%.1f)", n, n / length(x) * 100)
        }, character(1))
}

# Continuous variable: median (IQR) per group + Kruskal-Wallis or Wilcoxon test
describe_continuous <- function(variable, vals, test = c("kruskal", "wilcoxon")) {
        test <- match.arg(test)
        res <- if (test == "kruskal") {
                dat <- data.frame(value = unlist(vals, use.names = FALSE),
                                  group = factor(rep(names(vals), lengths(vals))))
                kruskal.test(value ~ group, data = dat)
        } else {
                wilcox.test(vals[[1]], vals[[2]])
        }
        tibble(variable = variable, level = "median (IQR)", !!!map(vals, median_iqr),
               n_available = sum(!is.na(unlist(vals))),
               test = res$method, p_value = res$p.value)
}

# Categorical variable: n (%) per group + Fisher's exact or chi-squared test
describe_categorical <- function(variable, vals, levels,
                                 test = c("fisher", "chisq"), drop_levels = NULL) {
        test <- match.arg(test)
        tab <- table(group = rep(names(vals), lengths(vals)),
                     value = unlist(vals, use.names = FALSE))
        if (!is.null(drop_levels)) tab <- tab[, !colnames(tab) %in% drop_levels, drop = FALSE]

        res <- if (test == "fisher") {
                fisher.test(tab, simulate.p.value = TRUE, B = FISHER_B)
        } else {
                chisq.test(tab)
        }
        tibble(variable = variable, level = levels, !!!map(vals, ~ n_pct(.x, levels)),
               n_available = sum(!is.na(unlist(vals))),
               test = res$method,
               p_value = c(res$p.value, rep(NA_real_, length(levels) - 1)))
}

read_locked <- function(sheet) {
        read_excel(locked_db_file, sheet = sheet) %>%
                mutate(SUBJID = as.numeric(SUBJID))
}


# === 2. STUDY GROUPS ==========================================================

df_socio <- read_excel(socio_file)
df_m3    <- read_excel(m3_file)
df_nehv  <- read_excel(nehv_file)

hiv    <- df_m3$subject_id[df_m3$group_m3 == "hiv"]
alhiv  <- df_m3$subject_id[df_m3$group_m3 == "alhiv"]
pastvl <- df_m3$subject_id[df_m3$group_m3 == "pastvl"]

study_groups <- list(HIV = hiv, ALHIV = alhiv, PASTVL = pastvl)


# === 3. SOCIO-DEMOGRAPHIC CHARACTERISTICS =====================================

socio_table <- bind_rows(
        describe_continuous(
                "Age (years)",
                c(values_by_group(df_socio, "subject_id", "age_calc"),
                  list(NEHV = df_nehv[["Age of patient"]]))
        ),
        describe_categorical(
                "Sex",
                c(values_by_group(df_socio, "subject_id", "SEX"),
                  list(NEHV = df_nehv[["Biological sex"]])),
                levels = c("Male", "Female")
        ),
        describe_categorical(
                "Occupation",
                values_by_group(df_socio, "subject_id", "OCCUPAT"),
                levels = c("Business", "Daily labourer", "Farmer", "Housewife",
                           "Public service", "Student", "Other", "Unemployed")
        ),
        describe_categorical(
                "Education",
                values_by_group(df_socio, "subject_id", "EDUCAT"),
                levels = c("Primary", "High school", "Higher education", "None")
        ),
        describe_categorical(
                "Marital status",
                values_by_group(df_socio, "subject_id", "MARITAL"),
                levels = c("Married", "Divorced", "Single", "Widowed")
        ),
        describe_categorical(
                "Residence in lowlands",
                values_by_group(df_socio, "subject_id", "LOWLANDS"),
                levels = c("Permanently", "Temporally")
        )
)

print(socio_table, n = Inf, width = Inf)


# === 4. CLINICAL DATASET (locked PreLeisH database) ===========================

df_char <- read_locked("Characteristics")
df_hiv  <- read_locked("HIV_Baseline")
df_abd  <- read_locked("Lab_Abdurafi")
df_gon  <- read_locked("Lab_Gondar")
df_demo <- read_locked("Demographics")
df_vl   <- read_locked("VL_Baseline")

# numeric participant IDs (excludes NEHV IDs)
df_m3_num <- df_m3 %>%
        filter(grepl("^\\d+$", subject_id)) %>%
        mutate(subject_id = as.numeric(subject_id))

df_abd_m3 <- filter(df_abd, VISITNAME == "M3")

# --- 4a. Anthropometrics, splenomegaly, time since VL cure (M0) ---------------
df_char_ex <- df_char %>%
        filter(VISITNAME == "M0") %>%
        select(SUBJID, WEIGHT, HEIGHT, SPLEEN, SPLEENSIZE, LIVERSPAN) %>%
        mutate(BMI = WEIGHT / (HEIGHT / 100)^2) %>%
        left_join(df_m3_num %>% select(subject_id, group_m3), by = c("SUBJID" = "subject_id")) %>%
        left_join(df_demo   %>% select(SUBJID, VISITDAT),     by = "SUBJID") %>%
        left_join(df_abd_m3 %>% select(SUBJID, EDTADAT),      by = "SUBJID") %>%
        left_join(df_vl     %>% select(SUBJID, VLCUREDAT),    by = "SUBJID") %>%
        mutate(
                VISITDAT_M0    = as.Date(VISITDAT),
                VISITDAT_M3    = as.Date(EDTADAT),
                VLCUREDAT      = as.Date(VLCUREDAT),
                # time since cure of most recent VL episode
                PASTVLEPI_M0_y = round(as.numeric(VISITDAT_M0 - VLCUREDAT) / 365.25, 2),
                PASTVLEPI_M0_m = round(as.numeric(VISITDAT_M0 - VLCUREDAT) / 30.44, 2),
                PASTVLEPI_M3_y = round(as.numeric(VISITDAT_M3 - VLCUREDAT) / 365.25, 2),
                PASTVLEPI_M3_m = round(as.numeric(VISITDAT_M3 - VLCUREDAT) / 30.44, 2),
                # "Tipped" = mildest form of splenomegaly
                SPLEEN         = ifelse(SPLEEN == "Tipped", "Yes", SPLEEN)
        )

# --- 4b. HIV history ---------------------------------------------------------
df_hiv_ex <- df_hiv %>%
        select(SUBJID, HIVDIADAT, ARTHISTORY) %>%
        left_join(df_vl %>% select(SUBJID, VLCUREDAT), by = "SUBJID") %>%
        # TRUE = most recent VL episode cured before HIV diagnosis
        mutate(VLCUREDAT_before_HIVDIADAT = VLCUREDAT < HIVDIADAT) %>%
        left_join(df_abd_m3 %>% select(SUBJID, EDTADAT), by = "SUBJID") %>%
        left_join(df_demo   %>% select(SUBJID, VISITDAT), by = "SUBJID") %>%
        mutate(
                HIVDIADAT   = as.Date(HIVDIADAT),
                VISITDAT_M0 = as.Date(VISITDAT),
                VISITDAT_M3 = as.Date(EDTADAT),
                HIVDUR_M0   = as.numeric(VISITDAT_M0 - HIVDIADAT) / 365.25,   # years since HIV diagnosis
                HIVDUR_M3   = as.numeric(VISITDAT_M3 - HIVDIADAT) / 365.25
        )

# --- 4c. Abdurafi laboratory: CD4 (M0); rK39-RDT and haematology (M3) --------
add_cell_counts <- function(df) {
        mutate(df,
               LYMRES3 = LYMRES2 * 1000,   # x10^3/uL -> /uL
               GRARES3 = GRARES2 * 1000,
               PLARES3 = PLARES2 * 1000)
}

df_abd_m0_ex <- df_abd %>%
        filter(VISITNAME == "M0") %>%
        select(SUBJID, CD4RES2, RK39RES, HGBRES2, LYMRES2, GRARES2, PLARES2) %>%
        add_cell_counts()

df_abd_m3_ex <- df_abd_m3 %>%
        select(SUBJID, RK39RES, HGBRES2, LYMRES2, GRARES2, PLARES2) %>%
        add_cell_counts()

# --- 4d. Gondar laboratory: HIV RNA (M0); Leish-DB components (M3) ----------
gondar_cols <- c("SUBJID", "HIVRES1", "HIVRES2", "HIVRES3", "HIVRES4",
                 "RK39RES1", "RK39RES2", "KATEXRES", "DATSRES1", "DATSRES2",
                 "LEISHRES1", "LEISHRES2")

df_gon_m0_ex <- df_gon %>%
        filter(VISITNAME == "M0") %>%
        select(all_of(gondar_cols)) %>%
        mutate(
                HIVRES3 = na_if(HIVRES3, "-1"),
                # HIV RNA (copies/mL) = mantissa (HIVRES2) x exponent (HIVRES3)
                HIVct = HIVRES2 * case_when(
                        HIVRES3 == "10^1" ~ 10^1,
                        HIVRES3 == "10^2" ~ 10^2,
                        HIVRES3 == "10^3" ~ 10^3,
                        HIVRES3 == "10^4" ~ 10^4,
                        HIVRES3 == "10^5" ~ 10^5,
                        HIVRES3 == "10^6" ~ 10^6,
                        TRUE ~ NA_real_
                )
        )

df_gon_m3_ex <- df_gon %>%
        filter(VISITNAME == "M3") %>%
        select(all_of(gondar_cols)) %>%
        mutate(
                # rK39-ELISA: grey zone counted as negative
                RK39RES1  = ifelse(RK39RES1 == "Grey zone", "Negative", RK39RES1),
                RK39RES1  = ifelse(RK39RES1 %in% c("NULL", "Missing"), NA, RK39RES1),
                # DAT ("474817" is a data-entry error for 1/3200 in the source database)
                DATSRES2  = ifelse(DATSRES2 == "NULL", NA, DATSRES2),
                DATSRES2  = ifelse(DATSRES2 == "474817", "1/3200", DATSRES2),
                DATSRES2  = ifelse(DATSRES1 == "Negative", "Negative", DATSRES2),
                KATEXRES  = ifelse(KATEXRES == "NULL", NA, KATEXRES),
                # blood PCR: "Undetermined" treated as missing
                LEISHRES1 = ifelse(LEISHRES1 %in% c("NULL", "Undetermined"), NA, LEISHRES1)
        )

# Check: joins should give one row per participant
for (nm in c("df_char_ex", "df_hiv_ex", "df_abd_m0_ex", "df_abd_m3_ex", "df_gon_m0_ex", "df_gon_m3_ex")) {
        if (anyDuplicated(get(nm)$SUBJID)) warning(nm, " has more than one row per participant", call. = FALSE)
}

if (EXPORT_INTERMEDIATE) {
        write_xlsx(
                list(characteristics = df_char_ex, hiv = df_hiv_ex,
                     lab_abdurafi_M0 = df_abd_m0_ex, lab_abdurafi_M3 = df_abd_m3_ex,
                     lab_gondar_M0 = df_gon_m0_ex, lab_gondar_M3 = df_gon_m3_ex),
                file.path(out_dir, "clinical_characteristics_participant_level.xlsx")
        )
}


# === 5. CLINICAL CHARACTERISTICS ==============================================

clinical_table <- bind_rows(
        # HIV
        describe_continuous("Time since HIV diagnosis at M3 (years)",
                            values_by_group(df_hiv_ex, "SUBJID", "HIVDUR_M3")),
        describe_categorical("ART history at M0",
                             values_by_group(df_hiv_ex, "SUBJID", "ARTHISTORY"),
                             levels = c("Currently on ART", "Never on ART", "Previously on ART")),
        describe_categorical("HIV RNA detectable at M0",
                             values_by_group(df_gon_m0_ex, "SUBJID", "HIVRES1"),
                             levels = c("Negative", "Positive"),
                             test = "chisq", drop_levels = "Invalid"),
        describe_continuous("HIV RNA at M0 (copies/mL)",
                            values_by_group(df_gon_m0_ex, "SUBJID", "HIVct")),
        describe_continuous("CD4 count at M0 (cells/µL)",
                            values_by_group(df_abd_m0_ex, "SUBJID", "CD4RES2")),

        # Clinical examination (M0)
        describe_continuous("BMI (kg/m²)",
                            values_by_group(df_char_ex, "SUBJID", "BMI")),
        describe_categorical("Splenomegaly",
                             values_by_group(df_char_ex, "SUBJID", "SPLEEN"),
                             levels = c("Yes", "No")),

        # Leish-DB components (M3)
        describe_categorical("rK39-RDT",
                             values_by_group(df_abd_m3_ex, "SUBJID", "RK39RES"),
                             levels = c("Negative", "Positive")),
        describe_categorical("rK39-ELISA",
                             values_by_group(df_gon_m3_ex, "SUBJID", "RK39RES1"),
                             levels = c("Negative", "Positive")),
        describe_continuous("rK39-ELISA titre",
                            values_by_group(df_gon_m3_ex, "SUBJID", "RK39RES2")),
        describe_categorical("DAT titre",
                             values_by_group(df_gon_m3_ex, "SUBJID", "DATSRES2"),
                             levels = c("Negative", "1/400", "1/800", "1/1600", "1/3200", ">1/3200")),
        describe_categorical("Urine KAtex",
                             values_by_group(df_gon_m3_ex, "SUBJID", "KATEXRES"),
                             levels = c("Negative", "1+", "2+", "3+")),
        describe_categorical("Blood PCR",
                             values_by_group(df_gon_m3_ex, "SUBJID", "LEISHRES1"),
                             levels = c("Negative", "Positive")),
        describe_continuous("Blood PCR Ct (positive samples)",
                            values_by_group(df_gon_m3_ex, "SUBJID", "LEISHRES2")[c("ALHIV", "PASTVL")],
                            test = "wilcoxon"),

        # Haematology (M3)
        describe_continuous("Haemoglobin",
                            values_by_group(df_abd_m3_ex, "SUBJID", "HGBRES2")),
        describe_continuous("Lymphocytes (/µL)",
                            values_by_group(df_abd_m3_ex, "SUBJID", "LYMRES3")),
        describe_continuous("Granulocytes (/µL)",
                            values_by_group(df_abd_m3_ex, "SUBJID", "GRARES3")),
        describe_continuous("Platelets (x10³/µL)",
                            values_by_group(df_abd_m3_ex, "SUBJID", "PLARES2"))
)

print(clinical_table, n = Inf, width = Inf)


# === 6. EXPORT ================================================================

write_xlsx(
        list(sociodemographic = socio_table, clinical = clinical_table),
        file.path(out_dir, "baseline_characteristics.xlsx")
)

sessionInfo()
