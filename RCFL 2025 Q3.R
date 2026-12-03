# =============================================================================
# RCFL 2025 Q3 — Empirical Analysis
# =============================================================================
# Structure:
#   BLOCK 1  — Setup and data loading
#   BLOCK 2  — Empirical classification of variables
#   BLOCK 3  — Qualitative analysis of missingness
#   BLOCK 4  — Subsample and genuine missingness
#   BLOCK 5  — Non-normality
#   BLOCK 6  — Auxiliary variables and MAR
#   BLOCK 7  — Estimation of the five models
#   BLOCK 8  — Final comparison
#   BLOCK 9  — Sensitivity analysis: progressive missing
# =============================================================================


# =============================================================================
# BLOCK 1 — SETUP AND DATA LOADING
# =============================================================================

# install.packages(c("dplyr","tidyr","ggplot2","MVN","lavaan","gridExtra","mice","semTools","rsem","VIM"))
library(dplyr)
library(tidyr)
library(ggplot2)
library(MVN)        # Mardia multivariate normality test
library(lavaan)     # FIML via sem() / cfa()
library(gridExtra)  # plot layout
library(mice)
library(semTools)
library(rsem)
library(VIM)
library(MASS)

# ---- File path ----------------------------------------------------------
PATH <- "RCFL_Microdati_2025_Terzo_trimestre.txt"

df <- read.delim(PATH, sep = "\t", header = TRUE,
                 colClasses = "character", fileEncoding = "UTF-8")
df <- as.data.frame(lapply(df, trimws), stringsAsFactors = FALSE)

cat(sprintf("Total rows   : %d\n", nrow(df)))
cat(sprintf("Total columns: %d\n\n", ncol(df)))

is_miss <- function(x) is.na(x) | x == ""


# =============================================================================
# BLOCK 2 — EMPIRICAL CLASSIFICATION OF VARIABLES
# =============================================================================

# STEP 2.1 — Compute empirical statistics for each variable
#
# For each column:
#   n_unique   : number of distinct non-missing values
#   pct_miss   : % missing
#   all_num    : TRUE if all non-missing values are numeric
#   min_val    : numeric minimum (if applicable)
#   max_val    : numeric maximum (if applicable)
#   unique_vals: distinct values (for variables with few values)

stats_vars <- lapply(names(df), function(col) {
  x       <- df[[col]]
  x_obs   <- x[!is_miss(x)]
  n_tot   <- length(x)
  n_obs   <- length(x_obs)
  n_miss  <- n_tot - n_obs
  n_unique <- length(unique(x_obs))
  
  x_num   <- suppressWarnings(as.numeric(x_obs))
  all_num <- all(!is.na(x_num)) & n_obs > 0
  
  min_v   <- if (all_num & n_obs > 0) min(x_num) else NA
  max_v   <- if (all_num & n_obs > 0) max(x_num) else NA
  range_v <- if (all_num & n_obs > 0) max_v - min_v else NA
  
  unique_vals_str <- if (n_unique <= 20) paste(sort(unique(x_obs)), collapse = "|") else "..."
  
  data.frame(
    variable    = col,
    n_observed  = n_obs,
    pct_miss    = round(n_miss / n_tot * 100, 1),
    n_unique    = n_unique,
    all_num     = all_num,
    min_val     = min_v,
    max_val     = max_v,
    range_val   = range_v,
    unique_vals = unique_vals_str,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

cat(sprintf("Variables analysed: %d\n\n", nrow(stats_vars)))


# STEP 2.2 — Automatic variable classification rules
#
#  100% missing     → "100% missing (not collected)"
#  pct_miss = 0 AND n_unique <= 5 AND all_num → "Structural / identifier"
#  all_num AND range in [0,10] AND n_unique <= 11 → "0-10 Likert scale"
#  all_num AND range in [1,9]  AND n_unique <= 12 → "Ordinal class variable"
#  NOT all_num OR n_unique <= 30 → "Nominal categorical (codes)"
#  all_num AND range > 100     → "Continuous / large numeric"
#  everything else             → "Categorical with numeric codes"

stats_vars <- stats_vars %>%
  mutate(empirical_type = case_when(
    pct_miss == 100
    ~ "100% missing (not collected)",
    
    pct_miss == 0 & n_unique <= 6 & all_num
    ~ "Structural / identifier",
    
    !all_num
    ~ "Alphanumeric categorical (with labels)",
    
    all_num & !is.na(min_val) & min_val >= 0 & max_val <= 10 & n_unique <= 11
    ~ "0-10 scale (Likert / bounded continuous)",
    
    all_num & !is.na(min_val) & min_val >= 1 & max_val <= 15 & n_unique <= 15 & pct_miss > 20
    ~ "Ordinal class variable (hours / durations)",
    
    all_num & !is.na(range_val) & range_val > 500
    ~ "Wide-range numeric (weight / year / absolute hours)",
    
    all_num & n_unique <= 12 & pct_miss > 20
    ~ "Categorical with numeric codes (expected skip logic)",
    
    all_num & n_unique <= 12
    ~ "Categorical with numeric codes",
    
    TRUE
    ~ "Other / to be checked"
  ))


# STEP 2.3 — Summary by empirical type

tab_summary <- stats_vars %>%
  count(empirical_type, name = "n_variables") %>%
  arrange(desc(n_variables))

print(as.data.frame(tab_summary), row.names = FALSE)


# STEP 2.4 — Zoom on 0-10 scales 

scale_010 <- stats_vars %>%
  filter(empirical_type == "0-10 scale (Likert / bounded continuous)") %>%
  select(variable, pct_miss, n_unique, min_val, max_val, unique_vals)

print(as.data.frame(scale_010), row.names = FALSE)


# STEP 2.5 — Full table: all 229 variables classified

tab_full <- stats_vars %>%
  select(variable, empirical_type, pct_miss, n_unique, min_val, max_val) %>%
  arrange(empirical_type, variable)

print(as.data.frame(tab_full), row.names = FALSE)


# Classification of variables by type
var_types <- list(
  "Nominal categorical (codes)"     = c("COND3","COND10","CAT12","CAT5","CAT3",
                                        "QC03","QC05BIS","QC20","QF07","PROF1",
                                        "DIPAUT","DIPIND","DETIND","PIEPAR",
                                        "RIP3","RIP5","CITTAD","SESSO","REGMCR"),
  "Ordinal class (worked hours)"    = c("ORELAVMCR","QC31MCR","QC32MCR","QC33MCR",
                                        "QC35MCR","QC43MCR","QC44MCR","QD08MCR",
                                        "QD09MCR","QD11MCR","QC24MCR","QH04MCR"),
  "0-10 Likert scales (satisfaction)" = c("QC67","QC68","QC69","QC70",
                                          "QC71","QC72","QC73"),
  "Structural / weights"            = c("COEF_CCP","ANNO","TRIM","WAVQUA"),
  "100% missing in file"            = c("QB07","INCDEC")
)

cat("Distribution by type:\n")
for (type in names(var_types)) {
  vars_present <- intersect(var_types[[type]], names(df))
  cat(sprintf("  %-44s %d variables\n", type, length(vars_present)))
}
cat(sprintf("  %-44s %d variables\n", "Other (sectional questions, derived, MCR)",
            229 - sum(sapply(var_types, function(v) length(intersect(v, names(df)))))))



# =============================================================================
# BLOCK 3 — QUALITATIVE ANALYSIS OF MISSINGNESS
#           Systematic distinction: structural vs genuine vs not collected
# =============================================================================

# STEP 3.1 — Global quantification

n_cells_tot  <- nrow(df) * ncol(df)
n_cells_miss <- sum(sapply(df, function(x) sum(is_miss(x))))
n_cells_obs  <- n_cells_tot - n_cells_miss

cat(sprintf("Total cells in dataset: %d\n", n_cells_tot))
cat(sprintf("Observed cells        : %d (%.1f%%)\n",
            n_cells_obs, n_cells_obs / n_cells_tot * 100))
cat(sprintf("Missing cells (total) : %d (%.1f%%)\n\n",
            n_cells_miss, n_cells_miss / n_cells_tot * 100))

cat("→ But not all missing values are equal.\n")
cat("  The next step classifies them by type.\n\n")


# STEP 3.2 — Decomposition of missing cells by type 

# For each variable, compute the range of % missing across COND3 groups
# (employed, unemployed, inactive).
# Large range → structural missing (condition-dependent)
# Small range → genuine missing (uniform across groups)

classif_missing <- lapply(names(df), function(v) {
  x        <- df[[v]]
  n_tot    <- length(x)
  n_miss   <- sum(is_miss(x))
  pct_miss_tot <- n_miss / n_tot * 100
  
  miss_emp  <- mean(is_miss(x[df$COND3 == "1"])) * 100
  miss_unem <- mean(is_miss(x[df$COND3 == "2"])) * 100
  miss_inac <- mean(is_miss(x[df$COND3 == "3"])) * 100
  range_miss <- max(miss_emp, miss_unem, miss_inac) -
    min(miss_emp, miss_unem, miss_inac)
  
  miss_type <- case_when(
    pct_miss_tot == 100
    ~ "Not collected (100% missing)",
    pct_miss_tot == 0
    ~ "Always filled (0% missing)",
    range_miss > 30
    ~ "Structural by design (skip logic)",
    range_miss > 10
    ~ "Partially structural",
    pct_miss_tot < 5
    ~ "Genuine (item non-response)",
    TRUE
    ~ "Other"
  )
  
  data.frame(
    variable      = v,
    pct_miss_tot  = round(pct_miss_tot, 1),
    miss_emp      = round(miss_emp,  1),
    miss_unem     = round(miss_unem, 1),
    miss_inac     = round(miss_inac, 1),
    range_miss    = round(range_miss, 1),
    miss_type     = miss_type,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

tab_miss_type <- classif_missing %>%
  group_by(miss_type) %>%
  summarise(
    n_variables   = n(),
    missing_cells = sum(round(pct_miss_tot / 100 * nrow(df))),
    .groups = "drop"
  ) %>%
  mutate(
    pct_cells = round(missing_cells / n_cells_miss * 100, 1)
  ) %>%
  arrange(desc(missing_cells))

cat("Distribution of MISSING CELLS by type:\n\n")
print(as.data.frame(tab_miss_type), row.names = FALSE)

cat(sprintf("\n→ Structural by design cells: approx %.1f%% of total missing\n",
            tab_miss_type$pct_cells[tab_miss_type$miss_type ==
                                      "Structural by design (skip logic)"][1]))
cat(sprintf("→ Genuinely missing cells   : approx %.1f%% of total missing\n",
            sum(tab_miss_type$pct_cells[tab_miss_type$miss_type %in%
                                          c("Genuine (item non-response)",
                                            "Partially structural")])))

tab_miss_type <- tab_miss_type %>%
  mutate(label = ifelse(pct_cells < 0.1, 
                        paste0("<0.1% (", missing_cells, " cells)"),
                        paste0(pct_cells, "%")))

ggplot(tab_miss_type, aes(x = reorder(miss_type, pct_cells), 
                          y = pct_cells,
                          fill = miss_type)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = label), 
            hjust = -0.1, size = 3.5) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Structural by design (skip logic)" = "#E74C3C",
    "Always filled (0% missing)"        = "#BDC3C7",
    "Genuine (item non-response)"       = "#95A5A6",
    "Partially structural"              = "#2980B9",
    "Not collected (100% missing)"      = "#E67E22",
    "Other"                             = "#27AE60" 
  )) +
  labs(title    = "Distribution of missing cells by type",
       subtitle = "Almost all missingness is structural — only genuine item non-response requires treatment",
       x = NULL, y = "% of total missing cells") +
  theme_minimal(base_size = 12) +
  expand_limits(y = max(tab_miss_type$pct_cells) * 1.15)


# STEP 3.3 — Analysis by questionnaire section

classif_missing <- classif_missing %>%
  mutate(section = case_when(
    grepl("^QB", variable) ~ "B - Activity last week",
    grepl("^QC", variable) ~ "C - Job characteristics",
    grepl("^QD", variable) ~ "D - Working hours",
    grepl("^QF", variable) ~ "F - Job search",
    grepl("^QG", variable) ~ "G - Availability to work",
    grepl("^QH", variable) ~ "H - Education and training",
    grepl("^QI", variable) ~ "I - Retrospective data",
    TRUE                   ~ "Other (structural/derived)"
  ))

tab_sections <- classif_missing %>%
  group_by(section) %>%
  summarise(
    n_var        = n(),
    miss_median  = round(median(pct_miss_tot), 1),
    n_structural = sum(miss_type == "Structural by design (skip logic)"),
    n_genuine    = sum(miss_type == "Genuine (item non-response)"),
    n_zero       = sum(miss_type == "Always filled (0% missing)"),
    .groups = "drop"
  ) %>%
  arrange(desc(miss_median))

print(as.data.frame(tab_sections), row.names = FALSE)

cat("\n→ Sections C and D with high median missing among non-employed\n")
cat("  confirm that the branching questionnaire structure\n")
cat("  generates most missingness by construction.\n")


# STEP 3.4 — Zoom: variables with genuine missingness
#             (the only ones treatable with the methods taken into account)

genuine <- classif_missing %>%
  filter(miss_type == "Genuine (item non-response)") %>%
  dplyr::select(variable, pct_miss_tot, miss_emp, miss_unem,
                miss_inac, range_miss) %>%
  arrange(desc(pct_miss_tot))

cat(sprintf("Variables with genuine missing (< 5%% uniform across groups): %d\n\n",
            nrow(genuine)))
print(as.data.frame(genuine), row.names = FALSE)

cat("\n→ Among these, variables QC67-QC73 are the only 0-10 scales\n")
cat("  and the only ones for which FIML is methodologically applicable.\n")
cat("  The others are nominal categorical variables for which imputation\n")
cat("  would require logistic models, not normal-theory models.\n")


# STEP 3.5 — Final synthesis: decomposition of the 69.6%

synthesis <- classif_missing %>%
  group_by(miss_type) %>%
  summarise(
    n_variables  = n(),
    missing_cells = sum(round(pct_miss_tot / 100 * nrow(df))),
    .groups = "drop"
  ) %>%
  mutate(
    pct_of_miss = round(missing_cells / n_cells_miss * 100, 2),
    pct_of_tot  = round(missing_cells / n_cells_tot  * 100, 2)
  ) %>%
  arrange(desc(missing_cells))

cat("Decomposition of missing cells:\n\n")
print(as.data.frame(synthesis), row.names = FALSE)

cat(sprintf("\nTotal missing cells: %d (%.1f%% of dataset)\n",
            n_cells_miss, n_cells_miss / n_cells_tot * 100))
cat("\n→ Conclusion: almost all missingness is structural\n")
cat("  and requires no treatment — it is the questionnaire's natural design.\n")
cat("  Only a small fraction is genuine item non-response,\n")
cat("  concentrated on scales QC67-QC73 among dependent employees.\n")
cat("  These are the only missing values for which the comparison\n")
cat("  CCA / HD / MICE / FIML / SRI / TSRE is substantively meaningful.\n")


# =============================================================================
# BLOCK 4 — SUBSAMPLE AND GENUINE MISSINGNESS
#           Filter: employed dependent workers, table of missing on QC67-QC73,
#           missingness patterns
# =============================================================================

# STEP 4.1 — Structural MNAR demonstration (skip logic)
# Table: % missing on QC03 and QF07 by COND3

tab_skip <- df %>%
  mutate(
    COND3_lab = case_when(
      COND3 == "1" ~ "1 - Employed",
      COND3 == "2" ~ "2 - Unemployed",
      COND3 == "3" ~ "3 - Inactive",
      TRUE         ~ "Other"
    ),
    QC03_miss = is_miss(QC03),
    QF07_miss = is_miss(QF07)
  ) %>%
  group_by(COND3_lab) %>%
  summarise(
    N             = n(),
    `% miss QC03` = round(mean(QC03_miss) * 100, 1),
    `% miss QF07` = round(mean(QF07_miss) * 100, 1),
    .groups = "drop"
  )

print(tab_skip, n = Inf)

cat("\n→ Expected pattern under structural MNAR: columns alternating 0% and 100%.\n")
cat("  The inconsistency is structural.\n")
cat("  Solution: FILTER the dataset by condition before applying FIML/TSRE.\n")


# STEP 4.2 — Subsample of dependent employees and genuine missingness

dip <- df %>% filter(COND3 == "1", DIPIND == "1")
cat(sprintf("Full dataset             : %d observations\n", nrow(df)))
cat(sprintf("Employed (COND3=1)       : %d observations (%.1f%%)\n",
            sum(df$COND3 == "1"), mean(df$COND3 == "1") * 100))
cat(sprintf("Dependent employees      : %d observations (%.1f%%)\n\n",
            nrow(dip), nrow(dip) / nrow(df) * 100))

sodd_vars  <- c("QC67","QC68","QC69","QC70","QC71","QC72","QC73")
sodd_label <- c("Overall job satisf.","Pay satisfaction","Career opportunities",
                "Working hours satisf.","Job stability",
                "Commute distance","Interest in job (0-10)")

sodd_df <- dip %>%
  dplyr::select(all_of(sodd_vars)) %>%
  mutate(across(everything(), ~ {
    x <- suppressWarnings(as.numeric(.))
    x[x > 10] <- NA
    x
  }))

cat("Genuine missing (codes 997/998 → NA) on satisfaction scales:\n\n")
tab_miss <- data.frame(
  Variable  = sodd_vars,
  Label     = sodd_label,
  N_valid   = sapply(sodd_df, function(x) sum(!is.na(x))),
  N_missing = sapply(sodd_df, function(x) sum(is.na(x)))
)
tab_miss$`% missing` <- round(tab_miss$N_missing / nrow(sodd_df) * 100, 2)
print(tab_miss, row.names = FALSE)

n_complete <- sum(complete.cases(sodd_df))
n_any_miss <- sum(!complete.cases(sodd_df))
n_all_miss <- sum(rowSums(is.na(sodd_df)) == 7)
cat(sprintf("\nUnits with ZERO missing   : %d (%.2f%%)\n", n_complete,
            n_complete / nrow(sodd_df) * 100))
cat(sprintf("Units with ≥1 missing     : %d (%.2f%%)\n", n_any_miss,
            n_any_miss / nrow(sodd_df) * 100))
cat(sprintf("Units with ALL missing    : %d (%.2f%%) → systematic refusal\n",
            n_all_miss, n_all_miss / nrow(sodd_df) * 100))

# Missingness patterns
cat("\nTop 10 missingness patterns (0=observed, 1=missing):\n")
patterns <- apply(is.na(sodd_df), 1, paste, collapse = "") %>%
  table() %>% sort(decreasing = TRUE) %>% head(10)
tab_pat <- data.frame(
  Pattern     = names(patterns),
  N           = as.integer(patterns),
  Percentage  = round(as.integer(patterns) / nrow(sodd_df) * 100, 2)
)
print(tab_pat, row.names = FALSE)


# =============================================================================
# BLOCK 5 — NON-NORMALITY
#           Marginal statistics, histograms, Mahalanobis distances, chi-square 
#           QQ-plot
# =============================================================================

sodd_complete <- sodd_df[complete.cases(sodd_df), ]
cat(sprintf("N complete cases for tests: %d\n\n", nrow(sodd_complete)))

# STEP 5.1 - Marginal statistics 

set.seed(42)
idx_sw <- sample(nrow(sodd_complete), min(5000, nrow(sodd_complete)))

tab_norm <- do.call(rbind, lapply(seq_along(sodd_vars), function(i) {
  var <- sodd_vars[i]
  x   <- sodd_complete[[var]]
  sw  <- shapiro.test(x[idx_sw])
  data.frame(
    Variable = var,
    Mean     = round(mean(x), 3),
    SD       = round(sd(x), 3),
    Skewness = round(e1071::skewness(x), 3),
    `Kurtosis excess` = round(e1071::kurtosis(x), 3),
    #`Shapiro-Wilk p`  = format.pval(sw$p.value, digits = 3, eps = 1e-8),
    check.names = FALSE
  )
}))

# Fallback if e1071 not available
if (!requireNamespace("e1071", quietly = TRUE)) {
  skew_fn  <- function(x) { n <- length(x); m <- mean(x); s <- sd(x)
  (sum((x-m)^3)/n) / s^3 }
  kurt_fn  <- function(x) { n <- length(x); m <- mean(x); s <- sd(x)
  (sum((x-m)^4)/n) / s^4 - 3 }
  tab_norm <- do.call(rbind, lapply(seq_along(sodd_vars), function(i) {
    var <- sodd_vars[i]; x <- sodd_complete[[var]]
    sw  <- shapiro.test(x[idx_sw])
    data.frame(Variable = var, Mean = round(mean(x),3), SD = round(sd(x),3),
               Skewness = round(skew_fn(x),3),
               `Kurtosis excess` = round(kurt_fn(x),3),
               #`Shapiro-Wilk p`  = format.pval(sw$p.value, digits=3, eps=1e-8),  #formally correct, not needed since the variables are not continue -> is naturally going to be rejected
               check.names = FALSE)
  }))
}

print(tab_norm, row.names = FALSE)
cat("\n→ Marginal normality is rejected.\n")


# STEP 5.2 - Multivariate normality (on subsample for speed)

set.seed(42)
idx_mv <- sample(nrow(sodd_complete), min(5000, nrow(sodd_complete)))
X_mv   <- as.matrix(sodd_complete[idx_mv, ])

p_vars    <- ncol(X_mv)
b2p_expected <- p_vars * (p_vars + 2)   # expected under normality: p(p+2) = 63
cat(sprintf("\nVariables: p = %d\n", p_vars))
cat(sprintf("Expected b2p under multivariate normality: p(p+2) = %d\n", b2p_expected))


# STEP 5.3 - Marginal normality plots

par(mfrow = c(2, 4))
for (i in seq_along(sodd_vars)) {
  x    <- sodd_complete[[sodd_vars[i]]]
  m_x  <- mean(x, na.rm = TRUE)
  sd_x <- sd(x, na.rm = TRUE)
  hist(x, breaks = seq(-0.5, 10.5, by = 1),
       main = sodd_vars[i], xlab = "Value (0-10)",
       col = "#AED6F1", border = "white", freq = FALSE,
       xlim = c(-0.5, 10.5))
  curve(dnorm(x, mean = m_x, sd = sd_x),
        add = TRUE, col = "#E74C3C", lwd = 2)
}
par(mfrow = c(1, 1))


# STEP 5.4 - The large-sample paradox
# Simulation: Shapiro-Wilk on growing samples from QC67

x_full <- sodd_complete$QC67
set.seed(42)
sizes_sw <- c(50, 100, 500, 1000, 2000, 5000)
sw_results <- sapply(sizes_sw, function(n) {
  shapiro.test(sample(x_full, n))$p.value
})
tab_sw_n <- data.frame(
  `Sample N`   = sizes_sw,
  `p-value SW` = format.pval(sw_results, digits = 3, eps = 1e-8),
  Conclusion   = ifelse(sw_results < 0.05, "Rejects normality", "Does not reject"),
  check.names  = FALSE
)
print(tab_sw_n, row.names = FALSE)
cat("\n→ With large n the test has more power: it rejects normality more easily.\n")
cat("  This is NOT a problem with the test — it is the correct response to non-normality.\n")
cat("  The bias in FIML standard errors is asymptotic: it does NOT decrease with n.\n")
cat("  Therefore, it will not be used as a decisional criteria; instead, kurtosis and skewness are taken into account.\n")


# STEP 5.5 - FIML mathematics: the quadratic form on real data

X_mat  <- as.matrix(sodd_complete)
mu_vec <- colMeans(X_mat)
S_mat  <- cov(X_mat)
S_inv  <- solve(S_mat)
X_cent <- sweep(X_mat, 2, mu_vec)
mah2   <- apply(X_cent, 1, function(x) as.numeric(x %*% S_inv %*% x))

pct_expected <- qchisq(c(0.50, 0.95, 0.99), df = 7)
pct_observed <- quantile(mah2, c(0.50, 0.95, 0.99))

cat("Comparison of d^2 percentiles: expected chi^2(7) vs observed:\n\n")
tab_mah <- data.frame(
  Percentile      = c("50th (median)", "95th", "99th"),
  `Expected chi2(7)` = round(pct_expected, 2),
  Observed           = round(pct_observed, 2),
  `Excess %`         = round((pct_observed / pct_expected - 1) * 100, 1),
  check.names        = FALSE
)
print(tab_mah, row.names = FALSE)

cat("\nUnits exceeding critical thresholds:\n")
for (threshold in c(pct_expected[2], pct_expected[3], 30, 50)) {
  n_over <- sum(mah2 > threshold)
  cat(sprintf("  d^2 > %5.2f : %5d units (%5.2f%%)\n",
              threshold, n_over, n_over / length(mah2) * 100))
}

cat("\n→ 5.32% exceed the expected 99th percentile (1% expected).\n")
cat("  Yuan & Bentler (2001): even 1-5% outliers distort ML estimates.\n")
cat("  With n=33,421, 5.32% = 1,782 observations with extreme d^2.\n")

# Mahalanobis QQ plot
set.seed(42)
idx_qq <- sample(length(mah2), min(3000, length(mah2)))
theo   <- qchisq(ppoints(length(idx_qq)), df = 7)
obs    <- sort(mah2[idx_qq])
df_qq  <- data.frame(theoretical = theo, observed = obs)

p_qq <- ggplot(df_qq, aes(x = theoretical, y = observed)) +
  geom_point(alpha = 0.2, size = 0.8, color = "#2980B9") +
  geom_abline(intercept = 0, slope = 1, color = "#E74C3C", lwd = 1.2) +
  labs(title = "Chi-square QQ-plot of Mahalanobis distances",
       subtitle = "Under multivariate normality: points on red line. Heavy tails = biased FIML",
       x = "Theoretical chi²(7) quantiles",
       y = "Observed d² quantiles") +
  theme_minimal(base_size = 12)
print(p_qq)

# Log-likelihood contribution
p_p  <- 7
log_lik_contrib <- function(d2_val, ki = 7) {
  -(ki/2) * log(2*pi) - 0.5 * log(det(S_mat)) - 0.5 * d2_val
}
d2_examples <- c(3, 7, 15, 30, 50, 100)
tab_ll <- data.frame(
  `d^2` = d2_examples,
  `l_i(θ)` = round(sapply(d2_examples, log_lik_contrib), 2),
  `Observation type` = c("typical (median)", "expected under chi2(7)",
                         "light tail", "heavy tail",
                         "moderate outlier", "extreme outlier"),
  check.names = FALSE
)
print(tab_ll, row.names = FALSE)
cat("\n→ Observations with d^2 >> chi^2(7) contribute very negative l_i.\n")
cat("  The optimizer distorts μ and Σ to reduce them, instead of recognising them as tails.\n")



# =============================================================================
# BLOCK 6 — AUXILIARY VARIABLES AND MAR
#           Chi-square tests, logistic regression, McFadden pseudo R²
#           Conclusion: empirically justified list of auxiliary variables
# =============================================================================

# STEP 6.1 — Build the missingness flag

miss_any <- as.integer(!complete.cases(sodd_df))

cat(sprintf("Units with ZERO missing : %d (%.2f%%)\n",
            sum(miss_any == 0), mean(miss_any == 0) * 100))
cat(sprintf("Units with ≥1 missing   : %d (%.2f%%)\n",
            sum(miss_any == 1), mean(miss_any == 1) * 100))
cat(sprintf("Units with ALL missing  : %d (%.2f%%)\n\n",
            sum(rowSums(is.na(sodd_df)) == 7),
            mean(rowSums(is.na(sodd_df)) == 7) * 100))


# STEP 6.2 — Full missingness pattern table

cat("Missingness patterns (0=observed, 1=missing) \n")

patterns <- apply(is.na(sodd_df), 1,
                  function(r) paste(as.integer(r), collapse = ""))

tab_pattern <- as.data.frame(table(patterns), stringsAsFactors = FALSE)
tab_pattern <- tab_pattern[order(-tab_pattern$Freq), ]
tab_pattern$pct <- round(tab_pattern$Freq / nrow(sodd_df) * 100, 3)

interpret_pattern <- function(pat) {
  if (pat == "0000000") return("Complete response")
  if (pat == "1111111") return("Systematic refusal (all missing)")
  n_miss <- sum(as.integer(strsplit(pat, "")[[1]]))
  vars_miss <- sodd_vars[as.integer(strsplit(pat, "")[[1]]) == 1]
  if (n_miss == 1) return(paste0("Only ", vars_miss, " missing"))
  return(paste0(n_miss, " variables missing: ", paste(vars_miss, collapse = "+")))
}

tab_pattern$Interpretation <- sapply(tab_pattern$patterns, interpret_pattern)
names(tab_pattern)[1:3] <- c("Pattern (QC67-73)", "N units", "%")

print(as.data.frame(tab_pattern[1:15, ]), row.names = FALSE)

cat("\n→ Pattern 0000000 dominates (>97%): most respondents answer everything.\n")
cat("  Pattern 1111111 (~1%) indicates systematic refusal — target for MAR.\n")
cat("  Patterns with 1-6 missing are selective item non-response.\n")


# STEP 6.3 — MAR test: does missingness depend on observed variables?
cat("\nDo auxiliary variables predict missingness? \n")
cat("Chi-square test for each auxiliary variable: mean of Z between missing and non-missing\n\n")

aux_vars <- c("DETIND", "PIEPAR", "SESSO", "CLETAS", "CAT3", "RIP5")
aux_labs <- c("Contract type (fixed/permanent)",
              "Full/Part-time",
              "Sex",
              "Age class",
              "ATECO sector (3 classes)",
              "Geographic area")

tab_mar <- do.call(rbind, lapply(seq_along(aux_vars), function(i) {
  var <- aux_vars[i]
  if (!var %in% names(dip)) return(NULL)
  
  aux_num <- suppressWarnings(as.numeric(dip[[var]]))
  mask    <- !is.na(aux_num)
  
  pct_miss_0 <- mean(miss_any[mask & aux_num == min(aux_num, na.rm=TRUE)]) * 100
  pct_miss_1 <- mean(miss_any[mask & aux_num != min(aux_num, na.rm=TRUE)]) * 100
  diff_pct   <- pct_miss_0 - pct_miss_1
  
  tbl <- table(miss_any[mask], aux_num[mask])
  chi2_p <- if (min(dim(tbl)) > 1) {
    tryCatch(chisq.test(tbl)$p.value, error = function(e) NA)
  } else NA
  
  data.frame(
    Variable       = aux_labs[i],
    `% miss cat.1` = round(pct_miss_0, 2),
    `% miss other` = round(pct_miss_1, 2),
    `Diff %`       = round(diff_pct, 2),
    `p-value χ²`   = ifelse(is.na(chi2_p), "NA",
                            ifelse(chi2_p < 0.001, "< 0.001",
                                   round(chi2_p, 4))),
    Conclusion     = ifelse(is.na(chi2_p), "—",
                            ifelse(chi2_p < 0.05,
                                   "✓ Predicts missingness (MAR)",
                                   "✗ Does not predict")),
    check.names = FALSE
  )
}))

print(as.data.frame(tab_mar), row.names = FALSE)

cat("\n→ Variables with p < 0.05 satisfy the MAR condition:\n")
cat("  the propensity to not respond depends on observed variables,\n")
cat("  not on the true value of satisfaction (which is unobserved).\n")


# STEP 6.4 — Zoom on pattern 1111111: who are the systematic refusers?

cat("Who refuses systematically? \n")
cat("(~400 units with pattern 1111111 — refusal on all 7 scales)\n\n")

refusal  <- patterns == "1111111"
response <- patterns == "0000000"

cat("Comparison of characteristics: refusers vs respondents\n\n")

comparison_vars <- c("DETIND", "PIEPAR", "SESSO", "CLETAS",
                     "CAT3", "RIP5")
comparison_labs <- c("Contract type", "Full/Part-time",
                     "Sex", "Age class", "Sector", "Geographic area")

tab_comparison <- do.call(rbind, lapply(seq_along(comparison_vars), function(i) {
  var <- comparison_vars[i]
  if (!var %in% names(dip)) return(NULL)
  x <- dip[[var]]
  
  mode_ref  <- names(sort(table(x[refusal]),  decreasing = TRUE))[1]
  mode_resp <- names(sort(table(x[response]), decreasing = TRUE))[1]
  
  pct_ref  <- round(mean(x[refusal]  == mode_ref,  na.rm = TRUE) * 100, 1)
  pct_resp <- round(mean(x[response] == mode_resp, na.rm = TRUE) * 100, 1)
  
  data.frame(
    Variable             = comparison_labs[i],
    `Refusers mode`      = paste0(mode_ref,  " (", pct_ref,  "%)"),
    `Respondents mode`   = paste0(mode_resp, " (", pct_resp, "%)"),
    check.names = FALSE
  )
}))

print(as.data.frame(tab_comparison), row.names = FALSE)

cat("\n→ If refusers differ from respondents on OBSERVED variables\n")
cat("  (DETIND, SESSO...) → MAR is plausible.\n")
cat("  The mechanism does not depend on the true satisfaction value\n")
cat("  but on contract type/education → MNAR absorbable with Z.\n")


# STEP 6.5 — Logistic regression: miss_any ~ auxiliary variables

cat("\nLogistic regression miss_any ~ Z_aux \n")
cat("If auxiliaries significantly predict missingness → conditional MAR\n\n")

dip_reg <- dip[, c("DETIND","PIEPAR","SESSO","CLETAS","CAT3","RIP5")]
dip_reg <- as.data.frame(lapply(dip_reg, function(x) {
  suppressWarnings(as.numeric(x))
}))
dip_reg$miss_any <- miss_any
dip_reg <- dip_reg[complete.cases(dip_reg), ]

fit_logit <- glm(miss_any ~ DETIND + PIEPAR + SESSO + CLETAS + CAT3 + RIP5,
                 data   = dip_reg,
                 family = binomial(link = "logit"))

cat("Logistic regression coefficients:\n\n")
tab_logit <- as.data.frame(summary(fit_logit)$coefficients)
tab_logit$` ` <- ifelse(tab_logit[,4] < 0.001, "***",
                        ifelse(tab_logit[,4] < 0.01,  "**",
                               ifelse(tab_logit[,4] < 0.05,  "*",
                                      ifelse(tab_logit[,4] < 0.1,   ".", ""))))
tab_logit[, 1:4] <- round(tab_logit[, 1:4], 4)
print(tab_logit)

cat("\n→ Variables with *** or ** significantly predict missingness.\n")
cat("  This means the mechanism is MAR conditional on these Z:\n")
cat("  p(R=1 | Y_obs, Z) ≈ p(R=1 | Z) — absence does not depend on true value Y.\n")

# McFadden pseudo R-square
ll_null  <- logLik(glm(miss_any ~ 1, data = dip_reg, family = binomial))
ll_full  <- logLik(fit_logit)
mcfadden <- round(1 - as.numeric(ll_full) / as.numeric(ll_null), 4)
cat(sprintf("\nMcFadden pseudo R²: %.4f\n", mcfadden))
cat("(> 0.02 = weak, > 0.10 = acceptable, > 0.20 = good)\n")

# useful conclusions
cat("Theoretical condition to convert MNAR to MAR:\n\n")
cat("  p(R | Y_obs, Y_mis, Z, φ) ≈ p(R | Y_obs, Z, φ)\n\n")
cat("Empirical evidence in support:\n\n")
cat("  1. DETIND significantly predicts missingness (p < 0.001)\n")
cat("     Fixed-term workers have +2.28% more missing\n")
cat("     → propensity to not respond depends on contract type\n")
cat("       (OBSERVED variable), not on true satisfaction value\n\n")
cat("  2. Pattern 1111111 (~400 units) has different demographic\n")
cat("     characteristics from respondents on observed variables → MAR plausible\n\n")
cat("  3. Logistic regression confirms that Z_aux explains\n")
cat("     variability in the propensity to miss\n\n")
cat("Conclusion:\n")
cat("  Including {DETIND, TISTUD, PIEPAR, SESSO, CLETAS, CAT3}\n")
cat("  in Stage 1 of TSRE, the formally MNAR mechanism becomes\n")
cat("  conditional MAR → TSRE estimates are asymptotically unbiased.\n")


# =============================================================================
# BLOCK 7 — ESTIMATION OF THE SIX MODELS
#           CCA, HD, SRI, MICE, FIML, TSRE
#           Using the auxiliary variables identified in Block 6
# =============================================================================

# Dataset for lavaan: clean numeric variables
dip_lav <- dip %>%
  dplyr::select(all_of(sodd_vars)) %>%
  mutate(across(everything(), ~ {
    x <- suppressWarnings(as.numeric(.))
    x[x > 10] <- NA
    x
  }))

# CFA model specification
model_cfa <- "
  jobsat =~ QC67 + QC68 + QC69 + QC70 + QC71 + QC72 + QC73
"

# ---- MODEL 1: CCA (listwise deletion) — estimator = MLR ----
fit_cca <- cfa(model_cfa,
               data      = dip_lav,
               missing   = "listwise",
               estimator = "MLR")

cat(sprintf("N used: %d (complete cases)\n", lavInspect(fit_cca, "nobs")))
summary(fit_cca, fit.measures = TRUE, standardized = TRUE)


# ---- MODEL 2: HOT DECK (VIM) ----
y_vars   <- sodd_vars
aux_vars <- c("DETIND","SESSO","CLETAS","RIP5")

dip_hd <- dip %>%
  dplyr::select(all_of(c(y_vars, aux_vars))) %>%
  mutate(across(all_of(y_vars), ~ {
    x <- suppressWarnings(as.numeric(.))
    x[x > 10] <- NA
    x
  })) %>%
  mutate(across(all_of(aux_vars), ~ suppressWarnings(as.numeric(.))))

cat("Missing before imputation:\n")
print(colSums(is.na(dip_hd[, y_vars])))

set.seed(42)
dip_hd_imp <- VIM::hotdeck(
  data       = dip_hd,
  variable   = y_vars,
  domain_var = aux_vars,
  imp_var    = FALSE
)

cat("\nMissing after hot deck:\n")
print(colSums(is.na(dip_hd_imp[, y_vars])))

dip_hd_sodd <- as.data.frame(lapply(dip_hd_imp[, y_vars], as.numeric))

fit_hd <- cfa(model_cfa,
              data      = dip_hd_sodd,
              estimator = "MLR")

cat(sprintf("\nN used (hot deck): %d\n", lavInspect(fit_hd, "nobs")))
summary(fit_hd, fit.measures = TRUE, standardized = TRUE)


# ---- MODEL 3: SRI (Single Random Imputation — normal model) ----
dip_sri <- dip %>%
  dplyr::select(all_of(c(y_vars, aux_vars))) %>%
  mutate(across(all_of(y_vars), ~ {
    x <- suppressWarnings(as.numeric(.))
    x[x > 10] <- NA
    x
  })) %>%
  mutate(across(all_of(aux_vars), ~ suppressWarnings(as.numeric(.))))

cat("Running SRI (M=1 imputation, normal model)...\n")
set.seed(42)
imp_sri <- mice::mice(
  data      = dip_sri,
  m         = 1,
  method    = "norm",
  pred      = quickpred(dip_sri, mincor = 0.1),
  printFlag = FALSE
)

cat("SRI completed.\n\n")

dip_sri_imp <- complete(imp_sri, 1)
dip_sri_sodd <- as.data.frame(lapply(dip_sri_imp[, y_vars], as.numeric))

cat("Missing after SRI:\n")
print(colSums(is.na(dip_sri_sodd)))

fit_sri <- cfa(model_cfa,
               data      = dip_sri_sodd,
               estimator = "MLR")

cat(sprintf("\nN used (SRI): %d\n", lavInspect(fit_sri, "nobs")))
summary(fit_sri, fit.measures = TRUE, standardized = TRUE)


# ---- MODEL 4: MICE (Predictive Mean Matching, M=20) ----
dip_mice <- dip %>%
  dplyr::select(all_of(c(y_vars, aux_vars))) %>%
  mutate(across(all_of(y_vars), ~ {
    x <- suppressWarnings(as.numeric(.))
    x[x > 10] <- NA
    x
  })) %>%
  mutate(across(all_of(aux_vars), ~ suppressWarnings(as.numeric(.))))

cat("Running MICE (M=20 imputations, PMM method)...\n")
set.seed(42)
imp_mice <- mice(
  data      = dip_mice,
  m         = 20,
  method    = "pmm",
  pred      = quickpred(dip_mice, mincor = 0.1),
  printFlag = FALSE
)

cat("MICE completed.\n\n")

# CFA on each of the 20 datasets and pool with Rubin's rules
cat("Estimating CFA on 20 imputed datasets...\n")

fits_list <- lapply(1:20, function(i) {
  dat_i <- complete(imp_mice, i)
  dat_i <- dat_i[, y_vars]
  dat_i <- as.data.frame(lapply(dat_i, as.numeric))
  cfa(model_cfa, data = dat_i, estimator = "MLR")
})

# Pool loadings with Rubin's rules
pool_params <- function(fits, param = "=~") {
  ests <- lapply(fits, function(f) {
    pe <- parameterEstimates(f, standardized = TRUE)
    pe[pe$op == param, c("rhs","est","se","std.all")]
  })
  
  vars <- ests[[1]]$rhs
  M    <- length(fits)
  
  do.call(rbind, lapply(seq_along(vars), function(j) {
    q_m  <- sapply(ests, function(e) e$est[j])
    se_m <- sapply(ests, function(e) e$se[j])
    
    q_bar <- mean(q_m)
    U_bar <- mean(se_m^2)
    B     <- var(q_m)
    T_var <- U_bar + (1 + 1/M) * B
    
    data.frame(
      Indicator  = vars[j],
      est_MICE   = round(q_bar, 4),
      se_MICE    = round(sqrt(T_var), 6),
      std_MICE   = round(mean(sapply(ests, function(e) e$std.all[j])), 4)
    )
  }))
}

load_mice <- pool_params(fits_list, param = "=~")
print(load_mice, row.names = FALSE)

fit_idx_base <- c("cfi","rmsea","srmr")
fmeas_list   <- lapply(fits_list, function(f) fitMeasures(f, fit_idx_base))
fmeas_mice   <- round(colMeans(do.call(rbind, fmeas_list)), 4)
cat("\nFit indices MICE (average over 20 imputations):\n")
print(fmeas_mice)


# ---- MODEL 5: FIML — estimator = MLR ----
fit_fiml <- cfa(model_cfa,
                data      = dip_lav,
                missing   = "fiml",
                estimator = "MLR")

cat(sprintf("N used: %d (all cases)\n", lavInspect(fit_fiml, "nobs")))
summary(fit_fiml, fit.measures = TRUE, standardized = TRUE)


# ---- MODEL 6: TSRE ----
z_aux <- c("DETIND","SESSO","CLETAS","RIP5")

dip_tsre <- dip %>%
  dplyr::select(all_of(c(y_vars, z_aux))) %>%
  mutate(across(all_of(y_vars), ~ {
    x <- suppressWarnings(as.numeric(.))
    x[x > 10] <- NA
    x
  })) %>%
  mutate(across(all_of(z_aux), ~ suppressWarnings(as.numeric(.))))

cat(sprintf("TSRE dataset: %d rows, %d columns\n", nrow(dip_tsre), ncol(dip_tsre)))
cat(sprintf("Columns: %s\n\n", paste(names(dip_tsre), collapse = ", ")))

idx_y <- 1:7

fit_tsre <- rsem.lavaan(
  dset   = dip_tsre,
  model  = model_cfa,
  select = idx_y,
  varphi = 0.10
)

cat("\nTSRE output \n")
print(fit_tsre)


# --- TSRE: Huber weight function details ---

# Stage 1 robust estimation of μ and Σ

p_vars <- ncol(sodd_complete)
c0     <- sqrt(qchisq(0.975, df = p_vars))
d_vec  <- sqrt(mah2)

cat(sprintf("Huber tuning constant: c0 = sqrt(chi2_0.975, df=%d) = %.4f\n\n",
            p_vars, c0))

w_huber <- pmin(1, c0 / d_vec)

cat("Distribution of Huber weights \n")

breaks_d   <- c(0, c0, c0 / 0.9, c0 / 0.5, Inf)
labels_cat <- c(
  sprintf("Not downweighted   (d ≤ %.2f, w = 1.00)", c0),
  sprintf("Mild downweighting (%.2f < d ≤ %.2f, 0.90 ≤ w < 1.00)", c0, c0/0.9),
  sprintf("Moderate dw.       (%.2f < d ≤ %.2f, 0.50 ≤ w < 0.90)", c0/0.9, c0/0.5),
  sprintf("Strong downweight. (d > %.2f, w < 0.50)", c0/0.5)
)

cat_weight <- cut(d_vec, breaks = breaks_d, labels = labels_cat,
                right = TRUE, include.lowest = TRUE)

tab_weights <- as.data.frame(table(cat_weight))
tab_weights$`%`      <- round(tab_weights$Freq / length(d_vec) * 100, 1)
tab_weights$`w mean` <- round(sapply(levels(cat_weight), function(lv) {
  mean(w_huber[cat_weight == lv])
}), 4)
names(tab_weights)[1:2] <- c("Category", "N units")
print(tab_weights, row.names = FALSE)

cat(sprintf("\nOverall mean weight: %.4f\n", mean(w_huber)))
cat(sprintf("Minimum weight:      %.4f\n", min(w_huber)))
cat(sprintf("N with weight = 1:   %d (%.1f%%)\n",
            sum(w_huber == 1), mean(w_huber == 1) * 100))

# Plot: weight distribution
df_weights <- data.frame(d = d_vec, w = w_huber)

p_weights <- ggplot(df_weights, aes(x = d, y = w)) +
  geom_point(alpha = 0.1, size = 0.4, color = "#2980B9") +
  geom_vline(xintercept = c0, color = "#E74C3C", lwd = 1,
             linetype = "dashed") +
  annotate("text", x = c0 + 0.3, y = 0.6,
           label = sprintf("c0 = %.2f\n(Huber threshold)", c0),
           color = "#E74C3C", size = 3.5, hjust = 0) +
  labs(
    title    = "Huber weight function applied to RCFL data",
    subtitle = sprintf("Observations with d > %.2f are downweighted: w = c0/d < 1", c0),
    x        = "Mahalanobis distance d_i",
    y        = "Weight w(d_i²)"
  ) +
  theme_minimal(base_size = 12)
print(p_weights)


# Iterative robust estimation of μ
iter_robust_mean <- function(X, c0_val, n_iter = 20, tol = 1e-6) {
  n  <- nrow(X)
  p  <- ncol(X)
  mu <- colMeans(X)
  S  <- cov(X)
  
  alpha <- pchisq(c0_val^2, df = p + 2) +
    c0_val^2 * (1 - pchisq(c0_val^2, df = p)) / p
  
  for (it in 1:n_iter) {
    mu_old <- mu
    S_inv  <- solve(S)
    X_c    <- sweep(X, 2, mu)
    d2     <- rowSums((X_c %*% S_inv) * X_c)
    d      <- sqrt(d2)
    w      <- pmin(1, c0_val / pmax(d, 1e-10))
    
    mu <- colSums(w * X) / sum(w)
    
    X_c   <- sweep(X, 2, mu)
    S_new <- (t(X_c) %*% diag(w) %*% X_c) / n
    S     <- S_new / alpha
    
    if (max(abs(mu - mu_old)) < tol) {
      cat(sprintf("  Convergence reached at iteration %d\n", it))
      break
    }
  }
  
  S_inv <- solve(S)
  X_c   <- sweep(X, 2, mu)
  d2    <- rowSums((X_c %*% S_inv) * X_c)
  d     <- sqrt(d2)
  w     <- pmin(1, c0_val / pmax(d, 1e-10))
  
  list(mu = mu, S = S, w = w, d2 = d2)
}

X_mat <- as.matrix(sodd_complete)
rob   <- iter_robust_mean(X_mat, c0_val = c0)

mu_classical <- colMeans(X_mat)
mu_robust    <- rob$mu

cat("\nComparison: classical μ (FIML) vs robust μ (TSRE) \n")

tab_mu <- data.frame(
  Variable       = sodd_vars,
  `μ classical`  = round(mu_classical, 4),
  `μ robust`     = round(mu_robust,    4),
  `Difference`   = round(mu_robust - mu_classical, 4),
  check.names    = FALSE
)
print(tab_mu, row.names = FALSE)

cat("\n→ Difference is positive for all variables:\n")
cat("  downweighting reduces the influence of the lower tail (scores 0-4)\n")
cat("  and the robust mean is higher than the classical mean.\n")
cat("  The correction is proportional to asymmetry: QC69 (skew = -1.39)\n")
cat("  has the largest difference, QC72 (skew = -0.71) the smallest.\n")

# Plot: classical vs robust μ
df_mu <- data.frame(
  variable = rep(sodd_vars, 2),
  value    = c(mu_classical, mu_robust),
  method   = rep(c("Classical (FIML)", "Robust (TSRE)"), each = 7)
)

p_mu <- ggplot(df_mu, aes(x = variable, y = value, fill = method)) +
  geom_col(position = position_dodge(width = 0.6), width = 0.5) +
  geom_text(aes(label = round(value, 3)),
            position = position_dodge(width = 0.6),
            vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = c("Classical (FIML)" = "#E74C3C",
                               "Robust (TSRE)"    = "#27AE60")) +
  scale_y_continuous(limits = c(0, 9)) +
  labs(
    title    = "Classical mean vs robust mean for QC67-QC73",
    subtitle = "Robust mean is systematically higher: downweighting reduces influence of the lower tail",
    x        = NULL, y = "Mean value", fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")
print(p_mu)


# Robust Σ vs classical Σ
S_classical <- cov(X_mat)
S_robust    <- rob$S

cat("Variances (diagonal of Σ):\n")
tab_var <- data.frame(
  Variable          = sodd_vars,
  `Classical var`   = round(diag(S_classical), 4),
  `Robust var`      = round(diag(S_robust),    4),
  `Ratio rob/cl`    = round(diag(S_robust) / diag(S_classical), 4),
  check.names       = FALSE
)
print(tab_var, row.names = FALSE)

cat("\nCorrelations (off-diagonal of Σ): classical vs robust\n")
R_classical <- cov2cor(S_classical)
R_robust    <- cov2cor(S_robust)

cat("\nClassical correlation matrix:\n")
print(round(R_classical, 3))
cat("\nRobust correlation matrix:\n")
print(round(R_robust, 3))
cat("\nDifference (robust - classical):\n")
print(round(R_robust - R_classical, 4))


# =============================================================================
# BLOCK 8 — FINAL COMPARISON
#           Standardised loadings, SE, fit indices across six methods
# =============================================================================

# STEP 8.1 — Extract standardised loadings (std.all only)

extract_loads <- function(fit, method_name) {
  pe <- parameterEstimates(fit, standardized = TRUE)
  df <- pe[pe$op == "=~", c("rhs", "se", "std.all")]
  names(df) <- c("Indicator",
                 paste0("se_",  method_name),
                 paste0("std_", method_name))
  df
}

load_cca  <- extract_loads(fit_cca,         "CCA")
load_hd   <- extract_loads(fit_hd,          "HD")
load_sri  <- extract_loads(fit_sri,         "SRI")
load_fiml <- extract_loads(fit_fiml,        "FIML")
load_tsre <- extract_loads(fit_tsre$lavaan, "TSRE")

# MICE: already has std_MICE and se_MICE from pool_params()
# rename to match
load_mice_std <- load_mice[, c("Indicator", "se_MICE", "std_MICE")]


# STEP 8.2 — Master comparison table

comp_6 <- load_cca %>%
  merge(load_hd,       by = "Indicator") %>%
  merge(load_sri,      by = "Indicator") %>%
  merge(load_mice_std, by = "Indicator") %>%
  merge(load_fiml,     by = "Indicator") %>%
  merge(load_tsre,     by = "Indicator") %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

# Replace TSRE SE with sandwich SE from rsem
se_sandwich      <- fit_tsre$se$se[[1]]
comp_6$se_TSRE   <- round(c(NA, se_sandwich[1:6]), 4)

cat("STANDARDISED LOADINGS — all six methods\n")
print(comp_6[, c("Indicator",
                 "std_CCA","std_HD","std_SRI",
                 "std_MICE","std_FIML","std_TSRE")],
      row.names = FALSE)

cat("STANDARD ERRORS — all six methods\n")
print(comp_6[, c("Indicator",
                 "se_CCA","se_HD","se_SRI",
                 "se_MICE","se_FIML","se_TSRE")]%>%
        mutate(across(where(is.numeric), ~ round(., 4))),
      row.names = FALSE)


# STEP 8.3 — Fit indices

fit_idx_base <- c("cfi","rmsea","srmr")

fmeas_cca  <- fitMeasures(fit_cca,         fit_idx_base)
fmeas_hd   <- fitMeasures(fit_hd,          fit_idx_base)
fmeas_sri  <- fitMeasures(fit_sri,         fit_idx_base)
fmeas_fiml <- fitMeasures(fit_fiml,        fit_idx_base)
fmeas_tsre <- fitMeasures(fit_tsre$lavaan, fit_idx_base)
fmeas_mice <- colMeans(do.call(rbind,
                               lapply(fits_list, fitMeasures, fit_idx_base)))

tab_fit <- data.frame(
  Index = fit_idx_base,
  CCA   = round(fmeas_cca,  4),
  HD    = round(fmeas_hd,   4),
  SRI   = round(fmeas_sri,  4),
  MICE  = round(fmeas_mice, 4),
  FIML  = round(fmeas_fiml, 4),
  TSRE  = round(fmeas_tsre, 4),
  row.names = NULL
)

cat("FIT INDICES — all six methods\n")
print(tab_fit, row.names = FALSE)


# STEP 8.4 — z-values with sandwich SE for TSRE

pe_tsre <- parameterEstimates(fit_tsre$lavaan, standardized = TRUE)
est_tsre_raw <- pe_tsre[pe_tsre$op == "=~", "est"]

tab_zval <- data.frame(
  Indicator = comp_6$Indicator,
  est_TSRE  = round(est_tsre_raw, 4),
  se_sw     = comp_6$se_TSRE,
  z_sw      = round(est_tsre_raw / comp_6$se_TSRE, 2),
  p_value   = ifelse(is.na(comp_6$se_TSRE), "—",
                     ifelse(abs(est_tsre_raw / comp_6$se_TSRE) > 1.96,
                            "< 0.05", "> 0.05"))
)

cat("TSRE — z-values with sandwich SE\n")
print(tab_zval, row.names = FALSE)


# AVE and Omega for all 6 methods
compute_ave_omega <- function(loadings) {
  lambda2 <- loadings^2
  errors  <- 1 - lambda2
  
  ave   <- mean(lambda2)
  omega <- sum(loadings)^2 / (sum(loadings)^2 + sum(errors))
  
  c(AVE = round(ave, 4), Omega = round(omega, 4))
}

methods <- c("CCA","HD","SRI","MICE","FIML","TSRE")

sat_list <- list(
  CCA  = comp_6$std_CCA,
  HD   = comp_6$std_HD,
  SRI  = comp_6$std_SRI,
  MICE = comp_6$std_MICE,
  FIML = comp_6$std_FIML,
  TSRE = comp_6$std_TSRE
)

tab_ave_omega <- do.call(rbind, lapply(methods, function(m) {
  r <- compute_ave_omega(sat_list[[m]])
  data.frame(Method = m, AVE = r["AVE"], Omega = r["Omega"])
}))

rownames(tab_ave_omega) <- NULL
cat("AVE and Omega for the 6 methods\n")
print(tab_ave_omega, row.names = FALSE)


# =============================================================================
# BLOCK 9 — SENSITIVITY ANALYSIS: PROGRESSIVE MISSING
#            ampute() with MAR and MNAR mechanisms
#            Percentages: 5%, 10%, 20%, 30% for MNAR
#                         5%, 10%, 20%, 30%, 40%, 50%, 60% for MAR 
#            further analysis due to the results of the MAR scenario
# =============================================================================

# STEP 9.1 - monotone patterns of MAR and MNAR
# Parameters

pct_miss_mar  <- c(0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60)
pct_miss_mnar <- c(0.05, 0.10, 0.20, 0.30)
sodd_vars <- c("QC67","QC68","QC69","QC70","QC71","QC72","QC73")
model_cfa <- "jobsat =~ QC67 + QC68 + QC69 + QC70 + QC71 + QC72 + QC73"
fit_idx   <- c("cfi","rmsea","srmr")

dip_complete <- sodd_df[complete.cases(sodd_df), ]
aux_mar <- dip[complete.cases(sodd_df), c("DETIND","SESSO","CLETAS","RIP5")] %>%
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.))))

cat(sprintf("Base dataset: %d complete cases\n", nrow(dip_complete)))


# Amputation function per variable
ampute_per_variable <- function(data, pct_target, mech,
                                aux_data = NULL, type = "RIGHT") {
  dat_out <- data
  
  for (v in names(data)) {
    set.seed(42)
    
    if (mech == "MAR") {
      dat_v <- data.frame(
        y      = data[[v]],
        DETIND = aux_data[["DETIND"]],
        SESSO  = aux_data[["SESSO"]],
        CLETAS = aux_data[["CLETAS"]],
        RIP5   = aux_data[["RIP5"]]
      )
      patterns <- matrix(c(0, 1, 1, 1, 1), nrow = 1)
      weights  <- matrix(c(0, 1, 1, 1, 1), nrow = 1)
      amp <- ampute(dat_v, prop = pct_target, mech = "MAR",
                    patterns = patterns, weights = weights, type = type)
      
    } else {
      dat_v <- data.frame(
        y     = data[[v]],
        dummy = rnorm(nrow(data))
      )
      patterns <- matrix(c(0, 1), nrow = 1)
      weights  <- matrix(c(1, 0), nrow = 1)
      amp <- ampute(dat_v, prop = pct_target, mech = "MNAR",
                    patterns = patterns, weights = weights, type = "LEFT")
    }
    
    dat_out[[v]] <- amp$amp[["y"]]
  }
  
  pct_eff <- mean(is.na(dat_out)) * 100
  cat(sprintf("    Effective missing: %.1f%%\n", pct_eff))
  dat_out
}


# Function: estimate CFA model and return std, se, fit
extract_results <- function(fit) {
  pe  <- parameterEstimates(fit, standardized = TRUE)
  list(
    std = pe[pe$op == "=~", "std.all"],
    se  = pe[pe$op == "=~", "se"],
    fit = fitMeasures(fit, fit_idx)
  )
}


# Main sensitivity analysis loop
sensitivity_results <- list()

for (mechanism in c("MAR","MNAR")) {
  
  pct_miss <- if (mechanism == "MAR") pct_miss_mar else pct_miss_mnar
  
  cat(sprintf("\n%s\nMECHANISM: %s\n%s\n\n",
              strrep("=",60), mechanism, strrep("=",60)))
  
  results_mec <- list()
  
  for (pct in pct_miss) {
    
    cat(sprintf("--- Target missing: %.0f%% ---\n", pct * 100))
    
    # Amputate
    if (mechanism == "MAR") {
      dat_miss <- ampute_per_variable(
        data       = dip_complete,
        pct_target = pct,
        mech       = "MAR",
        aux_data   = aux_mar,
        type       = "RIGHT")
    } else {
      dat_miss <- ampute_per_variable(
        data       = dip_complete,
        pct_target = pct,
        mech       = "MNAR")
    }
    names(dat_miss) <- sodd_vars
    
    # Result containers
    mat_std <- matrix(NA, 7, 6, dimnames = list(sodd_vars,
                                                c("CCA","HD","SRI","MICE","FIML","TSRE")))
    mat_se  <- mat_std
    mat_fit <- matrix(NA, 3, 6, dimnames = list(fit_idx,
                                                c("CCA","HD","SRI","MICE","FIML","TSRE")))
    
    # 1. CCA
    tryCatch({
      fit <- cfa(model_cfa, data = dat_miss,
                 missing = "listwise", estimator = "MLR")
      r <- extract_results(fit)
      mat_std[, "CCA"] <- r$std
      mat_se[,  "CCA"] <- r$se
      mat_fit[, "CCA"] <- r$fit
    }, error = function(e) NULL)
    
    # 2. Hot Deck (VIM)
    tryCatch({
      dat_hd <- cbind(dat_miss, aux_mar)
      hd     <- VIM::hotdeck(dat_hd,
                             domain_var = c("DETIND","SESSO","CLETAS","RIP5"),
                             imp_var = FALSE)
      fit <- cfa(model_cfa, data = hd[, sodd_vars], estimator = "MLR")
      r <- extract_results(fit)
      mat_std[, "HD"] <- r$std
      mat_se[,  "HD"] <- r$se
      mat_fit[, "HD"] <- r$fit
    }, error = function(e) cat("  HD failed:", conditionMessage(e), "\n"))
    
    # 3. SRI (single imputation)
    tryCatch({
      imp <- mice(dat_miss, m = 1, method = "norm",
                  printFlag = FALSE, seed = 42)
      fit <- cfa(model_cfa, data = complete(imp, 1), estimator = "MLR")
      r <- extract_results(fit)
      mat_std[, "SRI"] <- r$std
      mat_se[,  "SRI"] <- r$se
      mat_fit[, "SRI"] <- r$fit
    }, error = function(e) NULL)
    
    # 4. MICE
    tryCatch({
      imp    <- mice(dat_miss, m = 5, method = "pmm",
                     printFlag = FALSE, seed = 42)
      fits_m <- lapply(1:5, function(i)
        cfa(model_cfa, data = complete(imp, i), estimator = "MLR"))
      pool   <- pool_params(fits_m, param = "=~")
      mat_std[, "MICE"] <- pool$std_MICE
      mat_se[,  "MICE"] <- pool$se_MICE
      mat_fit[, "MICE"] <- colMeans(do.call(rbind,
                                            lapply(fits_m, fitMeasures, fit_idx)))
    }, error = function(e) NULL)
    
    # 5. FIML
    tryCatch({
      fit <- cfa(model_cfa, data = dat_miss,
                 missing = "fiml", estimator = "MLR")
      r <- extract_results(fit)
      mat_std[, "FIML"] <- r$std
      mat_se[,  "FIML"] <- r$se
      mat_fit[, "FIML"] <- r$fit
    }, error = function(e) NULL)
    
    # 6. TSRE
    tryCatch({
      dat_tsre <- cbind(dat_miss, aux_mar)
      fit_t    <- rsem.lavaan(dset = dat_tsre, model = model_cfa,
                              select = 1:7, varphi = 0.10)
      pe       <- parameterEstimates(fit_t$lavaan, standardized = TRUE)
      se_sw    <- c(NA, fit_t$se$se[[1]][1:6])
      mat_std[, "TSRE"] <- pe[pe$op == "=~", "std.all"]
      mat_se[,  "TSRE"] <- se_sw
      mat_fit[, "TSRE"] <- fitMeasures(fit_t$lavaan, fit_idx)
    }, error = function(e) NULL)
    
    # Save and print
    results_mec[[as.character(pct)]] <- list(
      loadings = mat_std,
      se       = mat_se,
      fit      = mat_fit
    )
    
    cat("  Standardised loadings:\n")
    print(round(as.data.frame(mat_std), 4))
    cat("\n  Standard errors:\n")
    print(round(as.data.frame(mat_se), 5))
    cat("\n  Fit indices:\n")
    print(round(as.data.frame(mat_fit), 4))
    cat("\n")
  }
  
  sensitivity_results[[mechanism]] <- results_mec
}

# Investigate HD behaviour under MNAR: compare imputed vs original missing values
# Hypothesis: under MNAR, HD donors have systematically higher values than
# the true missing values, compressing variance and attenuating covariances

# Simulate MNAR at 30%
dat_mnar_30 <- ampute_per_variable(
  data       = dip_complete,
  pct_target = 0.30,
  mech       = "MNAR")

# Apply HD
dat_hd_mnar <- cbind(dat_mnar_30, aux_mar)
hd_mnar     <- VIM::hotdeck(dat_hd_mnar,
                            domain_var = c("DETIND","SESSO","CLETAS","RIP5"),
                            imp_var    = FALSE)

# Compare: imputed values vs original missing values (QC67 as example)
flag_miss_qc67   <- is.na(dat_mnar_30$QC67)
valori_originali <- dip_complete$QC67[flag_miss_qc67]
valori_imputati  <- hd_mnar$QC67[flag_miss_qc67]

cat("Original missing values (removed by MNAR):\n")
print(summary(valori_originali))

cat("\nImputed values from HD:\n")
print(summary(valori_imputati))

cat("\nDistribution of the difference (imputed - original):\n")
print(summary(valori_imputati - valori_originali))

cat(sprintf("\nMean difference (imputed - original): %.3f\n",
            mean(valori_imputati - valori_originali, na.rm = TRUE)))

cat("\nConclusion: HD donors have systematically higher values than the true\n")
cat("missing values under MNAR, compressing the imputed distribution towards\n")
cat("the upper end of the scale and attenuating covariances instead of\n")
cat("inflating them, as observed in all other methods.\n")


# STEP 9.2 - non monotone patterns for MAR
# Redefine the function with a different seed per variable
ampute_per_variable <- function(data, pct_target, mech,
                                aux_data = NULL, type = "RIGHT") {
  dat_out <- data
  
  for (i in seq_along(names(data))) {
    v <- names(data)[i]
    set.seed(42 + i * 100)
    
    if (mech == "MAR") {
      dat_v <- data.frame(
        y      = data[[v]],
        DETIND = aux_data[["DETIND"]],
        SESSO  = aux_data[["SESSO"]],
        CLETAS = aux_data[["CLETAS"]],
        RIP5   = aux_data[["RIP5"]]
      )
      patterns <- matrix(c(0, 1, 1, 1, 1), nrow = 1)
      weights  <- matrix(c(0, 1, 1, 1, 1), nrow = 1)
      amp <- ampute(dat_v, prop = pct_target, mech = "MAR",
                    patterns = patterns, weights = weights, type = type)
    }
    
    dat_out[[v]] <- amp$amp[["y"]]
  }
  
  pct_eff <- mean(is.na(dat_out)) * 100
  cat(sprintf("    Effective missing: %.1f%%\n", pct_eff))
  dat_out
}

results_MAR <- list()

cat(strrep("=",60), "\nMECHANISM: MAR\n", strrep("=",60), "\n\n")

for (pct in pct_miss_mar) {
  
  cat(sprintf("--- Target missing: %.0f%% ---\n", pct * 100))
  
  dat_miss <- ampute_per_variable(
    data       = dip_complete,
    pct_target = pct,
    mech       = "MAR",
    aux_data   = aux_mar,
    type       = "RIGHT")
  
  names(dat_miss) <- sodd_vars
  
  mat_std <- matrix(NA, 7, 6, dimnames = list(sodd_vars,
                                              c("CCA","HD","SRI","MICE","FIML","TSRE")))
  mat_se  <- mat_std
  mat_fit <- matrix(NA, 3, 6, dimnames = list(fit_idx,
                                              c("CCA","HD","SRI","MICE","FIML","TSRE")))
  
  # 1. CCA
  tryCatch({
    fit <- cfa(model_cfa, data = dat_miss,
               missing = "listwise", estimator = "MLR")
    r <- extract_results(fit)
    mat_std[, "CCA"] <- r$std
    mat_se[,  "CCA"] <- r$se
    mat_fit[, "CCA"] <- r$fit
  }, error = function(e) NULL)
  
  # 2. HD
  tryCatch({
    dat_hd <- cbind(dat_miss, aux_mar)
    hd     <- VIM::hotdeck(dat_hd,
                           domain_var = c("DETIND","SESSO","CLETAS","RIP5"),
                           imp_var = FALSE)
    fit <- cfa(model_cfa, data = hd[, sodd_vars], estimator = "MLR")
    r <- extract_results(fit)
    mat_std[, "HD"] <- r$std
    mat_se[,  "HD"] <- r$se
    mat_fit[, "HD"] <- r$fit
  }, error = function(e) cat("  HD failed:", conditionMessage(e), "\n"))
  
  # 3. SRI
  tryCatch({
    imp <- mice(dat_miss, m = 1, method = "norm",
                printFlag = FALSE, seed = 42)
    fit <- cfa(model_cfa, data = complete(imp, 1), estimator = "MLR")
    r <- extract_results(fit)
    mat_std[, "SRI"] <- r$std
    mat_se[,  "SRI"] <- r$se
    mat_fit[, "SRI"] <- r$fit
  }, error = function(e) NULL)
  
  # 4. MICE
  tryCatch({
    imp    <- mice(dat_miss, m = 5, method = "pmm",
                   printFlag = FALSE, seed = 42)
    fits_m <- lapply(1:5, function(i)
      cfa(model_cfa, data = complete(imp, i), estimator = "MLR"))
    pool   <- pool_params(fits_m, param = "=~")
    mat_std[, "MICE"] <- pool$std_MICE
    mat_se[,  "MICE"] <- pool$se_MICE
    mat_fit[, "MICE"] <- colMeans(do.call(rbind,
                                          lapply(fits_m, fitMeasures, fit_idx)))
  }, error = function(e) NULL)
  
  # 5. FIML
  tryCatch({
    fit <- cfa(model_cfa, data = dat_miss,
               missing = "fiml", estimator = "MLR")
    r <- extract_results(fit)
    mat_std[, "FIML"] <- r$std
    mat_se[,  "FIML"] <- r$se
    mat_fit[, "FIML"] <- r$fit
  }, error = function(e) NULL)
  
  # 6. TSRE
  tryCatch({
    dat_tsre <- cbind(dat_miss, aux_mar)
    fit_t    <- rsem.lavaan(dset = dat_tsre, model = model_cfa,
                            select = 1:7, varphi = 0.10)
    pe       <- parameterEstimates(fit_t$lavaan, standardized = TRUE)
    se_sw    <- c(NA, fit_t$se$se[[1]][1:6])
    mat_std[, "TSRE"] <- pe[pe$op == "=~", "std.all"]
    mat_se[,  "TSRE"] <- se_sw
    mat_fit[, "TSRE"] <- fitMeasures(fit_t$lavaan, fit_idx)
  }, error = function(e) NULL)
  
  results_MAR[[as.character(pct)]] <- list(
    loadings = mat_std, se = mat_se, fit = mat_fit)
  
  cat("  Standardised loadings:\n")
  print(round(as.data.frame(mat_std), 4))
  cat("\n  Standard errors:\n")
  print(round(as.data.frame(mat_se), 5))
  cat("\n  Fit indices:\n")
  print(round(as.data.frame(mat_fit), 4))
  cat("\n")
}

# inside the loop at 60% MAR Scenario B
cat(sprintf("Complete cases: %d\n", sum(complete.cases(dat_miss))))


# STEP 9.3 — Analysis of downweighted units

# Weight distribution
weights  <- fit_tsre$musig$weight$w1
flag_low <- weights < 0.5

cat(sprintf("Total observations: %d\n", length(weights)))
cat(sprintf("Units with weight < 0.5: %d (%.2f%%)\n",
            sum(weights < 0.5), mean(weights < 0.5) * 100))
cat(sprintf("Units with weight < 0.8: %d (%.2f%%)\n",
            sum(weights < 0.8), mean(weights < 0.8) * 100))
cat(sprintf("Units with weight = 1:   %d (%.2f%%)\n",
            sum(weights == 1), mean(weights == 1) * 100))

cat("\nWeight distribution:\n")
print(quantile(weights, 
               probs = c(0, 0.01, 0.05, 0.10, 0.25, 0.50, 
                         0.75, 0.90, 0.95, 0.99, 1)))


# Build analysis dataset 
dat_analysis <- sodd_df %>%
  mutate(weight = weights, downweight = as.integer(flag_low)) %>%
  bind_cols(
    dip %>%
      dplyr::select(DETIND, SESSO, CLETAS, RIP5,
                    TISTUD, QC21, PROF1, CAT5) %>%
      mutate(across(everything(), ~ suppressWarnings(as.numeric(.))))
  )


# Response patterns: downweighted vs rest 
tab_response <- dat_analysis %>%
  group_by(downweight) %>%
  summarise(
    n = n(),
    across(all_of(sodd_vars),
           list(mean = ~ round(mean(., na.rm = TRUE), 3),
                sd   = ~ round(sd(.,   na.rm = TRUE), 3)),
           .names = "{.col}_{.fn}")
  )
print(as.data.frame(tab_response))


# Intra-individual variance 
dat_analysis$intra_var <- apply(
  dat_analysis[, sodd_vars], 1,
  FUN = function(x) var(x, na.rm = TRUE))

cat("\nMean intra-individual variance by group:\n")
print(dat_analysis %>%
        group_by(downweight) %>%
        summarise(
          intra_var_mean = round(mean(intra_var, na.rm = TRUE), 3),
          intra_var_sd   = round(sd(intra_var,   na.rm = TRUE), 3)
        ))


# Extreme responses (0-1 or 9-10) by group 
extreme <- dat_analysis %>%
  group_by(downweight) %>%
  summarise(across(all_of(sodd_vars),
                   ~ round(mean(. <= 1 | . >= 9, na.rm = TRUE), 3)))
print(as.data.frame(extreme))


# Logistic regression: downweighted flag ~ demographic variables 
mod_logit <- glm(downweight ~ DETIND + SESSO + CLETAS + RIP5 +
                   TISTUD + QC21 + PROF1,
                 data   = dat_analysis,
                 family = binomial(link = "logit"))
print(summary(mod_logit))

null_dev <- mod_logit$null.deviance
res_dev  <- mod_logit$deviance
mcfadden <- round(1 - res_dev / null_dev, 4)
cat(sprintf("\nMcFadden R²: %.4f\n", mcfadden))


# Mahalanobis distances of the 494 downweighted units 
# w_i = min(1, c0/d_i) → d_i = c0/w_i when w_i < 1
# when w_i = 1 → d_i <= c0, exact value not recoverable

c0 <- sqrt(qchisq(0.975, df = 7))  # = 4.00
d_vec_full <- ifelse(weights < 1, c0 / weights, NA)

cat(sprintf("\nHuber tuning constant: c0 = %.4f\n", c0))
cat(sprintf("Units with recoverable d_i (w < 1): %d\n", 
            sum(!is.na(d_vec_full))))
cat(sprintf("Units with w = 1 (d_i <= c0, not recoverable): %d\n", 
            sum(is.na(d_vec_full))))

d_vec_low <- d_vec_full[flag_low]
mean(d_vec_low^2, na.rm = TRUE)

cat("\nDistribution of Mahalanobis distances in the 494 units:\n")
print(summary(d_vec_low))
print(quantile(d_vec_low, 
               probs = c(0.25, 0.5, 0.75, 0.90, 0.95, 1), 
               na.rm = TRUE))

cat("\nPercentiles of d² in the 494 units:\n")
print(quantile(d_vec_low^2, 
               probs = c(0, 0.25, 0.5, 0.75, 0.90, 0.95, 1), 
               na.rm = TRUE))
cat(sprintf("\nMinimum d²: %.2f\n", min(d_vec_low^2, na.rm = TRUE)))
cat(sprintf("Theoretical 99th percentile chi²(7): %.2f\n", 
            qchisq(0.99, df = 7)))
cat(sprintf("Ratio min(d²) / chi²_99: %.1fx\n",
            min(d_vec_low^2, na.rm = TRUE) / qchisq(0.99, df = 7)))


# Contribution of the 494 units to total variance 
var_total   <- apply(dip_lav, 2, var, na.rm = TRUE)
var_senza   <- apply(dip_lav[!flag_low, ], 2, var, na.rm = TRUE)

tab_var_impact <- data.frame(
  Variable         = sodd_vars,
  Var_total        = round(var_total, 4),
  Var_without_494  = round(var_senza, 4),
  Contribution_pct = round((var_total - var_senza) / var_total * 100, 2)
)

cat("\nContribution of the 494 units to total variance:\n")
print(tab_var_impact, row.names = FALSE)

cat(sprintf("\nThe 494 units represent %.2f%% of the sample\n",
            494 / 34307 * 100))
cat("but account for a disproportionate share of total variance:\n")
cat(sprintf("  Range: %.2f%% (QC72) to %.2f%% (QC67)\n",
            min(tab_var_impact$Contribution_pct),
            max(tab_var_impact$Contribution_pct)))
cat(sprintf("  Average contribution: %.2f%%\n",
            mean(tab_var_impact$Contribution_pct)))
cat(sprintf("  Ratio contribution/sample share: %.1fx on average\n",
            mean(tab_var_impact$Contribution_pct) / (494 / 34307 * 100)))

# Range of the intra-individual variance for each group
dat_analysis %>%
     group_by(downweight) %>%
     summarise(
         n       = n(),
         min     = round(min(intra_var, na.rm = TRUE), 3),
         q25     = round(quantile(intra_var, 0.25, na.rm = TRUE), 3),
         median  = round(median(intra_var, na.rm = TRUE), 3),
         mean    = round(mean(intra_var, na.rm = TRUE), 3),
         q75     = round(quantile(intra_var, 0.75, na.rm = TRUE), 3),
         max     = round(max(intra_var, na.rm = TRUE), 3)
     )


# Trimmed CFA (excluding units with weight < 0.5) 
cat("\nTRIMMED CFA (excluding units with weight < 0.5)\n")

dat_trimmed <- sodd_df[!flag_low, sodd_vars]
cat(sprintf("N after trimming: %d\n", nrow(dat_trimmed)))

fit_trimmed <- cfa(model_cfa, data = dat_trimmed, estimator = "MLR")
summary(fit_trimmed, fit.measures = TRUE, standardized = TRUE)

pe_trim  <- parameterEstimates(fit_trimmed, standardized = TRUE)
std_trim <- pe_trim[pe_trim$op == "=~", "std.all"]

cat("\nLoadings comparison: CCA vs TSRE vs Trimmed\n")
tab_comparison <- data.frame(
  Indicator = sodd_vars,
  CCA       = comp_6$std_CCA,
  TSRE      = comp_6$std_TSRE,
  Trimmed   = round(std_trim, 4)
)
print(tab_comparison, row.names = FALSE)


# STEP 9.4 - QC72 analysis

cat("QC72 ANALYSIS — distribution by group\n")

cat("QC72 distribution — downweighted units (weight < 0.5):\n")
print(table(dat_analysis$QC72[flag_low]))

cat("\nQC72 distribution — rest of sample:\n")
print(table(dat_analysis$QC72[!flag_low]))

cat("\nMean and SD of QC72 by group:\n")
print(dat_analysis %>%
        group_by(downweight) %>%
        summarise(
          n         = n(),
          QC72_mean = round(mean(QC72, na.rm=TRUE), 3),
          QC72_sd   = round(sd(QC72,   na.rm=TRUE), 3)
        ))

# AVE and Omega without QC72
sat_no72 <- list(
  CCA  = comp_6$std_CCA[comp_6$Indicator != "QC72"],
  HD   = comp_6$std_HD[comp_6$Indicator  != "QC72"],
  SRI  = comp_6$std_SRI[comp_6$Indicator != "QC72"],
  MICE = comp_6$std_MICE[comp_6$Indicator != "QC72"],
  FIML = comp_6$std_FIML[comp_6$Indicator != "QC72"],
  TSRE = comp_6$std_TSRE[comp_6$Indicator != "QC72"]
)

tab_ave_omega_no72 <- do.call(rbind, lapply(methods, function(m) {
  r <- compute_ave_omega(sat_no72[[m]])
  data.frame(Method = m, AVE = r["AVE"], Omega = r["Omega"])
}))

rownames(tab_ave_omega_no72) <- NULL
cat("AVE and Omega without QC72\n")
print(tab_ave_omega_no72, row.names = FALSE)