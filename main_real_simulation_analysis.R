################################################################################
#                                                                              #
#   Estimation of Comparable Standardized Mean Differences in Cluster          #
#   Randomized Trials with Covariate Adjustment                                #
#                                                                              #
#  PART I  │  Illustrative Real Data Example                                   #
#  PART II │  Simulation Study (Main Manuscript)                               #
#                                                                              #
#  ESTIMATOR NOTATION (manuscript-consistent)                                  #
#  Superscripts:  (none) = Unadjusted                                          #
#                 *      = Level-1 (within-cluster) covariate adjustment       #  
#                 †      = Level-2 (between-cluster) covariate adjustment      #
#                 ‡      = Both-level covariate adjustment                     #
#  Subscripts:    W = within   B = between   T = total                         #
#  Types:         1 = MoM     2 = MLE+pseudo-R²     3 = t-statistic            #
#                                                                              #
################################################################################

################################################################################
# 0. SETUP
################################################################################

cat("=======================================================================\n")
cat("  PART I: ILLUSTRATIVE REAL DATA EXAMPLE\n")
cat("=====================================================================\n\n")

set.seed(2025)

required_packages <- c(
  "Matrix", "MASS", "lme4", "dplyr", "ggplot2",
  "tidyr", "openxlsx", "gridExtra", "haven",
  "parallel", "pbapply"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, dependencies = TRUE)
  library(pkg, character.only = TRUE, quietly = TRUE)
}

working_dir <- getwd()
if (!dir.exists("Output"))            dir.create("Output")
if (!dir.exists("Output/Simulation")) dir.create("Output/Simulation",
                                                 recursive = TRUE)
output_dir <- file.path(working_dir, "Output")
sim_dir    <- file.path(working_dir, "Output", "Simulation")

################################################################################
# 1. DATA PREPARATION
################################################################################
cat("--- DATA PREPARATION ---\n")

if (file.exists("Data/student_test_data.dta")) {
  student_test_data <- read_dta("Data/student_test_data.dta")
} else {
  stop(paste0(
    "Data file not found.\n",
    "Place 'student_test_data.dta' inside a 'Data/' sub-folder.\n",
    "Source: Open ICPSR (Duflo, Dupas, & Kremer, 2011)."
  ))
}

analytical_data <- student_test_data %>%
  select(totalscore, girl, agetest, std_mark, lowstream,
         schoolid, tracking, sbm, etpteacher) %>%
  drop_na()

analytical_data <- analytical_data %>%
  group_by(schoolid) %>%
  mutate(
    xb_school_mean = mean(std_mark, na.rm = TRUE),
    xw_centered    = std_mark - mean(std_mark, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    girl_c      = girl      - mean(girl,      na.rm = TRUE),
    agetest_c   = agetest   - mean(agetest,   na.rm = TRUE),
    lowstream_c = lowstream - mean(lowstream, na.rm = TRUE)
  ) %>%
  rename(
    y     = totalscore,
    trt   = tracking,
    group = schoolid
  )

N <- nrow(analytical_data)
M <- length(unique(analytical_data$group))
cat(sprintf("  Analytical sample: N = %d students in M = %d schools\n\n", N, M))

################################################################################
# 2. HIERARCHICAL LINEAR MODEL SPECIFICATIONS
################################################################################
cat("--- FITTING HIERARCHICAL LINEAR MODELS ---\n")

lmer_ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

model_unadj   <- lmer(y ~ trt + (1 | group),
                      data = analytical_data, REML = TRUE, control = lmer_ctrl)

model_within  <- lmer(y ~ trt + girl_c + agetest_c + lowstream_c +
                        xw_centered + (1 | group),
                      data = analytical_data, REML = TRUE, control = lmer_ctrl)

model_between <- lmer(y ~ trt + sbm + etpteacher + xb_school_mean + (1 | group),
                      data = analytical_data, REML = TRUE, control = lmer_ctrl)

model_both    <- lmer(y ~ trt + girl_c + agetest_c + lowstream_c + xw_centered +
                        sbm + etpteacher + xb_school_mean + (1 | group),
                      data = analytical_data, REML = TRUE, control = lmer_ctrl)

extract_vc <- function(model) {
  V        <- vcov(model, full = TRUE)
  n_fix    <- length(fixef(model))
  sigma2_B <- as.numeric(VarCorr(model)$group)
  sigma2_W <- sigma(model)^2
  list(
    beta_G    = fixef(model)[["trt"]],
    var_betaG = as.numeric(vcov(model)["trt", "trt"]),
    sigma2_W  = sigma2_W,
    sigma2_B  = sigma2_B,
    sigma2_T  = sigma2_W + sigma2_B,
    rho       = sigma2_B / (sigma2_W + sigma2_B),
    var_sW2   = V[n_fix + 2, n_fix + 2],
    var_sB2   = V[n_fix + 1, n_fix + 1],
    cov_sBW2  = V[n_fix + 1, n_fix + 2]
  )
}

vc0 <- extract_vc(model_unadj)
vc1 <- extract_vc(model_within)
vc2 <- extract_vc(model_between)
vc3 <- extract_vc(model_both)

safe_r2 <- function(v_unadj, v_adj) max(0, (v_unadj - v_adj) / v_unadj)

R2_W_star    <- safe_r2(vc0$sigma2_W, vc1$sigma2_W)
R2_B_star    <- safe_r2(vc0$sigma2_B, vc1$sigma2_B)
R2_T_star    <- safe_r2(vc0$sigma2_T, vc1$sigma2_T)

R2_W_dagger  <- safe_r2(vc0$sigma2_W, vc2$sigma2_W)
R2_B_dagger  <- safe_r2(vc0$sigma2_B, vc2$sigma2_B)
R2_T_dagger  <- safe_r2(vc0$sigma2_T, vc2$sigma2_T)

R2_W_ddagger <- safe_r2(vc0$sigma2_W, vc3$sigma2_W)
R2_B_ddagger <- safe_r2(vc0$sigma2_B, vc3$sigma2_B)
R2_T_ddagger <- safe_r2(vc0$sigma2_T, vc3$sigma2_T)

hlm_summary <- data.frame(
  Model    = c("Unadjusted", "Level-1 Adj.", "Level-2 Adj.", "Both-level Adj."),
  beta_G   = round(c(vc0$beta_G,  vc1$beta_G,  vc2$beta_G,  vc3$beta_G),  4),
  SE_betaG = round(sqrt(c(vc0$var_betaG, vc1$var_betaG,
                          vc2$var_betaG, vc3$var_betaG)), 4),
  sigma2_W = round(c(vc0$sigma2_W, vc1$sigma2_W, vc2$sigma2_W, vc3$sigma2_W), 4),
  sigma2_B = round(c(vc0$sigma2_B, vc1$sigma2_B, vc2$sigma2_B, vc3$sigma2_B), 4),
  sigma2_T = round(c(vc0$sigma2_T, vc1$sigma2_T, vc2$sigma2_T, vc3$sigma2_T), 4),
  rho      = round(c(vc0$rho, vc1$rho, vc2$rho, vc3$rho), 4),
  R2_W_pct = round(c(0, R2_W_star, R2_W_dagger, R2_W_ddagger) * 100, 2),
  R2_B_pct = round(c(0, R2_B_star, R2_B_dagger, R2_B_ddagger) * 100, 2),
  R2_T_pct = round(c(0, R2_T_star, R2_T_dagger, R2_T_ddagger) * 100, 2)
)
cat("\n  HLM SUMMARY TABLE:\n")
print(hlm_summary, row.names = FALSE)
cat("\n")

################################################################################
# 3. POOLED WITHIN-CLUSTER VARIANCE  S2_W  (Method of Moments)
################################################################################

compute_S2W <- function(dat) {
  fit <- lm(y ~ factor(group) - 1, data = dat)
  sum(residuals(fit)^2) / (nrow(dat) - length(unique(dat$group)))
}

S2_W_mom <- compute_S2W(analytical_data)
cat(sprintf("  Pooled within-cluster variance S2_W (MoM) = %.4f\n\n", S2_W_mom))

################################################################################
# 4. CORE SMD COMPUTATION FUNCTION
################################################################################

compute_smd <- function(beta_G, var_betaG,
                        s2W_adj, s2B_adj,
                        var_sW2, var_sB2, cov_sBW2,
                        S2W_mom, rho_unadj,
                        R2_W, R2_B,
                        N, M,
                        label = "") {
  
  eps     <- 1e-8
  s2W_rec <- s2W_adj / max(1 - R2_W, eps)
  s2B_rec <- s2B_adj / max(1 - R2_B, eps)
  s2T_rec <- s2W_rec + s2B_rec
  
  t_G    <- beta_G / sqrt(var_betaG)
  A22inv <- var_betaG / s2W_adj
  
  # ── Type 1 (MoM) ────────────────────────────────────────────────────────────
  d_W1 <- beta_G / sqrt(S2W_mom)
  d_B1 <- d_W1 * sqrt((1 - rho_unadj) / max(rho_unadj, eps))
  d_T1 <- d_W1 * sqrt(1 - rho_unadj)
  
  v_W1  <- var_betaG * (1 - R2_W) / s2W_adj + d_W1^2 / (2 * (N - M))
  v_B1  <- var_betaG * (1 - R2_B) / s2B_adj + d_B1^2 / (2 * (N - M))
  v_T1  <- var_betaG / s2T_rec              + d_T1^2 / (2 * (N - M))
  pv_W1 <- var_betaG * (1 - R2_W) / s2W_adj
  pv_B1 <- var_betaG * (1 - R2_B) / s2B_adj
  pv_T1 <- var_betaG / s2T_rec
  
  # ── Type 2 (MLE + pseudo-R²) ────────────────────────────────────────────────
  d_W2 <- beta_G / sqrt(s2W_adj) * sqrt(1 - R2_W)
  d_B2 <- beta_G / sqrt(s2B_adj) * sqrt(1 - R2_B)
  d_T2 <- beta_G / sqrt(s2T_rec)
  
  v_W2  <- var_betaG * (1 - R2_W) / s2W_adj +
    var_sW2 * d_W2^2 / (4 * s2W_adj^2)
  v_B2  <- var_betaG * (1 - R2_B) / s2B_adj +
    var_sB2 * d_B2^2 / (4 * s2B_adj^2)
  v_T2  <- var_betaG / s2T_rec +
    (var_sB2 / (1 - R2_B)^2 +
       var_sW2 / (1 - R2_W)^2 +
       2 * cov_sBW2 / ((1 - R2_B) * (1 - R2_W))) *
    d_T2^2 / (4 * s2T_rec^2)
  pv_W2 <- var_betaG * (1 - R2_W) / s2W_adj
  pv_B2 <- var_betaG * (1 - R2_B) / s2B_adj
  pv_T2 <- var_betaG / s2T_rec
  
  # ── Type 3 (t-statistic; algebraically identical to Type 2) ─────────────────
  d_W3 <- t_G * sqrt(A22inv * (1 - R2_W))
  d_B3 <- t_G * sqrt(A22inv) * sqrt(s2W_adj / max(s2B_adj, eps)) *
    sqrt(1 - R2_B)
  d_T3 <- t_G * sqrt(A22inv * s2W_adj / s2T_rec)
  
  # ── Build estimator name: d_W1 / dstar_W1 / ddag_W1 / dddag_W1 ──────────────
  #   Base pattern              :  d{prefix}_{level}{type}
  #   Unadjusted (empty label)  :  dW1  --> d_W1
  #   Level-1    (label="star") :  dstar_W1
  #   Level-2    (label="dag")  :  ddag_W1
  #   Both-level (label="ddag") :  dddag_W1
  make_name <- function(lv, tp) {
    if (nchar(label) == 0) {
      paste0("d_", lv, tp)
    } else {
      paste0("d", label, "_", lv, tp)
    }
  }
  
  data.frame(
    Estimator = c(
      make_name("W","1"), make_name("W","2"), make_name("W","3"),
      make_name("B","1"), make_name("B","2"), make_name("B","3"),
      make_name("T","1"), make_name("T","2"), make_name("T","3")
    ),
    Estimate  = c(d_W1, d_W2, d_W3, d_B1, d_B2, d_B3, d_T1, d_T2, d_T3),
    Full_Variance = c(v_W1, v_W2, v_W2,
                      v_B1, v_B2, v_B2,
                      v_T1, v_T2, v_T2),
    Full_SE   = sqrt(c(v_W1, v_W2, v_W2,
                       v_B1, v_B2, v_B2,
                       v_T1, v_T2, v_T2)),
    Pragmatic_Variance = c(pv_W1, pv_W2, pv_W2,
                           pv_B1, pv_B2, pv_B2,
                           pv_T1, pv_T2, pv_T2),
    Pragmatic_SE = sqrt(c(pv_W1, pv_W2, pv_W2,
                          pv_B1, pv_B2, pv_B2,
                          pv_T1, pv_T2, pv_T2)),
    Type = rep(c("Within-Cluster", "Between-Cluster", "Total Clusters"),
               each = 3),
    stringsAsFactors = FALSE
  )
}

################################################################################
# 5-8. COMPUTE SMD ESTIMATORS FOR ALL FOUR MODELS
################################################################################
cat("--- COMPUTING SMD ESTIMATORS ---\n")

res_unadj <- compute_smd(
  beta_G = vc0$beta_G, var_betaG = vc0$var_betaG,
  s2W_adj = vc0$sigma2_W, s2B_adj = vc0$sigma2_B,
  var_sW2 = vc0$var_sW2, var_sB2 = vc0$var_sB2, cov_sBW2 = vc0$cov_sBW2,
  S2W_mom = S2_W_mom, rho_unadj = vc0$rho,
  R2_W = 0, R2_B = 0, N = N, M = M, label = ""
) %>%
  filter(!grepl("_W3$|_B3$|_T3$", Estimator)) %>%
  mutate(Model = "Unadjusted Model")

res_within <- compute_smd(
  beta_G = vc1$beta_G, var_betaG = vc1$var_betaG,
  s2W_adj = vc1$sigma2_W, s2B_adj = vc1$sigma2_B,
  var_sW2 = vc1$var_sW2, var_sB2 = vc1$var_sB2, cov_sBW2 = vc1$cov_sBW2,
  S2W_mom = S2_W_mom, rho_unadj = vc0$rho,
  R2_W = R2_W_star, R2_B = R2_B_star, N = N, M = M, label = "star"
) %>%
  mutate(Model = "Level-1 Covariate Adjusted Model")

res_between <- compute_smd(
  beta_G = vc2$beta_G, var_betaG = vc2$var_betaG,
  s2W_adj = vc2$sigma2_W, s2B_adj = vc2$sigma2_B,
  var_sW2 = vc2$var_sW2, var_sB2 = vc2$var_sB2, cov_sBW2 = vc2$cov_sBW2,
  S2W_mom = S2_W_mom, rho_unadj = vc0$rho,
  R2_W = R2_W_dagger, R2_B = R2_B_dagger, N = N, M = M, label = "dag"
) %>%
  mutate(Model = "Level-2 Covariate Adjusted Model")

res_both <- compute_smd(
  beta_G = vc3$beta_G, var_betaG = vc3$var_betaG,
  s2W_adj = vc3$sigma2_W, s2B_adj = vc3$sigma2_B,
  var_sW2 = vc3$var_sW2, var_sB2 = vc3$var_sB2, cov_sBW2 = vc3$cov_sBW2,
  S2W_mom = S2_W_mom, rho_unadj = vc0$rho,
  R2_W = R2_W_ddagger, R2_B = R2_B_ddagger, N = N, M = M, label = "ddag"
) %>%
  mutate(Model = "Both-level Covariate Adjusted Model")

################################################################################
# 9. COMBINE AND ORDER RESULTS
################################################################################
#
#  X-axis order (within each facet):
#    Type 1 group:  d_W1,  dstar_W1,  ddag_W1,  dddag_W1
#    Type 2 group:  d_W2,  dstar_W2,  ddag_W2,  dddag_W2
#    Type 3 group:  dstar_W3, ddag_W3, dddag_W3   (no unadjusted Type 3)
#  Same pattern for B and T.
#
#  Display labels use LaTeX superscripts:
#    d_W1       --> d_{W1}
#    dstar_W1   --> d*_{W1}    (* = level-1)
#    ddag_W1    --> d†_{W1}    († = level-2)
#    dddag_W1   --> d‡_{W1}    (‡ = both-level)

model_levels <- c(
  "Unadjusted Model",
  "Level-1 Covariate Adjusted Model",
  "Level-2 Covariate Adjusted Model",
  "Both-level Covariate Adjusted Model"
)
type_levels <- c("Within-Cluster", "Between-Cluster", "Total Clusters")

# ── Canonical estimator order ─────────────────────────────────────────────────
#
#  Grouped by superscript (model) first, then by type number within each group:
#
#    Unadjusted (no superscript):  d_W1, d_W2          (Type 3 undefined)
#    Level-1    (*)             :  dstar_W1, dstar_W2, dstar_W3
#    Level-2    (†)             :  ddag_W1,  ddag_W2,  ddag_W3
#    Both-level (‡)             :  dddag_W1, dddag_W2, dddag_W3
#
#  Same pattern repeated for B and T levels.
#
est_order <- c(
  # Within-Cluster
  "d_W1",    "d_W2",
  "dstar_W1","dstar_W2","dstar_W3",
  "ddag_W1", "ddag_W2", "ddag_W3",
  "dddag_W1","dddag_W2","dddag_W3",
  # Between-Cluster
  "d_B1",    "d_B2",
  "dstar_B1","dstar_B2","dstar_B3",
  "ddag_B1", "ddag_B2", "ddag_B3",
  "dddag_B1","dddag_B2","dddag_B3",
  # Total Clusters
  "d_T1",    "d_T2",
  "dstar_T1","dstar_T2","dstar_T3",
  "ddag_T1", "ddag_T2", "ddag_T3",
  "dddag_T1","dddag_T2","dddag_T3"
)

# ── LaTeX display labels for x-axis ───────────────────────────────────────────
#   Unicode: \u2020 = † (dagger, Level-2) \u2021 = ‡ (double-dagger, Both-level)
#   Manuscript mapping:  * = \ast   † = \dagger   ‡ = \ddagger
est_labels <- c(
  # Within-Cluster
  "d_W1"    = expression(d[W1]),
  "d_W2"    = expression(d[W2]),
  "dstar_W1"= expression(d[W1]^"*"),
  "dstar_W2"= expression(d[W2]^"*"),
  "dstar_W3"= expression(d[W3]^"*"),
  "ddag_W1" = expression(d[W1]^"\u2020"),
  "ddag_W2" = expression(d[W2]^"\u2020"),
  "ddag_W3" = expression(d[W3]^"\u2020"),
  "dddag_W1"= expression(d[W1]^"\u2021"),
  "dddag_W2"= expression(d[W2]^"\u2021"),
  "dddag_W3"= expression(d[W3]^"\u2021"),
  # Between-Cluster
  "d_B1"    = expression(d[B1]),
  "d_B2"    = expression(d[B2]),
  "dstar_B1"= expression(d[B1]^"*"),
  "dstar_B2"= expression(d[B2]^"*"),
  "dstar_B3"= expression(d[B3]^"*"),
  "ddag_B1" = expression(d[B1]^"\u2020"),
  "ddag_B2" = expression(d[B2]^"\u2020"),
  "ddag_B3" = expression(d[B3]^"\u2020"),
  "dddag_B1"= expression(d[B1]^"\u2021"),
  "dddag_B2"= expression(d[B2]^"\u2021"),
  "dddag_B3"= expression(d[B3]^"\u2021"),
  # Total Clusters
  "d_T1"    = expression(d[T1]),
  "d_T2"    = expression(d[T2]),
  "dstar_T1"= expression(d[T1]^"*"),
  "dstar_T2"= expression(d[T2]^"*"),
  "dstar_T3"= expression(d[T3]^"*"),
  "ddag_T1" = expression(d[T1]^"\u2020"),
  "ddag_T2" = expression(d[T2]^"\u2020"),
  "ddag_T3" = expression(d[T3]^"\u2020"),
  "dddag_T1"= expression(d[T1]^"\u2021"),
  "dddag_T2"= expression(d[T2]^"\u2021"),
  "dddag_T3"= expression(d[T3]^"\u2021")
)

all_smd <- bind_rows(res_unadj, res_within, res_between, res_both) %>%
  mutate(
    CI_Lower           = Estimate - 1.96 * Full_SE,
    CI_Upper           = Estimate + 1.96 * Full_SE,
    Pragmatic_CI_Lower = Estimate - 1.96 * Pragmatic_SE,
    Pragmatic_CI_Upper = Estimate + 1.96 * Pragmatic_SE,
    Model      = factor(Model,      levels = model_levels),
    Type       = factor(Type,       levels = type_levels),
    Estimator  = factor(Estimator,  levels = est_order)
  ) %>%
  arrange(Type, Estimator)

cat("\n  All SMD Estimators (first 15 rows):\n")
print(head(all_smd[, c("Model","Estimator","Estimate","Full_SE",
                       "CI_Lower","CI_Upper")], 15),
      row.names = FALSE, digits = 4)
cat(sprintf("\n  Total estimators computed: %d\n\n", nrow(all_smd)))

################################################################################
# 10. SUPPLEMENTARY NUMERICAL CHECKS
################################################################################
cat("--- NUMERICAL CHECKS ---\n\n")

# 10a. Algebraic equivalence Type 2 = Type 3
check_type23 <- all_smd %>%
  filter(grepl("W2$|B2$|T2$|W3$|B3$|T3$", as.character(Estimator)),
         Model != "Unadjusted Model") %>%
  mutate(
    num = as.integer(sub(".*([123])$", "\\1", as.character(Estimator))),
    dim = sub(".*_([WBT])[23]$", "\\1", as.character(Estimator))
  ) %>%
  select(Model, dim, num, Estimate) %>%
  tidyr::pivot_wider(names_from = num, values_from = Estimate,
                     names_prefix = "Type") %>%
  mutate(diff_2v3 = abs(Type2 - Type3))

cat("  10a. Algebraic equivalence Type 2 = Type 3:\n")
cat(sprintf("       Max |d_Type2 - d_Type3|: %.2e\n\n",
            max(check_type23$diff_2v3, na.rm = TRUE)))

# 10b. Pseudo-R2 correction illustration
naive_dW2  <- vc1$beta_G / sqrt(vc1$sigma2_W)
corr_dW2   <- all_smd %>% filter(as.character(Estimator) == "dstar_W2") %>%
  pull(Estimate)
d_W2_unadj <- all_smd %>% filter(as.character(Estimator) == "d_W2") %>%
  pull(Estimate)
inflation_pct <- (naive_dW2 / corr_dW2 - 1) * 100

cat("  10b. Pseudo-R2 correction (within-cluster, level-1 adj.):\n")
cat(sprintf("       Naive  d*_W2: %.4f\n", naive_dW2))
cat(sprintf("       Corrected d*_W2 (Type 2): %.4f\n", corr_dW2))
cat(sprintf("       Unadjusted d_W2: %.4f\n", d_W2_unadj))
cat(sprintf("       Inflation without correction: %.1f%%\n\n", inflation_pct))

# 10c. ICC inflation
cat("  10c. ICC change under level-1 adjustment:\n")
cat(sprintf("       Unadjusted rho = %.4f  -->  Level-1 rho* = %.4f\n\n",
            vc0$rho, vc1$rho))

# 10d. Both-level decomposition
dT2_unadj <- all_smd %>% filter(as.character(Estimator) == "d_T2")     %>% pull(Estimate)
dT2_l1    <- all_smd %>% filter(as.character(Estimator) == "dstar_T2") %>% pull(Estimate)
dT2_both  <- all_smd %>% filter(as.character(Estimator) == "dddag_T2") %>% pull(Estimate)

cat("  10d. Both-level SMD decomposition (total-cluster):\n")
cat(sprintf("       d_T2 unadjusted = %.4f  |  d*_T2 = %.4f  |  d‡_T2 = %.4f\n",
            dT2_unadj, dT2_l1, dT2_both))
cat(sprintf("       Total increase unadj -> both: +%.1f%%\n",
            (dT2_both / dT2_unadj - 1) * 100))
cat(sprintf("       Numerator: beta*_G = %.4f  --> beta‡_G = %.4f  (+%.1f%%)\n\n",
            vc1$beta_G, vc3$beta_G, (vc3$beta_G / vc1$beta_G - 1) * 100))

# 10e. Precision gain
se_ratio <- sqrt(vc0$var_betaG) / sqrt(vc3$var_betaG)
cat("  10e. Precision gain unadjusted vs both-level:\n")
cat(sprintf("       SE ratio: %.3f  (%.1f%% SE reduction)\n\n",
            se_ratio, (1 - 1/se_ratio) * 100))

################################################################################
# 11. VISUALIZATIONS
################################################################################
cat("--- CREATING VISUALIZATIONS ---\n")

theme_paper <- theme_bw(base_size = 13) +
  theme(
    legend.position  = "bottom",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(face = "bold"),
    legend.text      = element_text(size = 11),
    legend.title     = element_text(size = 12, face = "bold"),
    strip.text       = element_text(face = "bold", size = 11)
  )

shapes_model <- c(
  "Unadjusted Model"                    = 16,
  "Level-1 Covariate Adjusted Model"    = 15,
  "Level-2 Covariate Adjusted Model"    = 17,
  "Both-level Covariate Adjusted Model" = 18
)

# ── Helper: build ordered x-axis labels for a given cluster level ─────────────
#   Returns only the estimators that exist for that level, in canonical order.
make_axis_labels <- function(lv) {
  # all possible estimators for this level in order
  ordered_ests <- est_order[grepl(paste0("_", lv, "[123]$"), est_order)]
  # labels as expressions
  est_labels[ordered_ests]
}

# ── Figure 1: All estimators with 95% CIs (faceted by cluster level) ──────────
#
#   X-axis order within each facet:
#     [d_W1, d*_W1, d†_W1, d‡_W1] [d_W2, d*_W2, d†_W2, d‡_W2]
#     [d*_W3, d†_W3, d‡_W3]   (no unadjusted Type 3)
#
#   Shapes distinguish the four model specifications.

# Build the label vector for Figure 1 (all levels)
fig1_ests   <- intersect(est_order, levels(all_smd$Estimator))
fig1_labels <- est_labels[fig1_ests]

p1 <- ggplot(all_smd,
             aes(x = Estimator, y = Estimate, shape = Model)) +
  geom_hline(yintercept = 0, colour = "black", alpha = 0.6) +
  geom_point(size = 3, position = position_dodge(0.65), colour = "black") +
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper),
                width = 0.28, position = position_dodge(0.65),
                colour = "black", alpha = 0.75) +
  facet_wrap(~ Type, scales = "free_x", nrow = 1) +
  scale_shape_manual(values = shapes_model) +
  scale_x_discrete(labels = est_labels) +
  scale_y_continuous(limits = c(-0.25, 1.05),
                     breaks  = seq(-0.2, 1.0, 0.2)) +
  labs(
    y       = "SMD Estimate (Cohen's d)",
    x       = "Estimator",
    shape   = "Model",
    caption = paste0(
      "Error bars: 95% CI = d \u00b1 1.96 \u00d7 SE(d).  ",
      "Superscripts: * = Level-1,  \u2020 = Level-2,  \u2021 = Both-level"
    )
  ) +
  theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))

ggsave(file.path(output_dir, "Figure1_all_estimators.png"),
       p1, width = 17, height = 7, dpi = 300)

# ── Figures 7A-C: Approximate sampling variances by cluster level ─────────────
#
#   Same canonical ordering on x-axis.
#   Lines connect points within each model to reveal cross-model patterns.

plot_variance_curve <- function(type_label, ylim_vec, ybrk_vec) {
  dat <- all_smd %>% filter(Type == type_label)
  ggplot(dat, aes(x = Estimator, y = Full_Variance,
                  group = Model, shape = Model, linetype = Model)) +
    geom_line(linewidth = 0.8, colour = "black") +
    geom_point(size = 3, colour = "black") +
    geom_text(aes(label = sprintf("%.4f", Full_Variance)),
              vjust = -0.65, size = 2.9, colour = "black",
              show.legend = FALSE) +
    scale_shape_manual(values    = shapes_model) +
    scale_linetype_manual(values = c("solid", "dashed", "dotdash", "dotted")) +
    scale_x_discrete(labels = est_labels) +
    scale_y_continuous(limits = ylim_vec, breaks = ybrk_vec) +
    labs(
      y        = "Approximate Sampling Variance",
      x        = "Estimator",
      shape    = "Model",
      linetype = "Model",
      caption  = paste0(
        "Superscripts: * = Level-1,  \u2020 = Level-2,  \u2021 = Both-level"
      )
    ) +
    theme_paper +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))
}

p7A <- plot_variance_curve("Within-Cluster",
                           c(0.0070, 0.0092), seq(0.007,  0.009,  0.0005))
p7B <- plot_variance_curve("Between-Cluster",
                           c(0.040,  0.050),  seq(0.040,  0.050,  0.002))
p7C <- plot_variance_curve("Total Clusters",
                           c(0.006,  0.0082), seq(0.006,  0.008,  0.0005))

ggsave(file.path(output_dir, "Figure7A_variance_Within-Cluster.png"),
       p7A, width = 12, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure7B_variance_Between-Cluster.png"),
       p7B, width = 12, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure7C_variance_Total_Clusters.png"),
       p7C, width = 12, height = 7, dpi = 300)

# ── Figures 2A-C: Estimators by type ─────────────────────────────────────────
plot_by_type <- function(type_num) {
  dat <- all_smd %>%
    filter(grepl(paste0("[WBT]", type_num, "$"), as.character(Estimator)))
  ggplot(dat, aes(x = Type, y = Estimate, shape = Model)) +
    geom_hline(yintercept = 0, colour = "black") +
    geom_point(position = position_dodge(0.7), size = 3, colour = "black") +
    geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper),
                  width = 0.25, position = position_dodge(0.7),
                  colour = "black") +
    scale_shape_manual(values = shapes_model) +
    scale_y_continuous(limits = c(-0.25, 1.05),
                       breaks  = seq(-0.2, 1.0, 0.2)) +
    labs(y = "SMD Estimate (Cohen's d)", x = "Cluster Level", shape = "Model") +
    theme_paper
}

ggsave(file.path(output_dir, "Figure2A_type1_estimators.png"),
       plot_by_type(1), width = 12, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure2B_type2_estimators.png"),
       plot_by_type(2), width = 12, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure2C_type3_estimators.png"),
       plot_by_type(3), width = 12, height = 7, dpi = 300)

# ── Figure 3: Full vs Pragmatic SE ────────────────────────────────────────────
p3_dat <- all_smd %>%
  select(Model, Type, Estimator, Full_SE, Pragmatic_SE) %>%
  pivot_longer(c(Full_SE, Pragmatic_SE),
               names_to  = "SE_Type", values_to = "SE") %>%
  mutate(SE_Type = recode(SE_Type,
                          "Full_SE"      = "Full Variance",
                          "Pragmatic_SE" = "Pragmatic Variance"))

p3 <- ggplot(p3_dat, aes(x = Estimator, y = SE, fill = SE_Type)) +
  geom_bar(stat = "identity", position = "dodge",
           alpha = 0.85, width = 0.75, colour = "black", linewidth = 0.2) +
  facet_grid(Model ~ Type, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Full Variance"      = "grey30",
                               "Pragmatic Variance" = "grey80")) +
  scale_x_discrete(labels = est_labels) +
  scale_y_continuous(limits = c(0, 0.30), breaks = seq(0, 0.30, 0.05)) +
  labs(y = "Standard Error", x = "Estimator", fill = "Formula") +
  theme_paper +
  theme(axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        strip.text.y = element_text(size = 8))

ggsave(file.path(output_dir, "Figure3_full_vs_pragmatic_SE.png"),
       p3, width = 16, height = 10, dpi = 300)

# ── Figures 4, 5, 6 (unchanged from original) ────────────────────────────────
p4_dat <- hlm_summary %>%
  mutate(Model = factor(c("Unadjusted Model",
                          "Level-1 Covariate Adjusted Model",
                          "Level-2 Covariate Adjusted Model",
                          "Both-level Covariate Adjusted Model"),
                        levels = model_levels)) %>%
  select(Model, sigma2_W, sigma2_B) %>%
  pivot_longer(c(sigma2_W, sigma2_B),
               names_to = "Component", values_to = "Variance") %>%
  mutate(Component = recode(Component,
                            "sigma2_W" = "Within-Cluster",
                            "sigma2_B" = "Between-Cluster"),
         Component = factor(Component,
                            levels = c("Within-Cluster", "Between-Cluster")))

p4 <- ggplot(p4_dat, aes(x = Model, y = Variance, fill = Component)) +
  geom_bar(stat = "identity", position = position_dodge(0.7),
           alpha = 0.85, width = 0.7, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.3f", Variance)),
            position = position_dodge(0.7), vjust = -0.4,
            size = 3.3, colour = "black") +
  scale_fill_manual(values = c("Within-Cluster"  = "grey80",
                               "Between-Cluster" = "grey30")) +
  scale_y_continuous(limits = c(0, 85)) +
  labs(y = "Variance Component Estimate",
       x = "Model Specification", fill = "Component") +
  theme_paper +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(output_dir, "Figure4_variance_components.png"),
       p4, width = 11, height = 7, dpi = 300)

p5_dat <- data.frame(
  Model = rep(c("Level-1 Covariate Adjusted Model",
                "Level-2 Covariate Adjusted Model",
                "Both-level Covariate Adjusted Model"), each = 2),
  Component = rep(c("Within-Cluster", "Between-Cluster"), 3),
  R2_pct = c(R2_W_star    * 100, R2_B_star    * 100,
             R2_W_dagger  * 100, R2_B_dagger  * 100,
             R2_W_ddagger * 100, R2_B_ddagger * 100)
) %>%
  mutate(Model     = factor(Model, levels = model_levels),
         Component = factor(Component,
                            levels = c("Within-Cluster", "Between-Cluster")))

p5 <- ggplot(p5_dat, aes(x = Model, y = R2_pct, fill = Component)) +
  geom_bar(stat = "identity", position = position_dodge(0.7),
           alpha = 0.85, width = 0.7, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.2f%%", R2_pct)),
            position = position_dodge(0.7), vjust = -0.4,
            size = 3.5, colour = "black") +
  scale_fill_manual(values = c("Within-Cluster"  = "grey80",
                               "Between-Cluster" = "grey30")) +
  scale_y_continuous(limits = c(0, 42), breaks = seq(0, 40, 10),
                     expand = c(0, 0)) +
  labs(y = "Variance Reduction (%)",
       x = "Model Specification", fill = "Component") +
  theme_paper +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(output_dir, "Figure5_pseudo_R2.png"),
       p5, width = 11, height = 7, dpi = 300)

p6_dat <- data.frame(
  Model  = factor(model_levels, levels = model_levels),
  beta_G = c(vc0$beta_G, vc1$beta_G, vc2$beta_G, vc3$beta_G),
  SE     = sqrt(c(vc0$var_betaG, vc1$var_betaG,
                  vc2$var_betaG, vc3$var_betaG))
) %>%
  mutate(CI_Lo = beta_G - 1.96 * SE, CI_Hi = beta_G + 1.96 * SE)

p6 <- ggplot(p6_dat, aes(x = Model, y = beta_G)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", alpha = 0.6) +
  geom_point(size = 3.5, colour = "black") +
  geom_errorbar(aes(ymin = CI_Lo, ymax = CI_Hi),
                width = 0.18, linewidth = 0.6, colour = "black") +
  geom_text(aes(label = sprintf("%.4f", beta_G)),
            hjust = -0.25, vjust = -0.6, size = 3.5, colour = "black") +
  coord_flip() +
  scale_y_continuous(limits = c(-1, 3.5), breaks = seq(-1, 3, 1)) +
  labs(x = "Model Specification", y = expression(hat(beta)[G])) +
  theme_paper

ggsave(file.path(output_dir, "Figure6_treatment_effects.png"),
       p6, width = 12, height = 6, dpi = 300)

cat("  Figures 1-7 saved to Output/\n\n")

################################################################################
# 12. SAVE RESULTS — CSV AND EXCEL
################################################################################
#
#  CSV outputs (unchanged columns, updated Estimator names):
#    SMD_all_estimates.csv   — all estimators with full and pragmatic variances
#    HLM_summary.csv         — variance components and pseudo-R2 across models
#
#  Excel output (new):
#    SMD_results.xlsx        — multi-sheet workbook for the Synthesis section:
#      Sheet 1: HLM_Summary        — matches manuscript Table 1
#      Sheet 2: SMD_Unadjusted     — unadjusted Type 1 and Type 2
#      Sheet 3: SMD_Level1         — level-1 adjusted Types 1/2/3
#      Sheet 4: SMD_Level2         — level-2 adjusted Types 1/2/3
#      Sheet 5: SMD_BothLevel      — both-level adjusted Types 1/2/3
#      Sheet 6: SMD_AllEstimators  — full combined table (ordered)

write.csv(all_smd,     file.path(output_dir, "SMD_all_estimates.csv"),
          row.names = FALSE)
write.csv(hlm_summary, file.path(output_dir, "HLM_summary.csv"),
          row.names = FALSE)

# ── Excel workbook ─────────────────────────────────────────────────────────────
wb <- createWorkbook()

# Helper: write a data frame to a sheet with bold header and auto-width columns
add_sheet <- function(wb, sheet_name, df) {
  addWorksheet(wb, sheet_name)
  header_style <- createStyle(textDecoration = "bold",
                              fgFill = "#D9E1F2",
                              border = "Bottom",
                              borderColour = "#4472C4")
  body_style   <- createStyle(numFmt = "0.0000",
                              border = "LeftRight",
                              borderColour = "#D3D3D3")
  pct_cols     <- grep("pct|R2", names(df))
  
  writeData(wb, sheet_name, df, startRow = 1, startCol = 1)
  addStyle(wb, sheet_name, header_style,
           rows = 1, cols = seq_len(ncol(df)), gridExpand = TRUE)
  addStyle(wb, sheet_name, body_style,
           rows = seq(2, nrow(df) + 1), cols = seq_len(ncol(df)),
           gridExpand = TRUE, stack = TRUE)
  if (length(pct_cols) > 0) {
    pct_style <- createStyle(numFmt = "0.00")
    addStyle(wb, sheet_name, pct_style,
             rows = seq(2, nrow(df) + 1), cols = pct_cols,
             gridExpand = TRUE, stack = TRUE)
  }
  setColWidths(wb, sheet_name, cols = seq_len(ncol(df)),
               widths = "auto")
}

# Build per-model SMD tables with rounded display columns
smd_display_cols <- c("Estimator", "Type", "Estimate",
                      "Full_Variance", "Full_SE",
                      "Pragmatic_Variance", "Pragmatic_SE",
                      "CI_Lower", "CI_Upper")

make_smd_sheet <- function(model_name) {
  all_smd %>%
    filter(Model == model_name) %>%
    select(all_of(smd_display_cols)) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)),
           Estimator = as.character(Estimator))
}

add_sheet(wb, "HLM_Summary",       hlm_summary)
add_sheet(wb, "SMD_Unadjusted",    make_smd_sheet("Unadjusted Model"))
add_sheet(wb, "SMD_Level1",        make_smd_sheet("Level-1 Covariate Adjusted Model"))
add_sheet(wb, "SMD_Level2",        make_smd_sheet("Level-2 Covariate Adjusted Model"))
add_sheet(wb, "SMD_BothLevel",     make_smd_sheet("Both-level Covariate Adjusted Model"))
add_sheet(wb, "SMD_AllEstimators",
          all_smd %>%
            select(all_of(c("Model", smd_display_cols))) %>%
            mutate(across(where(is.numeric), ~ round(.x, 4)),
                   Estimator = as.character(Estimator),
                   Model     = as.character(Model)))

saveWorkbook(wb, file.path(output_dir, "SMD_results.xlsx"), overwrite = TRUE)
cat("  SMD_results.xlsx saved to Output/\n\n")

################################################################################
# 13. TECHNICAL NOTES
################################################################################

cat("--- TECHNICAL NOTES ---\n\n")
cat("  Centering applied:\n")
cat("    std_mark     --> group-mean centred (xw_centered; Level-1)\n")
cat("    school mean  --> retained as xb_school_mean (Level-2)\n")
cat("    girl_c, agetest_c, lowstream_c --> grand-mean centred\n\n")
cat("  Variance component estimates:\n")
for (nm in c("Unadjusted", "Level-1 Adj.", "Level-2 Adj.", "Both-level Adj.")) {
  row <- hlm_summary[hlm_summary$Model == nm, ]
  cat(sprintf(
    "    %-20s  sigma2_W=%.4f  sigma2_B=%.4f  rho=%.4f  R2_W=%5.2f%%  R2_B=%5.2f%%  R2_T=%5.2f%%\n",
    nm, row$sigma2_W, row$sigma2_B, row$rho,
    row$R2_W_pct, row$R2_B_pct, row$R2_T_pct))
}

cat("\n=====================================================================\n")
cat("  PART I COMPLETE — results saved to Output/\n")
cat("=====================================================================\n\n")

################################################################################
#                                                                              #
#  PART II: SIMULATION STUDY                                                   #
#                                                                              #
#  Objective                                                                   #
#  ---------                                                                   #
#  Demonstrate the finite-sample performance of the proposed covariate-        #
#  adjusted cluster SMD estimators. Evaluates empirical bias, standard error   #
#  estimation accuracy, and 95% confidence interval coverage under a targeted  #
#  data-generating scenario.                                                   #
#                                                                              #
#  Design parameters (Single Illustrative Condition; n_sim = 500)              #
#  --------------------------------------------------------------              #
#    M     : number of clusters         50                                     #
#    n_j   : cluster size (balanced)    20                                     #
#    rho   : intraclass correlation     0.20                                   #
#    R2_W  : L1 variance reduction      0.30                                   #
#    R2_B  : L2 variance reduction      0.40                                   #
#    delta : true total-scale SMD       0.30                                   #
#                                                                              #
#  Outcomes Evaluated                                                          #
#  ------------------                                                          #
#    1. Mean Estimate : Average of the simulated SMD estimates                 #
#    2. Empirical Bias: mean(Estimate) - True_SMD                              #
#    3. Empirical SE  : sd(Estimate)                                           #
#    4. Average Est SE: mean(Full_SE) based on proposed analytical formulas    #
#    5. CI Coverage   : Proportion of 95% CIs capturing the True_SMD           #
#                                                                              #
#  Data-generating model                                                       #
#  ----------------------                                                      #
#    Level 1: y_ij = beta0_i + gamma_w*Xw_ij + e_ij,  e_ij ~ N(0, sigma2_W)    #
#    Level 2: beta0_i = gamma00 + beta_trt*TREAT_i + gamma_b*Xb_i + u_i        #
#             u_i ~ N(0, sigma2_B)                                             #
#                                                                              #
#    Parameterisation:                                                         #
#      sigma2_T = 100                                                          #
#      sigma2_W = (1 - rho) * sigma2_T                                         #
#      sigma2_B = rho * sigma2_T                                               #
#      gamma_w  = sqrt(R2_W * sigma2_W) (exact L1 variance reduction)          #
#      gamma_b  = sqrt(R2_B * sigma2_B) (exact L2 variance reduction)          #
#      beta_trt = delta * sqrt(sigma2_T) (treatment effect on raw scale)       #
#                                                                              #
################################################################################

################################################################################
# Covariate-Adjusted Standardized Mean Differences in Cluster-Randomized Trials
# PART II: SIMULATION STUDY 
################################################################################

cat("================================================================================\n")
cat(" PART II: SIMULATION STUDY\n")
cat("================================================================================\n\n")

# Load required packages
if (!requireNamespace("merDeriv", quietly = TRUE)) install.packages("merDeriv")
if (!requireNamespace("pbapply", quietly = TRUE)) install.packages("pbapply")

library(lme4)
library(dplyr)
library(pbapply)
library(merDeriv)

set.seed(12345)

################################################################################
# 1. DESIGN FACTORS 
################################################################################

n_rep   <- 500        
M       <- 50         
n_j     <- 20         
N       <- M * n_j

tau2    <- 0.20       # between-cluster residual variance (sigma^2_B)
sigma2  <- 0.80       # within-cluster residual variance (sigma^2_W)
rho     <- tau2 / (tau2 + sigma2)

beta_trt <- 0.30     

gamma_w <- 0.30       # Level-1 covariate effect
gamma_b <- 0.40       # Level-2 covariate effect

################################################################################
# 2. CORE SMD COMPUTATION FUNCTION
################################################################################

compute_smd <- function(beta_G, var_betaG,
                        s2W_adj, s2B_adj,
                        var_sW2, var_sB2, cov_sBW2,
                        S2W_mom, rho_unadj,
                        R2_W, R2_B,
                        N, M,
                        label = "") {
  
  eps <- 1e-8
  
  s2W_rec <- s2W_adj / max(1 - R2_W, eps)
  s2B_rec <- s2B_adj / max(1 - R2_B, eps)
  s2T_rec <- s2W_rec + s2B_rec
  
  t_G <- beta_G / sqrt(var_betaG)
  A22inv <- var_betaG / s2W_adj
  
  # ── Type 1 (MoM) ─────────────────────────────────────────
  d_W1 <- beta_G / sqrt(S2W_mom)
  d_B1 <- d_W1 * sqrt((1 - rho_unadj) / max(rho_unadj, eps))
  d_T1 <- d_W1 * sqrt(1 - rho_unadj)
  
  v_W1 <- var_betaG * (1 - R2_W) / s2W_adj + d_W1^2 / (2 * (N - M))
  v_B1 <- var_betaG * (1 - R2_B) / s2B_adj + d_B1^2 / (2 * (N - M))
  v_T1 <- var_betaG / s2T_rec + d_T1^2 / (2 * (N - M))
  
  # ── Type 2 (MLE + pseudo-R²) ─────────────────────────────
  d_W2 <- beta_G / sqrt(s2W_adj) * sqrt(1 - R2_W)
  d_B2 <- beta_G / sqrt(s2B_adj) * sqrt(1 - R2_B)
  d_T2 <- beta_G / sqrt(s2T_rec)
  
  v_W2 <- var_betaG * (1 - R2_W) / s2W_adj +
    var_sW2 * d_W2^2 / (4 * s2W_adj^2)
  
  v_B2 <- var_betaG * (1 - R2_B) / s2B_adj +
    var_sB2 * d_B2^2 / (4 * s2B_adj^2)
  
  v_T2 <- var_betaG / s2T_rec +
    (var_sB2 / (1 - R2_B)^2 +
       var_sW2 / (1 - R2_W)^2 +
       2 * cov_sBW2 / ((1 - R2_B) * (1 - R2_W))) *
    d_T2^2 / (4 * s2T_rec^2)
  
  # ── Type 3 (t-statistic) ─────────────────────────────────
  d_W3 <- t_G * sqrt(A22inv * (1 - R2_W))
  d_B3 <- t_G * sqrt(A22inv) * sqrt(s2W_adj / max(s2B_adj, eps)) *
    sqrt(1 - R2_B)
  d_T3 <- t_G * sqrt(A22inv * s2W_adj / s2T_rec)
  
  data.frame(
    Estimator = c("d_W1","d_W2","d_W3",
                  "d_B1","d_B2","d_B3",
                  "d_T1","d_T2","d_T3"),
    Estimate = c(d_W1,d_W2,d_W3,
                 d_B1,d_B2,d_B3,
                 d_T1,d_T2,d_T3),
    Full_SE = sqrt(c(v_W1,v_W2,v_W2,
                     v_B1,v_B2,v_B2,
                     v_T1,v_T2,v_T2)),
    stringsAsFactors = FALSE
  )
}

################################################################################
# 3. HELPER FUNCTIONS
################################################################################

generate_data <- function() {
  group <- rep(1:M, each = n_j)
  trt_cluster <- rbinom(M, 1, 0.5)
  trt <- rep(trt_cluster, each = n_j)
  
  Xb <- rnorm(M, 0, 1)
  Xb_rep <- rep(Xb, each = n_j)
  Xw <- rnorm(N, 0, 1)
  
  u_j <- rnorm(M, 0, sqrt(tau2))
  u <- rep(u_j, each = n_j)
  e <- rnorm(N, 0, sqrt(sigma2))
  
  y <- beta_trt * trt + gamma_w * Xw + gamma_b * Xb_rep + u + e
  
  data.frame(y, trt, group, Xw, Xb_rep)
}

extract_vc <- function(model) {
  # Requires merDeriv for full=TRUE
  V <- vcov(model, full = TRUE)
  n_fix <- length(fixef(model))
  
  sigma2_B <- as.numeric(VarCorr(model)$group)
  sigma2_W <- sigma(model)^2
  
  list(
    beta_G    = fixef(model)[["trt"]],
    var_betaG = as.numeric(vcov(model)["trt","trt"]),
    sigma2_W  = sigma2_W,
    sigma2_B  = sigma2_B,
    sigma2_T  = sigma2_W + sigma2_B,
    rho       = sigma2_B / (sigma2_W + sigma2_B),
    var_sW2   = V[n_fix + 2, n_fix + 2],
    var_sB2   = V[n_fix + 1, n_fix + 1],
    cov_sBW2  = V[n_fix + 1, n_fix + 2]
  )
}

safe_r2 <- function(v0, v1) max(0, (v0 - v1) / v0)

################################################################################
# 4. SINGLE REPLICATION
################################################################################

run_one <- function() {
  dat <- generate_data()
  
  dat <- dat %>%
    group_by(group) %>%
    mutate(Xw_c = Xw - mean(Xw)) %>%
    ungroup()
  
  # Suppress convergence messages to keep console clean during simulation
  m0 <- suppressMessages(lmer(y ~ trt + (1|group), data = dat, REML = TRUE))
  m1 <- suppressMessages(lmer(y ~ trt + Xw_c + (1|group), data = dat, REML = TRUE))
  m2 <- suppressMessages(lmer(y ~ trt + Xb_rep + (1|group), data = dat, REML = TRUE))
  m3 <- suppressMessages(lmer(y ~ trt + Xw_c + Xb_rep + (1|group), data = dat, REML = TRUE))
  
  vc0 <- extract_vc(m0)
  vc1 <- extract_vc(m1)
  vc2 <- extract_vc(m2)
  vc3 <- extract_vc(m3)
  
  R2_W_star <- safe_r2(vc0$sigma2_W, vc1$sigma2_W)
  R2_B_star <- safe_r2(vc0$sigma2_B, vc1$sigma2_B)
  
  R2_W_dag  <- safe_r2(vc0$sigma2_W, vc2$sigma2_W)
  R2_B_dag  <- safe_r2(vc0$sigma2_B, vc2$sigma2_B)
  
  R2_W_ddag <- safe_r2(vc0$sigma2_W, vc3$sigma2_W)
  R2_B_ddag <- safe_r2(vc0$sigma2_B, vc3$sigma2_B)
  
  S2W <- {
    fit <- lm(y ~ factor(group) - 1, data = dat)
    sum(residuals(fit)^2) / (N - M)
  }
  
  # Compute for Unadjusted Model
  res0 <- compute_smd(
    beta_G = vc0$beta_G, var_betaG = vc0$var_betaG,
    s2W_adj = vc0$sigma2_W, s2B_adj = vc0$sigma2_B,
    var_sW2 = vc0$var_sW2, var_sB2 = vc0$var_sB2, cov_sBW2 = vc0$cov_sBW2,
    S2W_mom = S2W, rho_unadj = vc0$rho, R2_W = 0, R2_B = 0, N = N, M = M
  ) %>% mutate(Model = "Unadjusted") %>% filter(!grepl("3$", Estimator))
  
  # Compute for Level-1 Adjusted Model
  res1 <- compute_smd(
    beta_G = vc1$beta_G, var_betaG = vc1$var_betaG,
    s2W_adj = vc1$sigma2_W, s2B_adj = vc1$sigma2_B,
    var_sW2 = vc1$var_sW2, var_sB2 = vc1$var_sB2, cov_sBW2 = vc1$cov_sBW2,
    S2W_mom = S2W, rho_unadj = vc0$rho, R2_W = R2_W_star, R2_B = R2_B_star, N = N, M = M
  ) %>% mutate(Model = "Level-1")
  
  # Compute for Level-2 Adjusted Model
  res2 <- compute_smd(
    beta_G = vc2$beta_G, var_betaG = vc2$var_betaG,
    s2W_adj = vc2$sigma2_W, s2B_adj = vc2$sigma2_B,
    var_sW2 = vc2$var_sW2, var_sB2 = vc2$var_sB2, cov_sBW2 = vc2$cov_sBW2,
    S2W_mom = S2W, rho_unadj = vc0$rho, R2_W = R2_W_dag, R2_B = R2_B_dag, N = N, M = M
  ) %>% mutate(Model = "Level-2")
  
  # Compute for Both-Level Adjusted Model
  res3 <- compute_smd(
    beta_G = vc3$beta_G, var_betaG = vc3$var_betaG,
    s2W_adj = vc3$sigma2_W, s2B_adj = vc3$sigma2_B,
    var_sW2 = vc3$var_sW2, var_sB2 = vc3$var_sB2, cov_sBW2 = vc3$cov_sBW2,
    S2W_mom = S2W, rho_unadj = vc0$rho, R2_W = R2_W_ddag, R2_B = R2_B_ddag, N = N, M = M
  ) %>% mutate(Model = "Both-Level")
  
  all_res <- bind_rows(res0, res1, res2, res3)
  
  # Assign correct true marginal values based on the generated variances
  true_W <- beta_trt / sqrt(sigma2 + gamma_w^2)
  true_B <- beta_trt / sqrt(tau2 + gamma_b^2)
  true_T <- beta_trt / sqrt(tau2 + gamma_b^2 + sigma2 + gamma_w^2)
  
  all_res <- all_res %>%
    mutate(
      true_val = case_when(
        grepl("_W", Estimator) ~ true_W,
        grepl("_B", Estimator) ~ true_B,
        grepl("_T", Estimator) ~ true_T
      )
    )
  
  return(all_res)
}

################################################################################
# 5. RUN SIMULATION & 6. METRICS
################################################################################
cat("Running simulation...\n")

sim_results_list <- pblapply(1:n_rep, function(i) {
  tryCatch({ run_one() }, error = function(e) NULL)
})
sim_results <- bind_rows(sim_results_list)

summary_results <- sim_results %>%
  group_by(Model, Estimator) %>%
  summarise(
    True_Value = first(true_val),
    Mean_Est   = mean(Estimate, na.rm = TRUE),
    Bias       = mean(Estimate - true_val, na.rm = TRUE),
    Emp_SE     = sd(Estimate, na.rm = TRUE),
    Avg_SE     = mean(Full_SE, na.rm = TRUE),
    Coverage   = mean((Estimate - 1.96 * Full_SE) <= true_val & 
                        (Estimate + 1.96 * Full_SE) >= true_val, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nSimulation Summary:\n")
print(as.data.frame(summary_results), digits = 4)

################################################################################
# 7. SAVE SIMULATION OUTCOMES
################################################################################

# Generate a timestamp for the filename
timestamp <- format(Sys.time(), "%Y%m%d_%H%M")

# 1. Save as CSV for universal access (Excel, Google Sheets)
csv_filename <- paste0("SMD_Simulation_Summary_", timestamp, ".csv")
write.csv(summary_results, file.path(sim_dir, csv_filename), row.names = FALSE)

# 2. Save as RDS to preserve R-specific data types and factors
rds_filename <- paste0("SMD_Simulation_Summary_", timestamp, ".rds")
saveRDS(summary_results, file.path(sim_dir, rds_filename))

cat(sprintf("\nSimulation results successfully saved to: %s\n", sim_dir))
cat(sprintf("Files generated: %s and %s\n", csv_filename, rds_filename))