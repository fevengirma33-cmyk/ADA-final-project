###############################################################################
# class_diabetes_smoking.R  -  CLASS PROJECT analysis
# Question: Are type 2 diabetes and smoking associated with a new pancreatic
#           cancer diagnosis (2018-2024), and do income and education modify
#           these associations?
# HOW TO RUN: source("~/class_diabetes_smoking.R")   (about 1-3 minutes)
###############################################################################

## 0. Settings + helpers ---------------------------------------------------------
OUT     <- path.expand("~/pancreatic_outputs")     # folder with analytic.rds
SMALL_N <- 20                                      # All of Us rule: hide counts 1-19
set.seed(2026)
msg      <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
mask_n   <- function(n) ifelse(is.na(n), NA, ifelse(n > 0 & n < SMALL_N, paste0("<", SMALL_N),
                                                    format(n, big.mark = ",", trim = TRUE)))
n_pct    <- function(n, denom) ifelse(n > 0 & n < SMALL_N, paste0("<", SMALL_N),
                                      sprintf("%s (%.1f)", format(n, big.mark = ",", trim = TRUE), 100 * n / denom))
save_csv <- function(df, name) write.csv(df, file.path(OUT, name), row.names = FALSE)
suppressPackageStartupMessages(library(splines))

f_rds <- file.path(OUT, "analytic.rds")
if (!file.exists(f_rds)) stop("Cannot find ", f_rds)
d <- readRDS(f_rds)
msg("Loaded analytic.rds:", nrow(d), "people,", sum(d$case), "cases")

## 1. Prepare variables (reference group listed first) --------------------------
rl <- function(x, ref) { x <- droplevels(factor(x)); if (ref %in% levels(x)) relevel(x, ref) else x }
d$diabetes   <- factor(ifelse(d$t2d_any == 1, "Yes", "No"), levels = c("No", "Yes"))
d$ever_smoke <- factor(ifelse(d$smoking == "Never", "Never",
                              ifelse(d$smoking %in% c("Former", "Current", "Ever (status unknown)"), "Ever", "Unknown")),
                       levels = c("Never", "Ever", "Unknown"))
d$age10      <- d$age / 10
d$sex        <- rl(d$sex, "Female")
d$race_eth   <- rl(d$race_eth, "NH White")
d$income     <- rl(d$income, ">=$100k")
d$education  <- rl(d$education, "College grad+")
d$bmi_cat    <- rl(d$bmi_cat, "<25")
d$smoking    <- rl(d$smoking, "Never")
d$log_visits <- log1p(d$n_visits_pre)

## 2. Model formulas (adjustment sets from the DAGs) ------------------------------
demog <- "age10 + sex + race_eth"
f <- list(
  diabetes = list(
    M1 = "case ~ diabetes",
    M2 = paste("case ~ diabetes +", demog),
    M3 = paste("case ~ diabetes +", demog, "+ income + education + bmi_cat + smoking + chronic_panc + log_visits + ehr_years_pre")),
  smoking = list(
    M1 = "case ~ ever_smoke",
    M2 = paste("case ~ ever_smoke +", demog),
    M3 = paste("case ~ ever_smoke +", demog, "+ income + education + log_visits + ehr_years_pre")))
exposure_term <- c(diabetes = "diabetesYes", smoking = "ever_smokeEver")

fit <- function(fml, data = d) glm(as.formula(fml), data = data, family = binomial())
or_row <- function(m, term) {
  co <- summary(m)$coefficients
  if (!term %in% rownames(co)) return(c(OR = NA, lo = NA, hi = NA, p = NA))
  b <- co[term, 1]; se <- co[term, 2]
  c(OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = co[term, 4])
}
fmt <- function(r) sprintf("%.2f (%.2f-%.2f)", r["OR"], r["lo"], r["hi"])

## 3. Objective 1: crude and adjusted odds ratios --------------------------------
models <- lapply(f, function(ff) lapply(ff, fit))
obj1 <- do.call(rbind, lapply(names(models), function(e) do.call(rbind, lapply(names(models[[e]]), function(m) {
  r <- or_row(models[[e]][[m]], exposure_term[[e]])
  data.frame(exposure = e, model = m, OR_95CI = fmt(r), p_value = signif(r["p"], 3),
             AIC = round(AIC(models[[e]][[m]]), 1), n = nobs(models[[e]][[m]]))
}))))
save_csv(obj1, "class_obj1_odds_ratios.csv")
lrt_nested <- do.call(rbind, lapply(names(models), function(e) {
  a <- anova(models[[e]]$M1, models[[e]]$M2, models[[e]]$M3, test = "LRT")
  data.frame(exposure = e, comparison = c("M1", "M2 vs M1", "M3 vs M2"),
             df = a$Df, deviance_change = round(a$Deviance, 2), p_value = signif(a$`Pr(>Chi)`, 3))
}))
save_csv(lrt_nested, "class_obj1_nested_LRT.csv")

## 4. Objective 2: 2-group modifiers, unknowns left out, 1-df LRTs -----------------
d$inc2 <- factor(ifelse(d$income == "Unknown", NA, ifelse(d$income == "<$35k", "<$35k", ">=$35k")),
                 levels = c(">=$35k", "<$35k"))
d$edu2 <- factor(ifelse(d$education == "Unknown", NA, ifelse(d$education == "HS or less", "HS or less", "Some college+")),
                 levels = c("Some college+", "HS or less"))
d$smoke2 <- factor(ifelse(d$ever_smoke == "Unknown", NA, as.character(d$ever_smoke)), levels = c("Never", "Ever"))
ex2   <- c(diabetes = "diabetes", smoking = "smoke2")
term2 <- c(diabetes = "diabetesYes", smoking = "smoke2Ever")
lvl2  <- c(diabetes = "Yes", smoking = "Ever")
mods  <- c(income = "inc2", education = "edu2")
f3 <- function(e, mv) {
  ff <- f[[e]]$M3
  if (e == "smoking") ff <- sub("ever_smoke", "smoke2", ff)
  sub(paste0("\\b", mv, "\\b"), mods[[mv]], ff, perl = TRUE)
}
sub_data <- function(e, mv) droplevels(d[!is.na(d[[mods[[mv]]]]) & !is.na(d[[ex2[[e]]]]), ])

cells <- do.call(rbind, lapply(names(ex2), function(e) do.call(rbind, lapply(names(mods), function(mv) {
  s <- sub_data(e, mv); tb <- table(s[[mods[[mv]]]], s[[ex2[[e]]]], s$case)[, , "1", drop = FALSE]
  data.frame(exposure = e, modifier = mv, n_used = mask_n(nrow(s)), cases_used = mask_n(sum(s$case)),
             all_cells_over_20_cases = all(tb > SMALL_N))
}))))

obj2_lrt <- do.call(rbind, lapply(names(ex2), function(e) do.call(rbind, lapply(names(mods), function(mv) {
  s <- sub_data(e, mv); ff <- f3(e, mv)
  m0 <- fit(ff, s); m1 <- fit(paste(ff, "+", ex2[[e]], ":", mods[[mv]]), s)
  a <- anova(m0, m1, test = "LRT")
  ic <- or_row(m1, paste0(term2[[e]], ":", mods[[mv]], levels(s[[mods[[mv]]]])[2]))
  data.frame(exposure = e, modifier = mv, comparison = paste(rev(levels(s[[mods[[mv]]]])), collapse = " vs "),
             ratio_of_ORs_95CI = fmt(ic), interaction_df = a$Df[2],
             LR_chisq = round(a$Deviance[2], 2), p_value = signif(a$`Pr(>Chi)`[2], 3))
}))))

strat <- do.call(rbind, lapply(names(ex2), function(e) do.call(rbind, lapply(names(mods), function(mv) {
  s <- sub_data(e, mv)
  ff <- sub(paste0("\\+ ", mods[[mv]], " "), "+ ", f3(e, mv))
  do.call(rbind, lapply(levels(s[[mods[[mv]]]]), function(l) {
    ss <- droplevels(s[s[[mods[[mv]]]] == l, ])
    ce <- sum(ss$case[ss[[ex2[[e]]]] == lvl2[[e]]])
    if (ce <= SMALL_N || sum(ss$case) - ce <= SMALL_N)
      return(data.frame(exposure = e, modifier = mv, group = l, OR_95CI = "not estimated (20 or fewer cases)", p_value = NA))
    r <- or_row(fit(ff, ss), term2[[e]])
    data.frame(exposure = e, modifier = mv, group = l, OR_95CI = fmt(r), p_value = signif(r["p"], 3))
  }))
}))))
save_csv(cells, "class_obj2_cell_check.csv")
save_csv(obj2_lrt, "class_obj2_interaction_LRT.csv")
save_csv(strat, "class_obj2_stratified_odds_ratios.csv")

## 5. Assumption checks ------------------------------------------------------------
age_lin <- do.call(rbind, lapply(names(models), function(e) {
  m_sp <- fit(sub("age10", "ns(age10, df = 3)", f[[e]]$M3))
  a <- anova(models[[e]]$M3, m_sp, test = "LRT")
  data.frame(exposure = e, check = "Age: spline vs linear (LRT)", result = signif(a$`Pr(>Chi)`[2], 3))
}))
vif_gen <- function(m) {
  X <- model.matrix(m)[, -1, drop = FALSE]; R <- cor(X); detR <- det(R)
  assign <- attr(model.matrix(m), "assign")[-1]; labs <- attr(terms(m), "term.labels")
  setNames(sapply(seq_along(labs), function(j) {
    i <- which(assign == j); if (!length(i)) return(NA)
    g <- det(R[i, i, drop = FALSE]) * det(R[-i, -i, drop = FALSE]) / detR
    g^(1 / (2 * length(i)))
  }), labs)
}
vifs <- do.call(rbind, lapply(names(models), function(e) {
  v <- vif_gen(models[[e]]$M3)
  data.frame(exposure = e, term = names(v), GVIF_adj = round(v, 2), row.names = NULL)
}))
epp <- do.call(rbind, lapply(names(models), function(e)
  data.frame(exposure = e, check = "Cases per model parameter (M3)",
             result = round(sum(d$case) / (length(coef(models[[e]]$M3)) - 1), 1))))

## 6. Sensitivity analysis: drop cancers diagnosed in 2018 -------------------------
d_s <- d[!(d$case == 1 & !is.na(d$cancer_date) & d$cancer_date < as.Date("2019-01-01")), ]
sens <- do.call(rbind, lapply(names(models), function(e) {
  r <- or_row(fit(f[[e]]$M3, d_s), exposure_term[[e]])
  data.frame(exposure = e, analysis = "M3 excluding cancers diagnosed in 2018",
             cases = mask_n(sum(d_s$case)), OR_95CI = fmt(r), p_value = signif(r["p"], 3))
}))

## 7. Summary -------------------------------------------------------------------------
cat("\n================ CLASS PROJECT RESULTS ================\n")
cat("\n--- Objective 1: odds ratios ---\n");            print(obj1, row.names = FALSE)
cat("\n--- Nested model comparison (LRT) ---\n");      print(lrt_nested, row.names = FALSE)
cat("\n--- Objective 2: interaction tests ---\n");      print(obj2_lrt, row.names = FALSE)
cat("\n--- Objective 2: OR within each group ---\n");   print(strat, row.names = FALSE)
cat("\n--- Cell check (every group must be TRUE) ---\n"); print(cells, row.names = FALSE)
cat("\n--- Assumption checks ---\n");                   print(rbind(age_lin, epp), row.names = FALSE)
cat("Highest adjusted GVIF:", max(vifs$GVIF_adj, na.rm = TRUE), "(below 2.2 is fine)\n")
cat("\n--- Sensitivity analysis ---\n");                print(sens, row.names = FALSE)
msg("CLASS ANALYSIS DONE")