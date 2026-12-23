#!/usr/bin/env Rscript
# Deduplicate literature-linked reports by publication title (FAERS lit_ref field),
# write results/title_dedup/dedup_log.csv, and rerun main and co-listing models on the deduplicated set.
suppressPackageStartupMessages({
  library(data.table)
  library(logistf)
})
setDTthreads(1L)

root <- "."
out_dir <- file.path(root, "results/title_dedup")
new_dir <- out_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(new_dir, recursive = TRUE, showWarnings = FALSE)

d <- readRDS(file.path(root, "data/report_level/within_iih.rds"))
norm <- function(x) toupper(gsub("[[:space:]]+", " ", trimws(fifelse(is.na(x), "", x))))

r <- copy(d$reports)
r[, `:=`(
  sex_value = fifelse(nzchar(norm(sex)), norm(sex), norm(gndr_cod)),
  country_value = fifelse(nzchar(norm(reporter_country)), norm(reporter_country), norm(occr_country)),
  age_value = suppressWarnings(as.numeric(age)),
  age_unit = norm(age_cod),
  literature = nzchar(trimws(lit_ref))
)]
r[, age_years := fcase(
  age_unit %chin% c("YR", "YEAR", "YEARS"), age_value,
  age_unit %chin% c("MON", "MONTH", "MONTHS"), age_value / 12,
  age_unit %chin% c("WK", "WEEK", "WEEKS"), age_value / 52.1429,
  age_unit %chin% c("DY", "DAY", "DAYS"), age_value / 365.25,
  age_unit %chin% c("DEC", "DECADE", "DECADES"), age_value * 10,
  default = NA_real_
)]
r[age_years < 0 | age_years > 120, age_years := NA_real_]
r[, `:=`(
  age_decade = age_years / 10,
  female = fifelse(sex_value == "F", 1L, fifelse(sex_value == "M", 0L, NA_integer_))
)]

map <- fread(file.path(root, "dictionaries/event_pt_mapping.csv"))
map[, normalized_pt := norm(pt)]
rx <- unique(copy(d$reactions)[, normalized_pt := norm(pt)], by = c("primaryid", "normalized_pt"))
rx <- merge(rx, map[, .(normalized_pt, family, primary_composite, disease_marker)], by = "normalized_pt", all.x = TRUE)
rx[is.na(family), `:=`(family = "unmapped_pt", primary_composite = 0L, disease_marker = 0L)]
positive_composite <- unique(rx[primary_composite == 1L, primaryid])

pg <- copy(d$groups)
ids <- function(drug_name, scope_name = "PS", group_name = "iih") {
  pg[drug == drug_name & scope == scope_name & cohort == group_name, primaryid]
}
acet <- ids("acetazolamide")
topi <- ids("topiramate")
glauc <- ids("acetazolamide", group_name = "glaucoma")
overlap <- intersect(acet, topi)
acet <- setdiff(acet, overlap)
topi <- setdiff(topi, overlap)

members <- rbindlist(list(
  data.table(primaryid = acet, group = "acetazolamide_IIH"),
  data.table(primaryid = topi, group = "topiramate_IIH"),
  data.table(primaryid = glauc, group = "acetazolamide_glaucoma")
))
members <- merge(members, r[, .(primaryid, caseid, fda_dt, source_quarter, lit_ref, literature, age_years, age_decade, female)], by = "primaryid")
members[, composite := as.integer(primaryid %chin% positive_composite)]
members[, complete_case := !is.na(age_years) & !is.na(female)]

# Extract publication title from FAERS lit_ref field
extract_pub_title <- function(s) {
  s <- trimws(s)
  if (!nzchar(s)) return(NA_character_)
  if (tolower(s) %in% c("initial", "abstract", "full text", "follow up", "literature article")) {
    return(NA_character_)
  }
  # If caret-quoted title exists (^TITLE^), extract it
  m <- regmatches(s, regexpr("\\^[^\\^]{15,}\\^", s))
  if (length(m) == 1L && nzchar(m)) {
    return(gsub("\\^", "", m))
  }
  # Normalize ".." and "?" delimiters used in FAERS lit_ref
  s2 <- gsub("\\.\\.+", ".", s)
  s2 <- gsub("\\?", ".", s2)
  # Split on "." followed by space or uppercase letter (to handle "Ambati.Idiopathic"),
  # avoiding single-letter initials like "T.M."
  parts <- strsplit(s2, "(?<=[A-Za-z0-9\\)])\\.(?=\\s|[A-Z][a-z])", perl = TRUE)[[1]]
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]
  if (length(parts) < 2L) return(NA_character_)
  # Remove parts that are clearly author repeats or "et al" or "CASE REPORT" prefix alone
  # Usually parts[1] is authors, parts[2] is title; if parts[2] is duplicate author or < 15 chars, check parts[3]
  cand <- parts[2]
  if (length(parts) >= 3L && (toupper(cand) == toupper(parts[1]) || grepl("^ET AL", toupper(cand)) || nchar(cand) < 15 || toupper(cand) %in% c("ACETAZOLAMIDE", "CASE REPORT"))) {
    cand <- parts[3]
  }
  if (nchar(gsub("[^A-Za-z0-9]", "", cand)) < 15L) return(NA_character_)
  cand
}

members[, pub_title := vapply(lit_ref, extract_pub_title, character(1))]
members[, pub_title_norm := gsub("[^A-Z0-9]", "", toupper(fifelse(is.na(pub_title), "", pub_title)))]

# Deduplicate literature-linked reports within each cohort by normalized publication title
# Keep earliest fda_dt, then lowest primaryid (matching 14_within_iih_analyses.R duplicate_ rule)
lit_rows <- members[nzchar(pub_title_norm)]
setorder(lit_rows, group, pub_title_norm, fda_dt, primaryid)
lit_rows[, kept_primaryid := primaryid[1L], by = .(group, pub_title_norm)]
lit_rows[, cluster_size := .N, by = .(group, pub_title_norm)]
lit_rows[, is_removed := seq_len(.N) > 1L, by = .(group, pub_title_norm)]

removed <- lit_rows[is_removed == TRUE, .(
  primaryid, caseid, group, fda_dt, source_quarter,
  kept_primaryid, cluster_size, pub_title, pub_title_norm, lit_ref
)]
fwrite(removed, file.path(new_dir, "dedup_log.csv"))
message("Wrote dedup_log.csv: ", nrow(removed), " reports removed (",
        paste(removed[, .N, by = group][, paste0(group, "=", N)], collapse = ", "), ")")

dedup_ids <- setdiff(members$primaryid, removed$primaryid)
dedup_members <- members[primaryid %chin% dedup_ids]

# Helper functions matching 14_within_iih_analyses.R
compare_pair <- function(a, b, label, contrast) {
  na <- length(a); nb <- length(b)
  ka <- sum(a %chin% positive_composite); kb <- sum(b %chin% positive_composite)
  pa <- ka / na; pb <- kb / nb; interval <- DescTools::BinomDiffCI(ka, na, kb, nb, method = "score")
  cell <- c(ka, na - ka, kb, nb - kb)
  cc <- if (any(cell == 0)) 0.5 else 0
  corr <- cell + cc
  odds <- DescTools::OddsRatio(matrix(corr, nrow = 2, byrow = TRUE), method = "wald", conf.level = 0.95)
  or <- unname(odds[1])
  data.table(
    contrast = contrast, analysis = label, method = "unadjusted",
    a_events = ka, a_reports = na, b_events = kb, b_reports = nb,
    a_pct = 100 * pa, b_pct = 100 * pb,
    diff_pp = 100 * (pa - pb),
    diff_low = 100 * unname(interval[, "lwr.ci"]),
      diff_high = 100 * unname(interval[, "upr.ci"]),
    or = or, or_low = unname(odds[2]), or_high = unname(odds[3])
  )
}

product <- copy(d$products)
is_target <- function(name, ingredient, drug_name) {
  rule <- d$rules[drug == drug_name]; j <- paste(norm(name), norm(ingredient))
  grepl(rule$ingredient, j, fixed = TRUE) | grepl(paste0("(^|[^A-Z])(", rule$brands, ")([^A-Z]|$)"), j)
}
has_topi <- unique(product[is_target(drugname, prod_ai, "topiramate"), primaryid])
has_acet <- unique(product[is_target(drugname, prod_ai, "acetazolamide"), primaryid])

fit_reg <- function(dt, formula, label, contrast, method) {
  vars <- all.vars(formula)
  x <- dt[complete.cases(dt[, ..vars])]
  if (method == "firth") {
    fit <- suppressWarnings(logistf(formula, data = x))
    idx <- which(names(fit$coefficients) == "exposed")
    data.table(
      contrast = contrast, analysis = label, method = "firth",
      a_events = sum(x[exposed == 1, composite]), a_reports = nrow(x[exposed == 1]),
      b_events = sum(x[exposed == 0, composite]), b_reports = nrow(x[exposed == 0]),
      a_pct = NA_real_, b_pct = NA_real_, diff_pp = NA_real_, diff_low = NA_real_, diff_high = NA_real_,
      or = exp(fit$coefficients[idx]), or_low = exp(fit$ci.lower[idx]), or_high = exp(fit$ci.upper[idx])
    )
  } else {
    fit <- glm(formula, data = x, family = binomial())
    co <- summary(fit)$coefficients["exposed", ]
    data.table(
      contrast = contrast, analysis = label, method = "glm",
      a_events = sum(x[exposed == 1, composite]), a_reports = nrow(x[exposed == 1]),
      b_events = sum(x[exposed == 0, composite]), b_reports = nrow(x[exposed == 0]),
      a_pct = NA_real_, b_pct = NA_real_, diff_pp = NA_real_, diff_low = NA_real_, diff_high = NA_real_,
      or = exp(co[1]), or_low = exp(co[1] - qnorm(0.975) * co[2]), or_high = exp(co[1] + qnorm(0.975) * co[2])
    )
  }
}

run_suite <- function(m_dt, dataset_label) {
  a_all <- m_dt[group == "acetazolamide_IIH", primaryid]
  t_all <- m_dt[group == "topiramate_IIH", primaryid]
  g_all <- m_dt[group == "acetazolamide_glaucoma", primaryid]

  a_nocol <- setdiff(a_all, has_topi)
  t_nocol <- setdiff(t_all, has_acet)

  cc_iih <- m_dt[group %chin% c("acetazolamide_IIH", "topiramate_IIH") & complete_case]
  cc_iih[, exposed := as.integer(group == "acetazolamide_IIH")]
  cc_iih_nocol <- cc_iih[primaryid %chin% c(a_nocol, t_nocol)]

  cc_sec <- m_dt[group %chin% c("acetazolamide_IIH", "acetazolamide_glaucoma") & complete_case]
  cc_sec[, exposed := as.integer(group == "acetazolamide_IIH")]

  res <- rbindlist(list(
    compare_pair(a_all, t_all, "all_reports", "primary_acet_vs_topi_IIH"),
    compare_pair(a_nocol, t_nocol, "exclude_other_drug_any_role", "primary_acet_vs_topi_IIH"),
    compare_pair(a_all, g_all, "all_reports", "secondary_acet_IIH_vs_glaucoma"),
    fit_reg(cc_iih, composite ~ exposed, "complete_case_unadjusted", "primary_acet_vs_topi_IIH", "firth"),
    fit_reg(cc_iih, composite ~ exposed + age_decade + female, "complete_case_age_sex", "primary_acet_vs_topi_IIH", "firth"),
    fit_reg(cc_iih_nocol, composite ~ exposed + age_decade + female, "exclude_other_drug_any_role", "primary_acet_vs_topi_IIH", "firth"),
    fit_reg(cc_sec, composite ~ exposed, "complete_case_unadjusted", "secondary_acet_IIH_vs_glaucoma", "glm"),
    fit_reg(cc_sec, composite ~ exposed + age_decade + female, "all_reports_age_sex", "secondary_acet_IIH_vs_glaucoma", "glm")
  ))
  res[, dataset := dataset_label]
  res
}

old_res <- run_suite(members, "base")
new_res <- run_suite(dedup_members, "lit_dedup")
comp <- merge(
  old_res, new_res,
  by = c("contrast", "analysis", "method"),
  suffixes = c("_old", "_new"),
  sort = FALSE
)
fwrite(comp, file.path(out_dir, "lit_dedup_comparison.csv"))
print(comp[, .(contrast, analysis, method,
               old_n = paste0(a_events_old, "/", a_reports_old, " vs ", b_events_old, "/", b_reports_old),
               new_n = paste0(a_events_new, "/", a_reports_new, " vs ", b_events_new, "/", b_reports_new),
               or_old = round(or_old, 2), or_new = round(or_new, 2),
               diff_old = round(diff_pp_old, 1), diff_new = round(diff_pp_new, 1))])
