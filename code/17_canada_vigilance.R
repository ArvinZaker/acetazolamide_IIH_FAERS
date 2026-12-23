#!/usr/bin/env Rscript
# Cross-dataset Canada Vigilance analysis using FAERS-aligned definitions.
# Reads the local CVP extract in place; writes only aggregate outputs.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
options(datatable.fread.input.cmd.message = FALSE)

root <- "."
cv_dir <- Sys.getenv("CANADA_VIGILANCE_DIR")
stopifnot(nzchar(cv_dir), dir.exists(cv_dir))
out_dir <- file.path(root, "results/canada_vigilance")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

norm <- function(x) toupper(gsub("[[:space:]]+", " ", trimws(fifelse(is.na(x), "", x))))
clean_ws <- function(x) trimws(stringi::stri_replace_all_regex(x, "[\\p{White_Space}\\x{001C}-\\x{001F}]+", " "))

canada_columns <- list(
  reports = c(pid = 1, report_no = 2, version = 3, received = 4, initial = 5, sex = 11, age = 14),
  report_drug = c(drug_id = 1, pid = 2, product_id = 3, drugname = 4, role = 5, route = 7),
  report_drug_indication = c(drug_id = 1, pid = 2, product_id = 3, term = 5),
  reactions = c(reaction_id = 1, pid = 2, term = 6),
  drug_product_ingredients = c(product_id = 2, drugname = 3, ingredient = 5),
  report_links = c(pid = 2, relation = 3, linked_no = 5)
)
canada_widths <- c(reports = 42, report_drug = 22, report_drug_indication = 6, reactions = 10, drug_product_ingredients = 5, report_links = 5)

read_batches <- function(con, columns, classes, keep = function(x) x) {
  parts <- list()
  repeat {
    rows <- tryCatch(
      read.table(
        con, header = FALSE, sep = "$", quote = "\"", comment.char = "",
        col.names = columns, colClasses = classes, fill = FALSE,
        nrows = 50000L, na.strings = NULL, check.names = FALSE
      ),
      error = function(e) {
        if (grepl("no lines available in input", conditionMessage(e), fixed = TRUE)) return(NULL)
        stop(e)
      }
    )
    if (is.null(rows) || !nrow(rows)) break
    short <- nrow(rows) < 50000L
    sel <- keep(as.data.table(rows))
    if (nrow(sel)) parts[[length(parts) + 1L]] <- sel
    rm(rows, sel)
    if (short) break
  }
  if (!length(parts)) {
    return(as.data.table(setNames(
      replicate(sum(classes != "NULL"), character(), simplify = FALSE),
      columns[classes != "NULL"]
    )))
  }
  rbindlist(parts, use.names = TRUE)
}

read_canada <- function(name, ids = NULL, keep_fn = NULL) {
  cols <- canada_columns[[name]]
  classes <- rep("NULL", canada_widths[[name]])
  classes[cols] <- "character"
  headers <- paste0("V", seq_along(classes))
  headers[cols] <- names(cols)
  con <- file(file.path(cv_dir, paste0(name, ".txt")), open = "rt", encoding = "UTF-8-BOM")
  on.exit(close(con))
  x <- read_batches(con, headers, classes, function(dt) {
    if (!is.null(ids)) {
      dt[, pid := clean_ws(pid)]
      dt <- dt[pid %chin% ids]
    }
    if (!is.null(keep_fn) && nrow(dt)) dt <- keep_fn(dt)
    dt
  })
  for (n in names(x)) set(x, j = n, value = clean_ws(x[[n]]))
  x
}

canada_date <- function(x) {
  Sys.setlocale("LC_TIME", "C")
  good <- grepl("^[0-9]{2}-[A-Za-z]{3}-[0-9]{2}$", x)
  out <- as.Date(rep(NA_character_, length(x)))
  if (any(good)) {
    y <- as.integer(substr(x[good], 8, 9))
    full <- paste0(substr(x[good], 1, 7), ifelse(y <= 26, 2000 + y, 1900 + y))
    out[good] <- as.Date(full, "%d-%b-%Y")
  }
  out
}

message("Reading Canada Vigilance reports...")
reports <- read_canada("reports")
reports[, `:=`(
  v = suppressWarnings(as.integer(version)),
  received_date = canada_date(received),
  initial_date = canada_date(initial),
  pid_number = as.numeric(pid)
)]
reports[is.na(v), v := 0L]
setorder(reports, pid, -v, -received_date, -pid_number)
reports <- reports[!duplicated(pid)]
stopifnot(!anyDuplicated(reports$pid))
raw_unique_pids <- nrow(reports)

message("Resolving declared DUPLICATE links...")
links <- read_canada("report_links", keep_fn = function(dt) dt[norm(relation) == "DUPLICATE"])
clean_number <- function(x) sub("^0+(?=[0-9])", "", x, perl = TRUE)
reports[, clean_no := clean_number(report_no)]
ambig <- duplicated(reports$clean_no) | duplicated(reports$clean_no, fromLast = TRUE)
number_map <- reports[!ambig, .(pid, clean_no)]
links[, clean_no := clean_number(linked_no)]
unresolved_links <- nrow(links[!grepl("^[0-9]+$", clean_no) | !pid %chin% reports$pid | !clean_no %chin% number_map$clean_no])
links <- merge(links[grepl("^[0-9]+$", clean_no)], number_map, by = "clean_no", suffixes = c("", "_linked"))
links <- links[pid %chin% reports$pid & pid != pid_linked]
linked_ids <- unique(c(links$pid, links$pid_linked))
if (length(linked_ids)) {
  parent <- seq_along(linked_ids)
  find_root <- function(i) {
    while (parent[i] != i) i <- parent[i]
    i
  }
  left <- match(links$pid, linked_ids)
  right <- match(links$pid_linked, linked_ids)
  for (i in seq_len(nrow(links))) {
    a <- find_root(left[i])
    b <- find_root(right[i])
    if (a != b) parent[b] <- a
  }
  groups_cc <- vapply(seq_along(linked_ids), find_root, integer(1))
  candidates <- merge(reports, data.table(pid = linked_ids, component = groups_cc), by = "pid")
  setorder(candidates, component, -received_date, -v, -pid_number)
  keep_pids <- candidates[!duplicated(component), pid]
  reports <- reports[!pid %chin% linked_ids | pid %chin% keep_pids]
}
dedup_reports <- nrow(reports)
message("Retained reports after duplicate resolution: ", dedup_reports)

message("Reading product ingredients and target drugs...")
ing <- read_canada("drug_product_ingredients")
ing[, ingredient_norm := norm(ingredient)]
prod_ing <- ing[, .(ingredients = paste(unique(ingredient_norm[nzchar(ingredient_norm)]), collapse = " | ")), by = product_id]

rules <- data.table(
  drug = c("acetazolamide", "topiramate"),
  ingredient = c("ACETAZOLAMIDE", "TOPIRAMATE"),
  brands = c("DIAMOX", "TOPAMAX|TROKENDI|QUDEXY")
)
target_pattern <- paste(c(rules$ingredient, rules$brands), collapse = "|")
target_pids_ing <- unique(prod_ing[grepl(target_pattern, ingredients), product_id])

drugs <- read_canada("report_drug", ids = reports$pid, keep_fn = function(dt) {
  dn <- norm(dt$drugname)
  pid_col <- clean_ws(dt$product_id)
  dt[grepl(target_pattern, dn) | (pid_col %chin% target_pids_ing)]
})
drugs <- merge(drugs, prod_ing, by = "product_id", all.x = TRUE)
drugs[is.na(ingredients), ingredients := ""]
drugs[, role_norm := norm(role)]

match_drug <- function(name, ingredient, target_name) {
  r <- rules[drug == target_name]
  joined <- paste(norm(name), norm(ingredient))
  grepl(r$ingredient, joined, fixed = TRUE) |
    grepl(paste0("(^|[^A-Z])(", r$brands, ")([^A-Z]|$)"), joined)
}

target_parts <- list()
for (dn in rules$drug) {
  sub_dt <- drugs[match_drug(drugname, ingredients, dn)]
  sub_dt[, drug := dn]
  target_parts[[dn]] <- sub_dt
}
targets <- unique(rbindlist(target_parts, use.names = TRUE))
suspect_targets <- targets[role_norm == "SUSPECT"]
selected_pids <- unique(suspect_targets$pid)
message("Suspect target reports (any indication): ", length(selected_pids))

message("Reading indications and reactions for selected reports...")
indi <- read_canada("report_drug_indication", ids = selected_pids)
linked <- merge(
  indi,
  unique(suspect_targets[, .(pid, drug_id, drug, role_norm)]),
  by = c("pid", "drug_id"),
  allow.cartesian = TRUE
)

iih_terms <- c("IDIOPATHIC INTRACRANIAL HYPERTENSION", "BENIGN INTRACRANIAL HYPERTENSION", "PSEUDOTUMOR CEREBRI")
classify <- function(x, broad = FALSE) {
  v <- norm(x)
  fcase(
    v %chin% c(iih_terms, if (broad) c("INTRACRANIAL PRESSURE INCREASED", "CSF PRESSURE INCREASED", "PAPILLOEDEMA")), "iih",
    grepl("GLAUCOMA", v) | v %chin% c("INTRAOCULAR PRESSURE INCREASED", "OCULAR HYPERTENSION"), "glaucoma",
    grepl("ALTITUDE|MOUNTAIN SICKNESS|HYPOBAR", v), "altitude",
    v %chin% c("PRODUCT USED FOR UNKNOWN INDICATION", "DRUG USE FOR UNKNOWN INDICATION"), "unknown",
    !nzchar(v), "missing",
    default = "other_known"
  )
}

cohort_parts <- list()
for (scope in c("narrow_IIH", "broad_IIH")) {
  for (dn in rules$drug) {
    ids <- unique(suspect_targets[drug == dn, pid])
    t_dt <- linked[drug == dn]
    t_dt[, category := classify(term, scope == "broad_IIH")]
    flags <- t_dt[, .(
      iih = any(category == "iih"),
      glaucoma = any(category == "glaucoma"),
      altitude = any(category == "altitude"),
      unknown = any(category == "unknown"),
      indication_terms = uniqueN(norm(term)[nzchar(norm(term))])
    ), by = pid]
    flags <- merge(data.table(pid = ids), flags, by = "pid", all.x = TRUE)
    for (col in c("iih", "glaucoma", "altitude", "unknown")) set(flags, which(is.na(flags[[col]])), col, FALSE)
    flags[is.na(indication_terms), indication_terms := 0L]
    flags[, cohort := fcase(
      iih + glaucoma + altitude > 1L, "mixed_focal",
      iih, "iih",
      glaucoma, "glaucoma",
      altitude, "altitude",
      indication_terms == 0L, "missing",
      unknown, "unknown",
      default = "other_known"
    )]
    flags[, `:=`(drug = dn, scope = scope)]
    cohort_parts[[paste(scope, dn)]] <- flags
  }
}
cohorts <- rbindlist(cohort_parts)

reac <- read_canada("reactions", ids = selected_pids)
reac[, normalized_pt := norm(term)]
map <- fread(file.path(root, "dictionaries/event_pt_mapping.csv"))
map[, normalized_pt := norm(pt)]
rx <- merge(unique(reac[, .(pid, normalized_pt)]), map[, .(normalized_pt, family, primary_composite, disease_marker)], by = "normalized_pt", all.x = TRUE)
rx[is.na(family), `:=`(family = "unmapped_pt", primary_composite = 0L, disease_marker = 0L)]

positive <- list(composite = unique(rx[primary_composite == 1L, pid]))
for (f in setdiff(unique(map$family), "disease_marker")) positive[[f]] <- unique(rx[family == f, pid])

compare <- function(a, b, pos, analysis, contrast, outcome) {
  stopifnot(!length(intersect(a, b)), !anyDuplicated(a), !anyDuplicated(b))
  na <- length(a); nb <- length(b)
  ka <- sum(a %chin% pos); kb <- sum(b %chin% pos)
  ans <- data.table(contrast, analysis, outcome, a_events = ka, a_reports = na, b_events = kb, b_reports = nb)
  if (!na || !nb) {
    return(ans[, `:=`(
      a_percent = if (na) 100 * ka / na else NA_real_,
      b_percent = if (nb) 100 * kb / nb else NA_real_,
      difference = NA_real_, difference_low = NA_real_, difference_high = NA_real_,
      odds_ratio = NA_real_, or_low = NA_real_, or_high = NA_real_,
      fisher_p = NA_real_, correction = NA_real_, status = "empty_comparator"
    )])
  }
  pa <- ka / na; pb <- kb / nb
  interval <- DescTools::BinomDiffCI(ka, na, kb, nb, method = "score")
  cell <- c(ka, na - ka, kb, nb - kb)
  cc <- if (any(cell == 0)) 0.5 else 0
  corr <- cell + cc
  odds <- DescTools::OddsRatio(matrix(corr, nrow = 2, byrow = TRUE), method = "wald", conf.level = 0.95)
  or <- unname(odds[1])
  both_zero <- ka == 0 && kb == 0
  ans[, `:=`(
    a_percent = 100 * pa,
    b_percent = 100 * pb,
    difference = 100 * (pa - pb),
    difference_low = 100 * unname(interval[, "lwr.ci"]),
      difference_high = 100 * unname(interval[, "upr.ci"]),
    odds_ratio = if (both_zero) NA_real_ else or,
    or_low = if (both_zero) NA_real_ else unname(odds[2]),
    or_high = if (both_zero) NA_real_ else unname(odds[3]),
    fisher_p = fisher.test(matrix(cell, nrow = 2, byrow = TRUE))$p.value,
    correction = cc,
    status = if (both_zero) "double_zero" else "exploratory_reporting_association"
  )]
  ans
}

sel_reports <- reports[pid %chin% selected_pids]
faers_window_pids <- sel_reports[!is.na(initial_date) & initial_date >= as.Date("2012-10-01") & initial_date <= as.Date("2026-06-30"), pid]

est_list <- list()
for (period_name in c("all_dates", "2012Q4_to_2026Q2")) {
  keep_p <- if (period_name == "all_dates") selected_pids else intersect(selected_pids, faers_window_pids)
  for (scope_name in c("narrow_IIH", "broad_IIH")) {
    acet_iih <- intersect(cohorts[scope == scope_name & drug == "acetazolamide" & cohort == "iih", pid], keep_p)
    topi_iih <- intersect(cohorts[scope == scope_name & drug == "topiramate" & cohort == "iih", pid], keep_p)
    ov <- intersect(acet_iih, topi_iih)
    acet_iih_ex <- setdiff(acet_iih, ov)
    topi_iih_ex <- setdiff(topi_iih, ov)
    acet_glauc <- intersect(cohorts[scope == scope_name & drug == "acetazolamide" & cohort == "glaucoma", pid], keep_p)

    outcomes_to_run <- if (period_name == "all_dates" && scope_name == "narrow_IIH") names(positive) else "composite"
    for (out_name in outcomes_to_run) {
      est_list[[paste(period_name, scope_name, "within", out_name)]] <- compare(
        acet_iih_ex, topi_iih_ex, positive[[out_name]],
        paste0(period_name, "_", scope_name), "primary_acet_vs_topi_IIH", out_name
      )
      est_list[[paste(period_name, scope_name, "glauc", out_name)]] <- compare(
        acet_iih, acet_glauc, positive[[out_name]],
        paste0(period_name, "_", scope_name), "secondary_acet_IIH_vs_glaucoma", out_name
      )
    }
  }
}
est <- rbindlist(est_list, fill = TRUE)

# Characteristics for main cohorts (all_dates, narrow_IIH)
acet_iih <- cohorts[scope == "narrow_IIH" & drug == "acetazolamide" & cohort == "iih", pid]
topi_iih <- cohorts[scope == "narrow_IIH" & drug == "topiramate" & cohort == "iih", pid]
ov <- intersect(acet_iih, topi_iih)
acet_iih_ex <- setdiff(acet_iih, ov)
topi_iih_ex <- setdiff(topi_iih, ov)
acet_glauc <- cohorts[scope == "narrow_IIH" & drug == "acetazolamide" & cohort == "glaucoma", pid]

sel_reports[, age_years := suppressWarnings(as.numeric(age))]
sel_reports[age_years < 0 | age_years > 120, age_years := NA_real_]
sel_reports[, sex_norm := norm(sex)]
sel_reports[, female := fifelse(sex_norm == "FEMALE", 1L, fifelse(sex_norm == "MALE", 0L, NA_integer_))]

members <- rbindlist(list(
  data.table(pid = acet_iih_ex, group = "acetazolamide_IIH"),
  data.table(pid = topi_iih_ex, group = "topiramate_IIH"),
  data.table(pid = acet_glauc, group = "acetazolamide_glaucoma")
))
main <- merge(members, sel_reports, by = "pid")
main[, composite := as.integer(pid %chin% positive$composite)]
chars <- main[, .(
  reports = .N,
  composite = sum(composite),
  age_recorded = sum(!is.na(age_years)),
  age_median = median(age_years, na.rm = TRUE),
  age_q1 = quantile(age_years, 0.25, na.rm = TRUE),
  age_q3 = quantile(age_years, 0.75, na.rm = TRUE),
  female = sum(female == 1L, na.rm = TRUE),
  sex_recorded = sum(!is.na(female)),
  min_initial_date = as.character(min(initial_date, na.rm = TRUE)),
  max_initial_date = as.character(max(initial_date, na.rm = TRUE))
), by = group]

fwrite(data.table(
  measure = c("raw_unique_report_ids", "retained_after_duplicate_links", "unresolved_duplicate_links", "suspect_target_reports", "dual_suspect_IIH_overlap"),
  value = c(raw_unique_pids, dedup_reports, unresolved_links, length(selected_pids), length(ov))
), file.path(out_dir, "01_extraction_summary.csv"))

fwrite(cohorts[, .(reports = .N), by = .(scope, drug, cohort)], file.path(out_dir, "01_cohort_inventory.csv"))
fwrite(est, file.path(out_dir, "02_reporting_comparisons.csv"))
fwrite(chars, file.path(out_dir, "03_characteristics.csv"))
message("Canada Vigilance analysis complete. Results in ", out_dir)
