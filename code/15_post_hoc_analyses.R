#!/usr/bin/env Rscript
# Post hoc analyses: single-drug and co-listed reports, off-label-only reports,
# topiramate label composite and acute myopia or angle closure.
# Input: data/report_level/within_iih.rds (13_extract_within_iih.R). Run from the repository root.
suppressPackageStartupMessages(library(data.table))
root <- "."
out <- file.path(root, "results/post_hoc")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- readRDS(file.path(root, "data/report_level/within_iih.rds"))
norm <- function(x) toupper(gsub("[[:space:]]+", " ", trimws(fifelse(is.na(x), "", x))))

# Cohorts, as in code/14_within_iih_analyses.R
ids <- function(drug_name, group = "iih") d$groups[drug == drug_name & scope == "PS" & cohort == group, primaryid]
acet <- ids("acetazolamide"); topi <- ids("topiramate"); glauc <- ids("acetazolamide", "glaucoma")
both <- intersect(acet, topi); acet <- setdiff(acet, both); topi <- setdiff(topi, both)
listed <- function(drug_name) {
  rule <- d$rules[drug == drug_name]
  j <- paste(norm(d$products$drugname), norm(d$products$prod_ai))
  unique(d$products$primaryid[grepl(rule$ingredient, j, fixed = TRUE) |
                                grepl(paste0("(^|[^A-Z])(", rule$brands, ")([^A-Z]|$)"), j)])
}
has_topi <- listed("topiramate"); has_acet <- listed("acetazolamide")
four <- list(acet_only = setdiff(acet, has_topi), acet_with_topi = intersect(acet, has_topi),
             topi_only = setdiff(topi, has_acet), topi_with_acet = intersect(topi, has_acet))

rx <- unique(d$reactions[, .(primaryid, pt = norm(pt))])
map <- fread(file.path(root, "dictionaries/event_pt_mapping.csv"))
map[, pt := norm(pt)]
with_terms <- function(terms) unique(rx[pt %chin% terms, primaryid])
family_labels <- c(common_tolerability = "Common adverse effects excluding cognitive terms",
  neurologic_cognitive = "Neurologic or cognitive events", metabolic_electrolyte = "Metabolic or electrolyte events",
  renal = "Renal events", hepatic = "Hepatic events", hematologic_hypersensitivity = "Hematologic or hypersensitivity events",
  ocular = "Ocular events", pregnancy_related = "Pregnancy-related events", product_use_issue = "Product-use events")
acet_terms <- map[primary_composite == 1, pt]
outcomes <- c(list("Primary composite" = with_terms(acet_terms)),
              setNames(lapply(names(family_labels), function(f) with_terms(map[family == f, pt])), family_labels))

# Same statistics as the main analysis
compare <- function(a, b, pos) {
  stopifnot(!length(intersect(a, b)))
  na <- length(a); nb <- length(b); ka <- sum(a %chin% pos); kb <- sum(b %chin% pos)
  pa <- ka / na; pb <- kb / nb; interval <- DescTools::BinomDiffCI(ka, na, kb, nb, method = "score")
  cell <- c(ka, na - ka, kb, nb - kb)
  cc <- cell + if (any(cell == 0)) .5 else 0
  odds <- DescTools::OddsRatio(matrix(cc, nrow = 2, byrow = TRUE), method = "wald", conf.level = 0.95)
  or <- unname(odds[1]); none <- ka == 0 && kb == 0
  data.table(a_events = ka, a_reports = na, b_events = kb, b_reports = nb,
    a_percent = 100 * pa, b_percent = 100 * pb, difference = 100 * (pa - pb),
    difference_low = 100 * unname(interval[, "lwr.ci"]),
      difference_high = 100 * unname(interval[, "upr.ci"]),
    odds_ratio = if (none) NA_real_ else or,
    or_low = if (none) NA_real_ else unname(odds[2]),
    or_high = if (none) NA_real_ else unname(odds[3]),
    fisher_p = fisher.test(matrix(cell, 2, byrow = TRUE))$p.value,
    zero_cell_correction = if (any(cell == 0) && !none) 0.5 else 0,
    interpretation = if (min(ka, kb) < 20) "Descriptive (fewer than 20 events in a group)" else "Exploratory")
}
run <- function(contrast, analysis, a, b, pos_list)
  rbindlist(lapply(names(pos_list), function(o) cbind(data.table(contrast, analysis, outcome = o), compare(a, b, pos_list[[o]]))))
w <- "Acetazolamide vs topiramate within IIH"; g <- "Acetazolamide for IIH vs glaucoma"

# Reproduce the published counts before anything else
stopifnot(length(acet) == 278, length(topi) == 88, length(glauc) == 263,
          sum(acet %chin% outcomes[[1]]) == 31, sum(topi %chin% outcomes[[1]]) == 5,
          sum(glauc %chin% outcomes[[1]]) == 51)

# S12: four exposure groups and the single-drug comparison
groups_long <- rbindlist(lapply(names(four), function(n) rbindlist(lapply(names(outcomes), function(o) {
  k <- sum(four[[n]] %chin% outcomes[[o]]); N <- length(four[[n]])
  data.table(group = n, outcome = o, events = k, reports = N, percent = 100 * k / N)
}))))
single <- run(w, "Each drug without the other listed", four$acet_only, four$topi_only, outcomes)

# S13: exclude reports whose only reaction term is Off label use
ol_only <- rx[, .(only = .N == 1 && pt[1] == "OFF LABEL USE"), by = primaryid][only == TRUE, primaryid]
ol_counts <- data.table(cohort = c("acetazolamide IIH", "topiramate IIH", "acetazolamide glaucoma"),
  reports = c(length(acet), length(topi), length(glauc)),
  off_label_only = c(sum(acet %chin% ol_only), sum(topi %chin% ol_only), sum(glauc %chin% ol_only)))
a2 <- setdiff(acet, ol_only); t2 <- setdiff(topi, ol_only); g2 <- setdiff(glauc, ol_only)
offlabel <- rbind(run(w, "Excluding off-label-use-only reports", a2, t2, outcomes),
                  run(g, "Excluding off-label-use-only reports", a2, g2, outcomes))

# S14: topiramate-informed composite
# Source: TOPAMAX prescribing information, revised 3/2026: most common adverse reactions (Highlights,
# epilepsy and migraine), cognitive/neuropsychiatric reactions (5.6) and kidney stones (5.15).
# Exact Preferred Terms matching each label item in the data. "Disturbance in attention" has no
# IIH report and is kept from the label wording; speech, nervousness, psychomotor slowing and
# upper respiratory infection have no matching term in these reports.
label_map <- rbindlist(list(
  data.table(label_item = "Paresthesia", pt = c("PARAESTHESIA", "PARAESTHESIA ORAL")),
  data.table(label_item = "Anorexia", pt = "DECREASED APPETITE"),
  data.table(label_item = "Weight loss", pt = c("WEIGHT DECREASED", "ABNORMAL LOSS OF WEIGHT")),
  data.table(label_item = "Fatigue", pt = "FATIGUE"),
  data.table(label_item = "Dizziness", pt = "DIZZINESS"),
  data.table(label_item = "Somnolence", pt = "SOMNOLENCE"),
  data.table(label_item = "Abnormal vision", pt = c("VISION BLURRED", "VISUAL IMPAIRMENT")),
  data.table(label_item = "Fever", pt = "PYREXIA"),
  data.table(label_item = "Difficulty with memory", pt = c("MEMORY IMPAIRMENT", "AMNESIA")),
  data.table(label_item = "Taste perversion", pt = c("DYSGEUSIA", "TASTE DISORDER")),
  data.table(label_item = "Diarrhea", pt = "DIARRHOEA"),
  data.table(label_item = "Hypoesthesia", pt = c("HYPOAESTHESIA", "HYPOAESTHESIA ORAL")),
  data.table(label_item = "Nausea", pt = "NAUSEA"),
  data.table(label_item = "Abdominal pain", pt = c("ABDOMINAL PAIN", "ABDOMINAL PAIN UPPER", "ABDOMINAL PAIN LOWER")),
  data.table(label_item = "Cognitive dysfunction (5.6)", pt = c("COGNITIVE DISORDER", "CONFUSIONAL STATE", "DISTURBANCE IN ATTENTION", "BRAIN FOG", "THINKING ABNORMAL")),
  data.table(label_item = "Depression or mood (5.6)", pt = c("DEPRESSION", "MOOD ALTERED", "MOOD SWINGS")),
  data.table(label_item = "Kidney stones (5.15)", pt = "NEPHROLITHIASIS")))
suicidal_terms <- c("SUICIDAL IDEATION", "SUICIDE ATTEMPT", "INTENTIONAL SELF-INJURY")
topi_terms <- label_map$pt
composites <- list("Topiramate-informed composite" = with_terms(topi_terms),
                   "Combined composite (acetazolamide or topiramate terms)" = with_terms(union(acet_terms, topi_terms)),
                   "Topiramate-informed composite plus suicidal behaviour terms (5.5)" = with_terms(c(topi_terms, suicidal_terms)))
composite_res <- rbind(run(w, "All reports", acet, topi, composites),
                       run(w, "Each drug without the other listed", four$acet_only, four$topi_only, composites))
term_list <- rbind(label_map, data.table(label_item = "Suicidal behaviour (5.5), sensitivity only", pt = suicidal_terms))
term_counts <- term_list[, {
  p <- with_terms(pt)
  list(acet_all = sum(acet %chin% p), topi_all = sum(topi %chin% p),
       acet_only = sum(four$acet_only %chin% p), topi_only = sum(four$topi_only %chin% p))
}, by = .(label_item, pt)]

# S15: acute myopia and angle closure (label 5.1)
eye_terms <- c("ANGLE CLOSURE GLAUCOMA", "ACUTE MYOPIA", "CHOROIDAL EFFUSION")
related_eye <- c("MACULAR DETACHMENT", "RETINAL DETACHMENT", "SEROUS RETINAL DETACHMENT", "VISUAL FIELD DEFECT")
eye_counts <- rbindlist(lapply(c(eye_terms, "ANY ACUTE MYOPIA OR ANGLE CLOSURE TERM", related_eye), function(t) {
  p <- with_terms(if (grepl("^ANY", t)) eye_terms else t)
  cbind(data.table(term = t), as.data.table(lapply(four, function(x) sum(x %chin% p))))
}))
eye_ids <- intersect(with_terms(eye_terms), c(acet, topi))
er <- d$reports[primaryid %chin% eye_ids]
ep <- d$products[primaryid %chin% eye_ids]
other_drugs <- ep[!primaryid %chin% eye_ids[0] & !grepl("ACETAZOLAMIDE|DIAMOX", norm(paste(drugname, prod_ai))), unique(norm(drugname))]
summ <- function(x) paste(names(table(x)), as.integer(table(x)), sep = ": ", collapse = "; ")
country <- fifelse(nzchar(er$occr_country), er$occr_country, er$reporter_country)
eye_summary <- data.table(item = c("Reports with any of the three terms", "Study drug", "Reports listing topiramate in any role",
    "Other drugs listed", "Reports with a literature reference", "References citing Pathak-Ray and Chandran, Am J Ther (acetazolamide-associated bilateral angle closure)",
    "Year FDA received the latest version", "Recorded event date", "Recorded age (years)", "Recorded sex", "Country", "Distinct reporting manufacturers"),
  value = c(length(eye_ids), summ(fifelse(eye_ids %chin% acet, "Acetazolamide primary suspect", "Topiramate primary suspect")),
    sum(eye_ids %chin% has_topi), if (length(other_drugs)) paste(other_drugs, collapse = "; ") else "None",
    sum(nzchar(trimws(er$lit_ref))), sum(grepl("PATHAK", norm(er$lit_ref))), summ(substr(er$fda_dt, 1, 4)),
    sprintf("Recorded in %d of %d", sum(nzchar(er$event_dt)), nrow(er)), summ(er$age),
    summ(fifelse(nzchar(er$sex), er$sex, er$gndr_cod)), summ(country), uniqueN(er$mfr_sndr)))

# Related topiramate-IIH eye reports: one publication title repeated (context for the notes)
det <- intersect(with_terms(related_eye[1:3]), topi)
det_r <- d$reports[primaryid %chin% det]
det_note <- sprintf("%d topiramate-IIH reports have a macular or retinal detachment term; %d list acetazolamide; recorded age %s; country %s; %d cite the title 'Macular neurosensory retinal detachment associated with topiramate use'.",
  length(det), sum(det %chin% has_acet), summ(det_r$age), summ(det_r$occr_country),
  sum(grepl("MACULAR NEUROSENSORY", norm(det_r$lit_ref))))

fwrite(groups_long, file.path(out, "S12_four_groups.csv"))
fwrite(single, file.path(out, "S12_single_drug_comparison.csv"))
fwrite(offlabel, file.path(out, "S13_off_label_only_excluded.csv"))
fwrite(ol_counts, file.path(out, "S13_off_label_only_counts.csv"))
fwrite(composite_res, file.path(out, "S14_topiramate_composites.csv"))
fwrite(term_counts, file.path(out, "S14_term_counts.csv"))
fwrite(eye_counts, file.path(out, "S15_eye_term_counts.csv"))
fwrite(eye_summary, file.path(out, "S15_eye_report_summary.csv"))
message("Post hoc analyses complete: ", out)
