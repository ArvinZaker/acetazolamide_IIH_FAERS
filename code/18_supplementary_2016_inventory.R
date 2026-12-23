#!/usr/bin/env Rscript
# Input: within_iih.rds and the event dictionary. Output: 2016 to 2026 sensitivity and the observed drug-name inventory.
suppressPackageStartupMessages(library(data.table))
out <- "results/supplementary"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- readRDS("data/report_level/within_iih.rds")
norm <- function(x) toupper(gsub("[[:space:]]+", " ", trimws(fifelse(is.na(x), "", x))))
map <- fread("dictionaries/event_pt_mapping.csv")
positive <- unique(d$reactions[norm(pt) %chin% norm(map[primary_composite == 1, pt]), primaryid])
ids <- function(drug_name, group) d$groups[drug == drug_name & scope == "PS" & cohort == group, primaryid]
acet <- ids("acetazolamide", "iih"); topi <- ids("topiramate", "iih"); glauc <- ids("acetazolamide", "glaucoma")
both <- intersect(acet, topi)
since_2016 <- d$reports[substr(source_quarter, 1, 4) >= "2016", primaryid]
rows <- list("Acetazolamide vs topiramate within IIH" = list(setdiff(acet, both), setdiff(topi, both)),
             "Acetazolamide for IIH vs glaucoma" = list(setdiff(acet, both), glauc))
estimates <- rbindlist(lapply(names(rows), function(contrast) {
  a <- intersect(rows[[contrast]][[1]], since_2016); b <- intersect(rows[[contrast]][[2]], since_2016)
  ka <- sum(a %chin% positive); kb <- sum(b %chin% positive)
  cells <- matrix(c(ka, length(a) - ka, kb, length(b) - kb), nrow = 2, byrow = TRUE)
  difference <- DescTools::BinomDiffCI(ka, length(a), kb, length(b), method = "score")
  odds <- DescTools::OddsRatio(cells + if (any(cells == 0)) 0.5 else 0, method = "wald", conf.level = 0.95)
  data.table(contrast, analysis = "2016 to 2026", a_events = ka, a_reports = length(a), b_events = kb, b_reports = length(b),
             difference = 100 * difference[, "est"], difference_low = 100 * difference[, "lwr.ci"],
             difference_high = 100 * difference[, "upr.ci"], odds_ratio = odds[[1]], or_low = odds[[2]],
             or_high = odds[[3]], fisher_p = fisher.test(cells)$p.value)
}))
fwrite(estimates, file.path(out, "sensitivity_2016_onward.csv"))

targets <- copy(d$targets)
targets[, `:=`(reported_name = norm(drugname),
               active_ingredient = fifelse(nzchar(norm(prod_ai)), norm(prod_ai), "Not recorded"),
               in_study_cohort = (drug == "acetazolamide" & role == "PS" & primaryid %chin% c(setdiff(acet, both), glauc)) |
                                 (drug == "topiramate" & role == "PS" & primaryid %chin% setdiff(topi, both)))]
inventory <- targets[, .(roles_observed = paste(sort(unique(role)), collapse = ", "), matched_rows = .N,
                         matched_reports = uniqueN(primaryid), ps_reports = uniqueN(primaryid[role == "PS"]),
                         study_cohort_ps_reports = uniqueN(primaryid[in_study_cohort])),
                     by = .(drug, reported_name, active_ingredient)]
setorder(inventory, drug, -matched_reports, reported_name, active_ingredient)
fwrite(inventory, file.path(out, "observed_drug_inventory.csv"))
