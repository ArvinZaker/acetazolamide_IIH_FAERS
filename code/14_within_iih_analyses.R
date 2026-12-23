#!/usr/bin/env Rscript
# Primary within-IIH and secondary IIH-versus-glaucoma analyses. No raw edits or imputation.
suppressPackageStartupMessages({library(data.table); library(logistf)})
setDTthreads(1L)
root <- "."
out <- file.path(root, "results/within_iih")
review <- file.path(root, "results/review/within_iih")
dir.create(review, recursive = TRUE, showWarnings = FALSE)
d <- readRDS(file.path(root, "data/report_level/within_iih.rds"))
norm <- function(x) toupper(gsub("[[:space:]]+", " ", trimws(fifelse(is.na(x), "", x))))
constant_notes <- character()
save_table <- function(x, name) {
  x <- as.data.table(x)
  keep <- vapply(x, function(v) {
    if (is.character(v)) v <- v[!is.na(v) & nzchar(trimws(v))] else v <- v[!is.na(v)]
    uniqueN(v) > 1L
  }, logical(1))
  for (col in names(x)[!keep]) {
    vals <- unique(as.character(x[[col]][!is.na(x[[col]]) & nzchar(trimws(as.character(x[[col]])))]))
    constant_notes <<- c(constant_notes, paste(name, col, if (length(vals)) paste(vals, collapse = " | ") else "empty", sep = ": "))
  }
  fwrite(x[, names(x)[keep], with = FALSE], file.path(out, paste0(name, ".csv")))
}
r <- copy(d$reports)
r[, `:=`(sex_value = fifelse(nzchar(norm(sex)), norm(sex), norm(gndr_cod)),
          country_value = fifelse(nzchar(norm(reporter_country)), norm(reporter_country), norm(occr_country)),
          age_value = suppressWarnings(as.numeric(age)), age_unit = norm(age_cod),
          literature = nzchar(trimws(lit_ref)))]
r[, age_years := fcase(age_unit %chin% c("YR", "YEAR", "YEARS"), age_value,
                       age_unit %chin% c("MON", "MONTH", "MONTHS"), age_value / 12,
                       age_unit %chin% c("WK", "WEEK", "WEEKS"), age_value / 52.1429,
                       age_unit %chin% c("DY", "DAY", "DAYS"), age_value / 365.25,
                       age_unit %chin% c("DEC", "DECADE", "DECADES"), age_value * 10, default = NA_real_)]
r[age_years < 0 | age_years > 120, age_years := NA_real_]
r[, `:=`(age_decade = age_years / 10, female = fifelse(sex_value == "F", 1L, fifelse(sex_value == "M", 0L, NA_integer_)))]
map <- fread(file.path(root, "dictionaries/event_pt_mapping.csv"))
map[, normalized_pt := norm(pt)]
rx <- unique(copy(d$reactions)[, normalized_pt := norm(pt)], by = c("primaryid", "normalized_pt"))
rx <- merge(rx, map[, .(normalized_pt, family, primary_composite, disease_marker)], by = "normalized_pt", all.x = TRUE)
rx[is.na(family), `:=`(family = "unmapped_pt", primary_composite = 0L, disease_marker = 0L)]
positive <- list(composite = unique(rx[primary_composite == 1L, primaryid]))
for (f in setdiff(unique(map$family), "disease_marker")) positive[[f]] <- unique(rx[family == f, primaryid])
pn_terms <- fread(file.path(root, "dictionaries/pregnancy_neonatal_exclusion.csv"), sep = ",")
pn <- union(rx[normalized_pt %chin% norm(pn_terms$pt), primaryid], r[!is.na(age_years) & age_years < 28/365.25, primaryid])
pg <- copy(d$groups)
ids <- function(drug_name, scope_name = "PS", group_name = "iih") pg[drug == drug_name & scope == scope_name & cohort == group_name, primaryid]
acet <- ids("acetazolamide"); topi <- ids("topiramate"); glauc <- ids("acetazolamide", group_name = "glaucoma")
overlap <- intersect(acet, topi)
acet <- setdiff(acet, overlap); topi <- setdiff(topi, overlap)
stopifnot(length(acet) == 278L, length(topi) == 88L, length(glauc) == 263L, !length(overlap),
          sum(acet %chin% positive$composite) == 31L, sum(topi %chin% positive$composite) == 5L)

compare <- function(a, b, pos, analysis, contrast, outcome) {
  stopifnot(!length(intersect(a, b)), !anyDuplicated(a), !anyDuplicated(b))
  na <- length(a); nb <- length(b); ka <- sum(a %chin% pos); kb <- sum(b %chin% pos)
  ans <- data.table(contrast, analysis, outcome, a_events = ka, a_reports = na, b_events = kb, b_reports = nb)
  if (!na || !nb) return(ans[, status := "empty_comparator"])
  pa <- ka/na; pb <- kb/nb; interval <- DescTools::BinomDiffCI(ka, na, kb, nb, method = "score")
  cell <- c(ka, na-ka, kb, nb-kb)
  cc <- if (any(cell == 0)) .5 else 0
  corrected <- cell + cc
  odds <- DescTools::OddsRatio(matrix(corrected, nrow = 2, byrow = TRUE), method = "wald", conf.level = 0.95)
  or <- unname(odds[1])
  both_zero <- ka == 0 && kb == 0
  ans[, `:=`(a_percent = 100*pa, b_percent = 100*pb, difference = 100*(pa-pb),
              difference_low = 100 * unname(interval[, "lwr.ci"]),
      difference_high = 100 * unname(interval[, "upr.ci"]),
              odds_ratio = if (both_zero) NA_real_ else or,
              or_low = if (both_zero) NA_real_ else unname(odds[2]),
              or_high = if (both_zero) NA_real_ else unname(odds[3]),
              fisher_p = fisher.test(matrix(cell, nrow = 2, byrow = TRUE))$p.value,
              correction = cc, status = if (both_zero) "double_zero" else "exploratory_reporting_association")]
  ans
}
product <- copy(d$products)
product[, `:=`(role = norm(role_cod), product_name = norm(fifelse(nzchar(prod_ai), prod_ai, drugname)))]
is_target <- function(name, ingredient, drug_name) {
  rule <- d$rules[drug == drug_name]; j <- paste(norm(name), norm(ingredient))
  grepl(rule$ingredient, j, fixed = TRUE) | grepl(paste0("(^|[^A-Z])(", rule$brands, ")([^A-Z]|$)"), j)
}
has_topi <- unique(product[is_target(drugname, prod_ai, "topiramate"), primaryid])
has_acet <- unique(product[is_target(drugname, prod_ai, "acetazolamide"), primaryid])
sole_acet <- setdiff(r$primaryid, product[role %chin% c("PS", "SS") & !is_target(drugname, prod_ai, "acetazolamide"), primaryid])
sole_topi <- setdiff(r$primaryid, product[role %chin% c("PS", "SS") & !is_target(drugname, prod_ai, "topiramate"), primaryid])
sets <- list(all_reports = list(a = acet, b = topi),
  exclude_other_drug_any_role = list(a = setdiff(acet, has_topi), b = setdiff(topi, has_acet)),
  exclude_pregnancy_neonatal = list(a = setdiff(acet, pn), b = setdiff(topi, pn)),
  adults_recorded_age = list(a = intersect(acet, r[age_years >= 18 & !is.na(age_years), primaryid]), b = intersect(topi, r[age_years >= 18 & !is.na(age_years), primaryid])),
  age_30_60 = list(a = intersect(acet, r[between(age_years, 30, 60), primaryid]), b = intersect(topi, r[between(age_years, 30, 60), primaryid])),
  exclude_literature = list(a = intersect(acet, r[literature == FALSE, primaryid]), b = intersect(topi, r[literature == FALSE, primaryid])),
  literature_only = list(a = intersect(acet, r[literature == TRUE, primaryid]), b = intersect(topi, r[literature == TRUE, primaryid])),
  health_professional = list(a = intersect(acet, r[occp_cod %chin% c("MD", "HP", "PH", "RN", "OT"), primaryid]), b = intersect(topi, r[occp_cod %chin% c("MD", "HP", "PH", "RN", "OT"), primaryid])),
  US_only = list(a = intersect(acet, r[country_value %chin% c("US", "USA"), primaryid]), b = intersect(topi, r[country_value %chin% c("US", "USA"), primaryid])),
  sole_suspect = list(a = intersect(acet, sole_acet), b = intersect(topi, sole_topi)),
  female_only = list(a = intersect(acet, r[sex_value == "F", primaryid]), b = intersect(topi, r[sex_value == "F", primaryid])))
for (scope_name in c("PS_SS", "broad_IIH")) {
  a <- ids("acetazolamide", scope_name); b <- ids("topiramate", scope_name); both <- intersect(a,b)
  sets[[scope_name]] <- list(a = setdiff(a,both), b = setdiff(b,both))
}
single_a <- d$linked[drug == "acetazolamide" & role == "PS", .(terms = uniqueN(norm(indi_pt))), by = primaryid][terms == 1, primaryid]
single_b <- d$linked[drug == "topiramate" & role == "PS", .(terms = uniqueN(norm(indi_pt))), by = primaryid][terms == 1, primaryid]
sets$one_linked_indication <- list(a = intersect(acet, single_a), b = intersect(topi, single_b))
for (period in c("2012_2019", "2020_2026")) {
  selected <- r[if (period == "2012_2019") substr(source_quarter,1,4) <= "2019" else substr(source_quarter,1,4) >= "2020",primaryid]
  sets[[period]] <- list(a=intersect(acet,selected),b=intersect(topi,selected))
}

# Same exact-fingerprint rules as the submitted duplicate sensitivity.
signature <- function(x) paste(sort(unique(norm(x[nzchar(norm(x))]))), collapse = " | ")
audit <- merge(r[primaryid %chin% c(acet, topi)], product[, .(drug_signature = signature(product_name)), by = primaryid], by = "primaryid")
audit <- merge(audit, rx[, .(event_signature = signature(normalized_pt), event_terms = uniqueN(normalized_pt)), by = primaryid], by = "primaryid")
audit[, complete_event_date := grepl("^[0-9]{8}$", event_dt) & !is.na(as.Date(event_dt, "%Y%m%d"))]
eligible <- audit[!is.na(age_years) & sex_value %chin% c("M", "F") & nzchar(country_value) & nzchar(drug_signature)]
dup_summary <- list()
for (rule in c("event_date", "identical_event_terms")) {
  x <- if (rule == "event_date") copy(eligible[complete_event_date == TRUE]) else copy(eligible[event_terms >= 2])
  if (rule == "event_date") x[, fingerprint := paste(age_years, sex_value, country_value, event_dt, drug_signature, sep = " || ")]
  else x[, fingerprint := paste(age_years, sex_value, country_value, drug_signature, event_signature, sep = " || ")]
  cluster <- x[, .(reports = .N, cases = uniqueN(caseid)), by = fingerprint][reports > 1 & cases > 1]
  flagged <- x[fingerprint %chin% cluster$fingerprint]
  setorder(flagged, fingerprint, fda_dt, primaryid)
  excluded <- flagged[, .SD[-1L], by = fingerprint]$primaryid
  saveRDS(flagged, file.path(review, paste0("duplicate_", rule, ".rds")))
  sets[[paste0("duplicate_", rule)]] <- list(a = setdiff(acet, excluded), b = setdiff(topi, excluded))
  dup_summary[[rule]] <- data.table(rule, eligible = nrow(x), clusters = nrow(cluster), flagged = nrow(flagged),
                                   excluded = length(excluded), acet_excluded = sum(acet %chin% excluded), topi_excluded = sum(topi %chin% excluded))
}
save_table(rbindlist(dup_summary), "07_duplicate_summary")
est <- list()
for (set_name in names(sets)) for (outcome in names(positive)) {
  z <- sets[[set_name]]
  est[[paste(set_name, outcome)]] <- compare(z$a, z$b, positive[[outcome]], set_name, "primary_acet_vs_topi_IIH", outcome)
}
for (outcome in names(positive)) est[[paste("glaucoma",outcome)]] <- compare(acet, glauc, positive[[outcome]], "all_reports", "secondary_acet_IIH_vs_glaucoma", outcome)
for (outcome in names(positive)) est[[paste("glaucoma_pn",outcome)]] <- compare(setdiff(acet,pn), setdiff(glauc,pn), positive[[outcome]], "exclude_pregnancy_neonatal", "secondary_acet_IIH_vs_glaucoma", outcome)
for (drug_name in setdiff(d$rules$drug, c("acetazolamide", "topiramate"))) {
  b <- ids(drug_name); both <- intersect(acet,b)
  est[[drug_name]] <- compare(setdiff(acet,both), setdiff(b,both), positive$composite, "all_reports", paste0("exploratory_acet_vs_",drug_name,"_IIH"), "composite")
}
est <- rbindlist(est, fill = TRUE)
no_tinnitus <- unique(rx[primary_composite==1L & normalized_pt!="TINNITUS",primaryid])
est <- rbind(est,compare(acet,topi,no_tinnitus,"exclude_tinnitus_from_composite","primary_acet_vs_topi_IIH","composite"),fill=TRUE)
est[outcome != "composite", holm_p := p.adjust(fisher_p, "holm"), by = .(contrast, analysis)]
save_table(est, "02_reporting_comparisons")

members <- rbindlist(list(data.table(primaryid = acet, group = "acetazolamide_IIH"), data.table(primaryid = topi, group = "topiramate_IIH"), data.table(primaryid = glauc, group = "acetazolamide_glaucoma")))
main <- merge(members, r, by = "primaryid")
main[, `:=`(composite = as.integer(primaryid %chin% positive$composite), metabolic = as.integer(primaryid %chin% positive$metabolic_electrolyte), pregnancy_neonatal = primaryid %chin% pn,
             complete_case = !is.na(age_years) & !is.na(female))]
pc <- product[, .(products = uniqueN(drug_seq)), by = primaryid]
main <- merge(main, pc, by = "primaryid")
chars <- main[, .(reports = .N, composite = sum(composite), age_recorded = sum(!is.na(age_years)), age_median = median(age_years,na.rm=TRUE),
                  age_q1 = quantile(age_years,.25,na.rm=TRUE), age_q3 = quantile(age_years,.75,na.rm=TRUE),
                  female = sum(sex_value=="F"), sex_recorded = sum(sex_value %chin% c("F","M")), US = sum(country_value %chin% c("US","USA")),
                  literature = sum(literature), products_median = as.numeric(median(products)), pregnancy_neonatal = sum(pregnancy_neonatal)), by = group]
save_table(chars,"03_characteristics")
sources <- main[, .(reports=.N,composite=sum(composite),percent=100*mean(composite),metabolic=sum(metabolic)),by=.(group,literature)]
save_table(sources,"04_report_source")
save_table(main[,.(reports=.N,events=sum(composite),percent=100*mean(composite)),by=.(group,complete_case)],"04_missingness")
save_table(main[,.(reports=.N,events=sum(composite)),by=.(group,occp_cod)],"04_reporter")
save_table(main[,.(reports=.N,events=sum(composite)),by=.(group,source_quarter)],"04_quarterly")
for (ref_group in unique(main$group)) {
  refs <- main[group==ref_group & literature,.(reports=.N,events=sum(composite)),by=lit_ref][order(-reports)]
  saveRDS(refs,file.path(review,paste0("literature_strings_",ref_group,".rds")))
}
save_table(rbindlist(lapply(unique(main$group),function(g){x<-main[group==g & literature]; k<-x[, .N,by=lit_ref];data.table(group=g,reports=nrow(x),exact_reference_strings=nrow(k),largest_reference_group=if(nrow(k))max(k$N) else 0L,reports_with_repeated_reference=sum(k[N>1,N]))})),"04_literature_concentration")

# Dose distributions retain distinct recorded values and disclose conflicting reports.
dose <- merge(members, d$targets[role == "PS"], by = "primaryid", allow.cartesian = TRUE)
dose <- dose[(group %chin% c("acetazolamide_IIH","acetazolamide_glaucoma") & drug == "acetazolamide") | (group=="topiramate_IIH" & drug=="topiramate")]
dose[, `:=`(amount = suppressWarnings(as.numeric(dose_amt)), unit = norm(dose_unit), frequency = norm(dose_freq))]
dose[!is.finite(amount) | amount<=0,amount:=NA_real_]
dose[, mg := fcase(unit == "MG", amount, unit %chin% c("G","GM"), amount*1000, unit %chin% c("MCG","UG"), amount/1000, default=NA_real_)]
freq_map <- c(QD=1,DAILY=1,BID=2,Q12H=2,TID=3,Q8H=3,QID=4,Q6H=4,QOD=.5)
dose[, daily_mg := mg * unname(freq_map[frequency])]
dose_summary <- list()
for(g in unique(members$group)) {
  v <- dose[group==g]; total <- members[group==g,.N]
  dose_summary[[paste(g,"complete")]] <- data.table(group=g,measure=c("amount_and_unit","frequency","route","daily_dose"),
    reports=c(uniqueN(v[!is.na(amount) & nzchar(unit),primaryid]),uniqueN(v[nzchar(frequency),primaryid]),uniqueN(v[nzchar(trimws(route)),primaryid]),uniqueN(v[!is.na(daily_mg),primaryid])),total_reports=total)
}
save_table(rbindlist(dose_summary),"05_dose_completeness")
dose_dist <- list()
for(measure_name in c("mg","daily_mg")) {
  v <- unique(dose[!is.na(get(measure_name)),.(group,primaryid,drug_seq,value=get(measure_name))])
  v[,conflict:=uniqueN(value)>1L,by=.(primaryid,drug_seq)]
  dose_dist[[measure_name]] <- v[,.(recorded_values=.N,reports=uniqueN(primaryid),conflicting_reports=uniqueN(primaryid[conflict]),
    median=median(value),q1=quantile(value,.25),q3=quantile(value,.75),min=min(value),max=max(value)),by=group][,measure:=measure_name]
  saveRDS(v[conflict == TRUE],file.path(review,paste0("dose_conflicts_",measure_name,".rds")))
}
save_table(rbindlist(dose_dist),"05_dose_distributions")

# Firth adjustment uses maintained defaults and stores both model and profile diagnostics.
fits <- list(); fit_rows <- list(); diagnostic_rows <- list()
fit_model <- function(x, formula, name, contrast, method="firth") {
  vars <- all.vars(formula); x <- x[complete.cases(x[,..vars])]
  mat <- model.matrix(formula,x)
  if (!nrow(x) || qr(mat)$rank < ncol(mat) || uniqueN(x$composite)<2L) {
    return(data.table(contrast,analysis=name,method,reports=nrow(x),events=sum(x$composite),term="exposed",status="not_estimable_rank_or_outcome"))
  }
  warns <- character()
  fit <- withCallingHandlers(if(method=="firth") logistf(formula,data=x) else glm(formula,data=x,family=binomial()),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")})
  fits[[paste(contrast,name)]] <<- fit
  if(method=="firth") {
    ctrl<-fit$control; pl<-logistpl.control()
    model_ok<-fit$iter[["full"]]<ctrl$maxit && all(fit$conv<=c(ctrl$lconv,ctrl$gconv,ctrl$xconv))
    terms<-names(fit$coefficients)
    ans<-data.table(contrast,analysis=name,method,reports=nrow(x),events=sum(x$composite),term=terms,
      odds_ratio=exp(fit$coefficients),ci_low=exp(fit$ci.lower),ci_high=exp(fit$ci.upper),p=fit$prob,
      status=if(model_ok)"model_converged" else "model_not_converged")
    dg<-data.table(contrast,analysis=name,term=terms,model_converged=model_ok,model_iterations=fit$iter[["full"]],
      model_ll_change=fit$conv[[1]],model_max_score=fit$conv[[2]],model_beta_change=fit$conv[[3]],
      profile_iterations_lower=fit$pl.iter[,"Lower"],profile_iterations_upper=fit$pl.iter[,"Upper"],
      profile_ll_lower=fit$pl.conv[,"lower, loglik"],profile_beta_lower=fit$pl.conv[,"lower, beta"],
      profile_ll_upper=fit$pl.conv[,"upper, loglik"],profile_beta_upper=fit$pl.conv[,"upper, beta"])
    dg[,profile_converged:=profile_iterations_lower<pl$maxit & profile_iterations_upper<pl$maxit & profile_ll_lower<=pl$lconv & profile_ll_upper<=pl$lconv & profile_beta_lower<=pl$xconv & profile_beta_upper<=pl$xconv]
    ans[!dg$profile_converged,status:="profile_not_converged"]
    diagnostic_rows[[paste(contrast,name)]] <<- dg
  } else {
    co<-summary(fit)$coefficients
    ans<-data.table(contrast,analysis=name,method,reports=nrow(x),events=sum(x$composite),term=rownames(co),odds_ratio=exp(co[,1]),ci_low=exp(co[,1]-qnorm(.975)*co[,2]),ci_high=exp(co[,1]+qnorm(.975)*co[,2]),p=co[,4],status=if(fit$converged)"model_converged" else "model_not_converged")
  }
  ans[,warnings:=if(length(warns))paste(unique(warns),collapse=" | ") else "none"]
  ans
}
cc<-main[group %chin% c("acetazolamide_IIH","topiramate_IIH") & complete_case]
cc[,exposed:=as.integer(group=="acetazolamide_IIH")]
for(stage in c("unadjusted","age","sex","age_sex")) {
  f<-switch(stage,unadjusted=composite~exposed,age=composite~exposed+age_decade,sex=composite~exposed+female,age_sex=composite~exposed+age_decade+female)
  fit_rows[[stage]]<-fit_model(cc,f,paste0("complete_case_",stage),"primary_acet_vs_topi_IIH")
}
for(s in c("age_30_60","exclude_pregnancy_neonatal","exclude_other_drug_any_role","exclude_literature")) {
  subset<-sets[[s]]; x<-cc[primaryid %chin% c(subset$a,subset$b)]
  fit_rows[[s]]<-fit_model(x,composite~exposed+age_decade+female,s,"primary_acet_vs_topi_IIH")
}
for(s in c("all_reports","age_30_60")) {
  x<-main[group %chin% c("acetazolamide_IIH","acetazolamide_glaucoma") & complete_case]
  if(s=="age_30_60")x<-x[between(age_years,30,60)]
  x[,exposed:=as.integer(group=="acetazolamide_IIH")]
  stages<-if(s=="all_reports")c("unadjusted","age","sex","age_sex") else "age_sex"
  for(stage in stages) {
    f<-switch(stage,unadjusted=composite~exposed,age=composite~exposed+age_decade,sex=composite~exposed+female,age_sex=composite~exposed+age_decade+female)
    label<-if(stage=="age_sex")s else paste0("complete_case_",stage)
    fit_rows[[paste("glauc",s,stage)]]<-fit_model(x,f,label,"secondary_acet_IIH_vs_glaucoma","glm")
  }
}
models<-rbindlist(fit_rows,fill=TRUE); diagnostics<-rbindlist(diagnostic_rows)
save_table(models,"06_models"); save_table(diagnostics,"06_diagnostics")
saveRDS(fits,file.path(root,"data/report_level/within_iih_models.rds"),compress="gzip")
writeLines(c(capture.output(print(diagnostics)),"",capture.output(print(models[,.(contrast,analysis,term,status,warnings)]))),file.path(out,"06_model_diagnostics.log"))

# Additional comparators and indication profiles are descriptive, without pooling.
feasibility <- pg[scope=="PS",.(all_PS_reports=.N,IIH_reports=sum(cohort=="iih")),by=drug]
feasibility[,IIH_composite:=vapply(drug,function(drug_name)sum(ids(drug_name) %chin% positive$composite),integer(1))]
save_table(feasibility,"08_comparator_feasibility")
descriptive <- pg[scope=="PS" & drug=="acetazolamide"]
profiles<-rbindlist(lapply(names(positive),function(outcome_name)descriptive[,.(reports=.N,events=sum(primaryid %chin% positive[[outcome_name]]),percent=100*mean(primaryid %chin% positive[[outcome_name]])),by=cohort][,outcome:=outcome_name]))
save_table(profiles,"09_indication_profiles")
alias<-unique(d$targets[,.(drug,reported_name=norm(drugname),active_ingredient=norm(prod_ai),role)])
save_table(alias,"10_exposure_aliases")
save_table(d$rules,"10_drug_matching_rules")
save_table(data.table(drug=c("topiramate","zonisamide","methazolamide","hydrochlorothiazide","chlorthalidone","dorzolamide","brinzolamide"),purpose=c("study comparator","other carbonic anhydrase inhibitor","other carbonic anhydrase inhibitor",rep("original concomitant exclusion",4))),"10_concomitant_exclusions")
save_table(map[,.(pt,family,primary_composite,disease_marker)],"10_event_definitions")
terms<-sort(unique(rx[primaryid %chin% c(acet,topi),normalized_pt]))
pt_results<-rbindlist(lapply(terms,function(term_name)compare(acet,topi,unique(rx[normalized_pt==term_name,primaryid]),"all_reports","primary_acet_vs_topi_IIH",term_name)))
pt_results[,eligible_for_original_term_screen:=a_events>=5L & b_events>=5L]
pt_results[eligible_for_original_term_screen == TRUE,bh_p:=p.adjust(fisher_p,"BH")]
pt_results[eligible_for_original_term_screen == FALSE,fisher_p:=NA_real_]
save_table(pt_results,"11_preferred_terms")
save_table(main[,.(reports=.N,events=sum(composite)),by=.(group,pregnancy_neonatal)],"12_pregnancy_neonatal")
oc <- copy(d$outcomes)[,code:=norm(fifelse(nzchar(outc_cod),outc_cod,outc_code))]
serious <- unique(oc[code %chin% c("DE","LT","HO","DS","CA","RI"),primaryid])
main[,serious_status:=fcase(primaryid %chin% serious,"serious",primaryid %chin% oc[nzchar(code),primaryid],"other_reported_outcome",default="unknown")]
save_table(main[,.(reports=.N,composite=sum(composite)),by=.(group,serious_status)],"13_serious_outcomes")
save_table(merge(main[metabolic==1,.(primaryid,group,pregnancy_neonatal)],rx[family=="metabolic_electrolyte",.(primaryid,pt)],by="primaryid")[,.(reports=uniqueN(primaryid)),by=.(group,pregnancy_neonatal,pt)],"12_metabolic_terms")
content<-rx[,.(terms=uniqueN(normalized_pt),off_label=any(normalized_pt=="OFF LABEL USE")),by=primaryid]
content<-merge(main[,.(primaryid,group,composite)],content,by="primaryid",all.x=TRUE)
content[,report_content:=fcase(composite==1L,"composite_term_present",is.na(terms),"no_reaction_record",terms==1L & off_label,"off_label_use_only",default="other_terms_without_composite")]
counts<-content[,.(reports=.N),by=.(group,report_content)]
counts<-merge(CJ(group=unique(main$group),report_content=c("composite_term_present","off_label_use_only","other_terms_without_composite","no_reaction_record")),counts,by=c("group","report_content"),all.x=TRUE)
counts[is.na(reports),reports:=0L]
save_table(counts,"14_denominator_content")
fwrite(main[,.(primaryid,caseid,group,composite,metabolic,pregnancy_neonatal,age_years,sex_value,literature,complete_case)],file.path(review,"analysis_membership.csv"))
writeLines(c("# Removed invariant/empty fields", "",constant_notes),file.path(out,"table_context.md"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
message("Analysis complete: ",nrow(est)," comparisons, ",nrow(models)," model coefficients")
