#!/usr/bin/env Rscript
# Extract the within-IIH study directly from the quarterly ASCII ZIPs. Run from the repository root.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
options(datatable.fread.input.cmd.message = FALSE)
root <- "."
archive_dir <- Sys.getenv("FAERS_ARCHIVE")
stopifnot(nzchar(archive_dir), dir.exists(archive_dir))
out <- file.path(root, "results/within_iih")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
norm <- function(x) toupper(gsub("[[:space:]]+", " ", trimws(fifelse(is.na(x), "", x))))
read_table <- function(zip, prefix, columns) {
  members <- unzip(zip, list = TRUE)$Name
  hit <- members[grepl(paste0("(^|/)", prefix, "[^/]*\\.txt$"), members, ignore.case = TRUE)]
  if (!length(hit)) stop("Missing ", prefix, " in ", zip)
  cmd <- paste("unzip -p", shQuote(zip), shQuote(hit[[1]]))
  if (prefix == "DELETE") {
    x <- fread(cmd = cmd, header = FALSE, colClasses = "character", fill = TRUE, showProgress = FALSE)
    return(unique(trimws(x[[1]])[grepl("^[0-9]+$", trimws(x[[1]]))]))
  }
  h <- fread(cmd = cmd, sep = "$", nrows = 0, showProgress = FALSE)
  names(h) <- tolower(sub("^\ufeff", "", trimws(names(h))))
  x <- fread(cmd = cmd, sep = "$", select = intersect(columns, names(h)),
             colClasses = "character", quote = "", fill = TRUE, na.strings = character(), showProgress = FALSE)
  names(x) <- tolower(sub("^\ufeff", "", trimws(names(x))))
  for (col in setdiff(columns, names(x))) x[, (col) := ""]
  x[, columns, with = FALSE]
}
rules <- data.table(
  drug = c("acetazolamide", "topiramate", "furosemide", "methazolamide", "zonisamide", "amiloride", "spironolactone"),
  ingredient = c("ACETAZOLAMIDE", "TOPIRAMATE", "FUROSEMIDE", "METHAZOLAMIDE", "ZONISAMIDE", "AMILORIDE", "SPIRONOLACTONE"),
  brands = c("DIAMOX", "TOPAMAX|TROKENDI|QUDEXY", "LASIX|FUROSCIX", "NEPTAZANE", "ZONEGRAN|ZONISADE", "MIDAMOR", "ALDACTONE|CAROSPIR|ALDACTAZIDE")
)
match_drug <- function(name, ingredient, target_name) {
  r <- rules[drug == target_name]
  joined <- paste(norm(name), norm(ingredient))
  grepl(r$ingredient, joined, fixed = TRUE) |
    grepl(paste0("(^|[^A-Z])(", r$brands, ")([^A-Z]|$)"), joined)
}
qkey <- function(q) as.integer(substr(q, 1, 4)) * 4L + as.integer(substr(q, 6, 6))
paths <- list.files(archive_dir, pattern = "\\.zip$", full.names = TRUE, ignore.case = TRUE)
quarters <- toupper(sub(".*(20[0-9]{2})[qQ]([1-4]).*", "\\1Q\\2", basename(paths)))
ok <- qkey(quarters) >= qkey("2012Q4") & qkey(quarters) <= qkey("2026Q2")
archive <- data.table(quarter = quarters[ok], zip = paths[ok])
setorder(archive, quarter)
expected <- unlist(lapply(2012:2026, function(y) paste0(y, "Q", 1:4)))
expected <- expected[qkey(expected) >= qkey("2012Q4") & qkey(expected) <= qkey("2026Q2")]
stopifnot(identical(archive$quarter, expected))

parts <- list(); deleted <- character()
for (i in seq_len(nrow(archive))) {
  message("Global versions ", archive$quarter[i])
  x <- read_table(archive$zip[i], "DEMO", c("primaryid", "caseid", "caseversion", "fda_dt"))
  x[, `:=`(source_quarter = archive$quarter[i], source_zip = basename(archive$zip[i]))]
  parts[[i]] <- x
  members <- unzip(archive$zip[i], list = TRUE)$Name
  if (any(grepl("(^|/)DELETE[^/]*\\.txt$", members, ignore.case = TRUE)))
    deleted <- union(deleted, read_table(archive$zip[i], "DELETE", character()))
}
latest <- rbindlist(parts, use.names = TRUE); rm(parts, x)
latest <- latest[nzchar(caseid) & !caseid %chin% deleted]
latest[, `:=`(caseversion_number = suppressWarnings(as.integer(caseversion)),
              fda_date_number = suppressWarnings(as.integer(gsub("[^0-9]", "", fda_dt))))]
latest[is.na(caseversion_number), caseversion_number := 0L]
latest[is.na(fda_date_number), fda_date_number := 0L]
setorder(latest, caseid, -caseversion_number, -fda_date_number, -primaryid)
latest <- latest[!duplicated(caseid)]
stopifnot(!anyDuplicated(latest$primaryid), nrow(latest) == 17634494L, length(deleted) == 95602L)
ids_by_q <- split(latest$primaryid, latest$source_quarter)
target_parts <- list()
drug_cols <- c("primaryid", "caseid", "drug_seq", "role_cod", "drugname", "prod_ai", "dose_amt", "dose_unit", "dose_freq", "route")
for (i in seq_len(nrow(archive))) {
  q <- archive$quarter[i]; message("Target drugs ", q)
  x <- read_table(archive$zip[i], "DRUG", drug_cols)
  x <- x[primaryid %chin% ids_by_q[[q]]]
  joined <- paste(norm(x$drugname), norm(x$prod_ai))
  pattern <- paste(c(rules$ingredient, rules$brands), collapse = "|")
  x <- x[grepl(pattern, joined)]
  for (drug_name in rules$drug) {
    rows <- x[match_drug(drugname, prod_ai, drug_name)]
    rows[, `:=`(drug = drug_name, role = norm(role_cod), source_quarter = q)]
    target_parts[[paste(q, drug_name)]] <- rows
  }
}
targets <- unique(rbindlist(target_parts, use.names = TRUE)); rm(target_parts, x, ids_by_q)
selection <- latest[primaryid %chin% targets$primaryid]
rm(latest); gc()
linked_parts <- list()
for (i in seq_len(nrow(archive))) {
  q <- archive$quarter[i]; message("Indications ", q)
  keys <- unique(targets[source_quarter == q & role %chin% c("PS", "SS"), .(primaryid, drug_seq, drug, role)])
  if (!nrow(keys)) next
  x <- read_table(archive$zip[i], "INDI", c("primaryid", "indi_drug_seq", "indi_pt"))
  setnames(x, "indi_drug_seq", "drug_seq")
  linked_parts[[q]] <- merge(x, keys, by = c("primaryid", "drug_seq"), allow.cartesian = TRUE)
}
linked <- unique(rbindlist(linked_parts, use.names = TRUE)); rm(linked_parts)
iih <- c("IDIOPATHIC INTRACRANIAL HYPERTENSION", "BENIGN INTRACRANIAL HYPERTENSION", "PSEUDOTUMOR CEREBRI")
classify <- function(x, broad = FALSE) {
  v <- norm(x)
  fcase(v %chin% c(iih, if (broad) c("INTRACRANIAL PRESSURE INCREASED", "CSF PRESSURE INCREASED", "PAPILLOEDEMA")), "iih",
        grepl("GLAUCOMA", v) | v %chin% c("INTRAOCULAR PRESSURE INCREASED", "OCULAR HYPERTENSION"), "glaucoma",
        grepl("ALTITUDE|MOUNTAIN SICKNESS|HYPOBAR", v), "altitude",
        v %chin% c("PRODUCT USED FOR UNKNOWN INDICATION", "DRUG USE FOR UNKNOWN INDICATION"), "unknown",
        !nzchar(v), "missing", default = "other_known")
}
group_parts <- list()
for (scope in c("PS", "PS_SS", "broad_IIH")) {
  roles <- if (scope == "PS_SS") c("PS", "SS") else "PS"
  for (drug_name in rules$drug) {
    ids <- unique(targets[targets$drug == drug_name & role %chin% roles, primaryid])
    terms <- linked[linked$drug == drug_name & role %chin% roles]
    terms[, category := classify(indi_pt, scope == "broad_IIH")]
    flags <- terms[, .(iih = any(category == "iih"), glaucoma = any(category == "glaucoma"),
                       altitude = any(category == "altitude"), unknown = any(category == "unknown"),
                       indication_terms = uniqueN(norm(indi_pt)[nzchar(norm(indi_pt))])), by = primaryid]
    flags <- merge(data.table(primaryid = ids), flags, by = "primaryid", all.x = TRUE)
    for (col in c("iih", "glaucoma", "altitude", "unknown")) set(flags, which(is.na(flags[[col]])), col, FALSE)
    flags[is.na(indication_terms), indication_terms := 0L]
    flags[, cohort := fcase(iih + glaucoma + altitude > 1L, "mixed_focal", iih, "iih", glaucoma, "glaucoma",
                            altitude, "altitude", indication_terms == 0L, "missing", unknown, "unknown", default = "other_known")]
    flags[, `:=`(drug = drug_name, scope = scope)]
    group_parts[[paste(scope, drug_name)]] <- flags
  }
}
groups <- rbindlist(group_parts)
selected_ids <- unique(groups[(drug == "acetazolamide") | cohort == "iih", primaryid])
selected <- selection[primaryid %chin% selected_ids]
by_q <- split(selected$primaryid, selected$source_quarter)
demo_parts <- reac_parts <- product_parts <- outcome_parts <- list()
demo_cols <- c("primaryid", "sex", "gndr_cod", "age", "age_cod", "occp_cod", "reporter_country", "occr_country", "mfr_sndr", "lit_ref", "event_dt")
for (q in sort(names(by_q))) {
  message("Selected report detail ", q); ids <- by_q[[q]]; zip <- archive[quarter == q, zip]
  demo_parts[[q]] <- read_table(zip, "DEMO", demo_cols)[primaryid %chin% ids]
  reac_parts[[q]] <- read_table(zip, "REAC", c("primaryid", "pt"))[primaryid %chin% ids & nzchar(pt)]
  product_parts[[q]] <- read_table(zip, "DRUG", drug_cols)[primaryid %chin% ids]
  outcome_parts[[q]] <- read_table(zip, "OUTC", c("primaryid", "outc_cod", "outc_code"))[primaryid %chin% ids]
}
reports <- merge(selected, unique(rbindlist(demo_parts, use.names = TRUE), by = "primaryid"), by = "primaryid")
reactions <- unique(rbindlist(reac_parts, use.names = TRUE), by = c("primaryid", "pt"))
products <- unique(rbindlist(product_parts, use.names = TRUE)); outcomes <- unique(rbindlist(outcome_parts, use.names = TRUE))
stopifnot(!anyDuplicated(reports$primaryid), !any(reports$caseid %chin% deleted),
          identical(sort(groups[scope == "PS" & drug == "acetazolamide" & cohort == "iih", primaryid]),
                    sort(readRDS(file.path(root, "data/report_level/analysis_data.rds"))$primary_reports[cohort == "iih", primaryid])))
saveRDS(list(reports = reports, reactions = reactions, products = products, outcomes = outcomes,
             targets = targets, groups = groups, linked = linked, rules = rules, archive = archive),
        file.path(root, "data/report_level/within_iih.rds"), compress = "gzip")
fwrite(groups[, .(reports = .N), by = .(scope, drug, cohort)], file.path(out, "01_cohort_inventory.csv"))
fwrite(data.table(measure = c("quarters", "deleted_cases", "latest_reports", "selected_reports"),
                 value = c(nrow(archive), length(deleted), 17634494L, nrow(reports))), file.path(out, "01_extraction_summary.csv"))
message("Extraction complete: ", nrow(reports), " selected reports")
