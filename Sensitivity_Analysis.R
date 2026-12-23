# ==============================================================================
# SENSITIVITY ANALYSIS OF THE METAPROTEOMIC RESULTS TO IMPUTATION
#
# 1. Fold changes: DEqMS is refitted after replacing the imputed values.
# 2. GSEA: every quantified protein is ranked, with and without the proteins that
#    were not observed in one of the two conditions.
#
# Run from the repository folder:  Rscript Sensitivity_Analysis.R
# Inputs are read from data/ and results are written to Sensitivity_Results/.
# ==============================================================================

data_dir   <- "data"
output_dir <- "Sensitivity_Results"
run_fc     <- TRUE
run_gsea   <- TRUE
n_qrilc    <- 100L   # Repeated QRILC draws
alpha      <- 0.05   # FDR threshold

# Used only to build data/Annotation_Terms.csv.gz when that file does not exist.
eggnog_file   <- file.path(data_dir, "0_ProdigalDB_eggnog.emapper.annotations")
interpro_file <- file.path(data_dir, "0_ProdigalDB_results.tsv")

# Proteins shown in Figure 7, in the order of the figure.
figure7_proteins <- c(
  "4086_167216-168208", "8259_76410-78920", "4863_25261-26793",
  "9839_216-1385", "12537_2-172", "2089_2-172",
  "4849_17584-18210", "5626_11054-11608", "7462_147602-148216",
  "16100_27034-28530", "3617_25953-27542", "14877_73389-75512",
  "6867_69803-71977", "12537_10949-11443", "3604_8973-10481",
  "4473_74965-75444", "5351_21559-22116", "6861_101668-102393",
  "7462_67319-67981", "12537_159593-160381", "13229_25985-27004",
  "14249_25514-26284", "3568_1339-1779", "7754_157-990",
  "14148_588-1433", "2119_16149-16646", "4086_51208-51696",
  "5351_208279-208785", "6123_7867-8355", "6798_2229-3065"
)
text_proteins <- c(
  "12537_166632-167717", "8864_2417-3955", "12537_165262-166635",
  "6861_53331-55550", "2916_10509-12023", "3755_15295-16806",
  "1921_241-1122", "7462_83258-85474", "7299_15717-17207",
  "5351_137549-138238", "12110_5285-5968"
)

# ------------------------------------------------------------------------------
# 1. FOLD-CHANGE SENSITIVITY TO IMPUTATION
# Uses the original imputed matrix and DEqMS table. The original results are not
# modified: only imputed cells are replaced, and DEqMS is refitted each time.
# ------------------------------------------------------------------------------
fit_deqms <- function(x, is_treat, peptide_count) {
  design <- cbind(Control = as.numeric(!is_treat), Treatment = as.numeric(is_treat))
  fit <- limma::lmFit(x, design)
  fit <- limma::contrasts.fit(fit, limma::makeContrasts(Treatment - Control, levels = design))
  fit$sigma[!is.na(fit$sigma) & fit$sigma == 0] <- 1e-9
  fit <- limma::eBayes(fit)
  fit$count <- peptide_count
  fit <- DEqMS::spectraCounteBayes(fit)
  p <- fit$sca.p[, 1L]
  data.frame(logFC = fit$coefficients[, 1L], P = p, FDR = p.adjust(p, method = "BH"),
             row.names = rownames(x))
}

run_fc_sensitivity <- function(data_dir, output_dir, candidates, control = "C", treatment = "LLDPE",
                               quantiles = c(0.01, 0.05, 0.10), n_qrilc = 100L, alpha = 0.05) {
  needed <- c("limma", "DEqMS", "imputeLCMD", "data.table")
  missing_packages <- needed[!vapply(needed, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))

  # Original DEqMS table: imputed log2 intensities plus statistics.
  dea <- as.data.frame(data.table::fread(file.path(data_dir, "DEA_Full_Results.csv")))
  ids <- dea[["PG.ProteinAccessions"]]
  if (anyNA(ids) || anyDuplicated(ids)) stop("Empty or duplicated IDs in DEA_Full_Results.csv")
  samples <- c(paste0(control, "_R", 1:4), paste0(treatment, "_R", 1:4))
  if (!all(c(samples, "logFC", "sca.adj.pval", "count") %in% names(dea))) {
    stop("DEA_Full_Results.csv lacks the expected sample or statistics columns")
  }
  imputed <- as.matrix(dea[samples])
  rownames(imputed) <- ids
  is_treat <- startsWith(samples, paste0(treatment, "_"))

  # Normalized matrix before imputation. Protein groups use their first listed accession.
  raw <- as.data.frame(data.table::fread(file.path(data_dir, "Normalized_Matrix_Before_Imputation.csv")))
  rows <- vapply(strsplit(ids, ";", fixed = TRUE), function(accessions) {
    match(TRUE, raw$Protein_ID %in% trimws(accessions))
  }, integer(1L))
  observed_log2 <- log2(as.matrix(raw[paste0("Int_", samples)])[rows, , drop = FALSE] + 1)
  dimnames(observed_log2) <- dimnames(imputed)
  observed <- is.finite(observed_log2)
  deviation <- max(abs(observed_log2 - imputed)[observed])
  if (deviation > 0.02) {
    stop("Observed intensities do not match DEA_Full_Results.csv (max log2 difference ",
         signif(deviation, 3), ")")
  }

  n_control <- rowSums(observed[, !is_treat])
  n_treat <- rowSums(observed[, is_treat])
  status <- ifelse(n_control == 0 & n_treat == 0, "Not observed in either condition (QC only)",
            ifelse(n_control == 0, "Observed only in LDPE",
            ifelse(n_treat == 0, "Observed only in succinate",
            ifelse(n_control + n_treat == length(samples), "Fully observed", "Partially imputed"))))

  # Check: refitting the original matrix must return the original statistics.
  baseline <- fit_deqms(imputed, is_treat, dea$count)
  check <- c(logFC = max(abs(baseline$logFC - dea$logFC)),
             FDR = max(abs(baseline$FDR - dea$sca.adj.pval)))
  if (check[["logFC"]] > 1e-6) stop("The original fold changes were not reproduced")
  if (check[["FDR"]] > 1e-3) warning("Original FDR reproduced only within ", signif(check[["FDR"]], 3))

  result <- data.frame(Protein_ID = ids, N_Observed_Succinate = n_control, N_Observed_LDPE = n_treat,
                       Imputation_Status = status, Reported_log2FC = dea$logFC,
                       Reported_FDR = dea$sca.adj.pval)

  # Scenario 1: observed values only.
  masked <- imputed
  masked[!observed] <- NA_real_
  testable <- n_control >= 1 & n_treat >= 1 & n_control + n_treat >= 3
  fit <- fit_deqms(masked[testable, ], is_treat, dea$count[testable])
  result$Observed_log2FC <- result$Observed_FDR <- NA_real_
  result$Observed_log2FC[testable] <- fit$logFC
  result$Observed_FDR[testable] <- fit$FDR

  # Scenario 2: every missing succinate value set to a low percentile of its own replicate.
  # Missing LDPE values keep their original imputation.
  scenario_columns <- c()
  for (q in quantiles) {
    filled <- imputed
    for (column in which(!is_treat)) {
      gaps <- !observed[, column]
      filled[gaps, column] <- quantile(observed_log2[, column], q, na.rm = TRUE)
    }
    fit <- fit_deqms(filled, is_treat, dea$count)
    label <- paste0("P", round(100 * q))
    result[[paste0(label, "_log2FC")]] <- fit$logFC
    result[[paste0(label, "_FDR")]] <- fit$FDR
    scenario_columns <- c(scenario_columns, label)
  }

  # Scenario 3: repeated QRILC draws for proteins absent from an entire condition.
  # Partially observed proteins keep their original random-forest values.
  absent <- imputed
  absent[n_control == 0, !is_treat] <- NA_real_
  absent[n_treat == 0, is_treat] <- NA_real_
  draws_fc <- draws_fdr <- matrix(NA_real_, nrow(imputed), n_qrilc)
  for (draw in seq_len(n_qrilc)) {
    set.seed(draw)
    fit <- fit_deqms(imputeLCMD::impute.QRILC(absent, tune.sigma = 1)[[1L]], is_treat, dea$count)
    draws_fc[, draw] <- fit$logFC
    draws_fdr[, draw] <- fit$FDR
  }
  limits <- apply(draws_fc, 1L, quantile, probs = c(0.025, 0.5, 0.975))
  result$QRILC_log2FC_Low <- limits[1L, ]
  result$QRILC_log2FC_Median <- limits[2L, ]
  result$QRILC_log2FC_High <- limits[3L, ]
  result$QRILC_Percent_Selected <- 100 * rowMeans(draws_fc >= 1 & draws_fdr < alpha)

  fc_dir <- file.path(output_dir, "1_Fold_Changes")
  dir.create(fc_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(result, file.path(fc_dir, "FC_Sensitivity_All_Proteins.csv"), row.names = FALSE, na = "NA")
  positions <- match(candidates$Protein_ID, result$Protein_ID)
  if (anyNA(positions)) stop("Candidates not found: ", paste(candidates$Protein_ID[is.na(positions)], collapse = ", "))
  selected <- cbind(candidates["Source"], result[positions, ])
  write.csv(selected, file.path(fc_dir, "FC_Sensitivity_Candidates.csv"), row.names = FALSE, na = "NA")

  figure <- selected[grepl("^Figure 7", selected$Source), ]
  count_line <- function(name, fc, fdr) {
    tested <- !is.na(fc)
    sprintf("%s: %d estimated; %d with log2FC > 0; %d with log2FC >= 1; %d with log2FC >= 1 and FDR < %s",
            name, sum(tested), sum(fc > 0, na.rm = TRUE), sum(fc >= 1, na.rm = TRUE),
            sum(fc >= 1 & fdr < alpha, na.rm = TRUE), alpha)
  }
  report <- c(
    paste("Quantified entries:", nrow(result)),
    paste(names(table(status)), table(status), sep = ": "),
    paste("Largest difference when refitting the original matrix: log2FC", signif(check[["logFC"]], 3),
          "| FDR", signif(check[["FDR"]], 3)),
    paste("Repeated QRILC draws:", n_qrilc, "(tune.sigma = 1, seeds 1 to", paste0(n_qrilc, ")")),
    "", paste("FIGURE 7 PROTEINS:", nrow(figure)),
    paste(names(table(figure$Imputation_Status)), table(figure$Imputation_Status), sep = ": "),
    count_line("Reported", figure$Reported_log2FC, figure$Reported_FDR),
    count_line("Observed values only", figure$Observed_log2FC, figure$Observed_FDR),
    vapply(scenario_columns, function(label) {
      count_line(paste("Missing succinate values at percentile", sub("P", "", label)),
                 figure[[paste0(label, "_log2FC")]], figure[[paste0(label, "_FDR")]])
    }, character(1L)),
    sprintf("QRILC redraws: %d with log2FC >= 1 and FDR < %s in at least 95%% of draws",
            sum(figure$QRILC_Percent_Selected >= 95), alpha),
    "", paste("R:", R.version.string),
    paste(needed, vapply(needed, function(p) as.character(utils::packageVersion(p)), character(1L)), sep = ": ")
  )
  writeLines(report, file.path(fc_dir, "FC_Sensitivity_Summary.txt"))
  message(paste(report, collapse = "\n"), "\nFold-change results saved in ", fc_dir)
  invisible(selected)
}

# ------------------------------------------------------------------------------
# 2. GSEA SENSITIVITY TO CONDITION-EXCLUSIVE PROTEINS
# ------------------------------------------------------------------------------
term_pairs <- function(ids, values, separator, pattern = NULL) {
  valid <- !is.na(values) & nzchar(trimws(values)) & values != "-"
  pieces <- strsplit(values[valid], separator)
  terms <- trimws(unlist(pieces, use.names = FALSE))
  terms <- trimws(gsub("\\([^)]+\\)", "", sub("^ko:", "", terms)))
  keep <- nzchar(terms) & terms != "-"
  if (!is.null(pattern)) keep <- keep & grepl(pattern, terms)
  unique(data.frame(Term = terms[keep], gene = rep(ids[valid], lengths(pieces))[keep]))
}

# Returns one term-to-protein table per collection. The raw annotation files are
# reduced once to the quantified proteins and stored in a small compressed file.
load_annotation <- function(data_dir, proteins) {
  path <- file.path(data_dir, "Annotation_Terms.csv.gz")
  if (!file.exists(path)) {
    if (!all(file.exists(c(eggnog_file, interpro_file)))) {
      stop("Annotation_Terms.csv.gz and the raw annotation files are missing from ", data_dir)
    }
    message("Building ", path)
    go <- "^GO:[0-9]{7}$"
    first_lines <- readLines(eggnog_file, n = 100L, warn = FALSE)
    start <- grep("^#?query\\t", first_lines)[1L]
    if (is.na(start)) stop("No query header in ", eggnog_file)
    columns <- strsplit(sub("^#", "", first_lines[start]), "\t", fixed = TRUE)[[1L]]
    egg <- read.delim(eggnog_file, skip = start, header = FALSE, col.names = columns,
                      colClasses = "character", comment.char = "#", quote = "",
                      check.names = FALSE, fill = FALSE)
    egg <- egg[egg$query %in% proteins, ]
    ips <- data.table::fread(interpro_file, sep = "\t", header = FALSE, fill = TRUE,
                             colClasses = "character", data.table = FALSE)
    ips <- ips[ips[[1L]] %in% proteins, ]
    signature <- ifelse(is.na(ips[[5L]]) | ips[[5L]] == "-" | !nzchar(ips[[5L]]), NA_character_,
                        paste(ips[[4L]], ips[[5L]], sep = ":"))
    sets <- list(
      EGG_GO_All = term_pairs(egg$query, egg$GOs, ",", go),
      EGG_KEGG = term_pairs(egg$query, egg$KEGG_ko, ","),
      EGG_CAZy = term_pairs(egg$query, egg$CAZy, ","),
      EGG_PFAM = term_pairs(egg$query, egg$PFAMs, ","),
      IPS_GO_All = term_pairs(ips[[1L]], ips[[14L]], "[|,]", go),
      IPS_Reactome = term_pairs(ips[[1L]], ips[[15L]], "\\|", "^Reactome:"),
      IPS_MetaCyc = term_pairs(ips[[1L]], ips[[15L]], "\\|", "^MetaCyc:"),
      IPS_Signatures = term_pairs(ips[[1L]], signature, "\\|")
    )
    data.table::fwrite(data.table::rbindlist(sets, idcol = "Collection"), path)
  }
  annotation <- as.data.frame(data.table::fread(path, colClasses = "character"))
  collections <- unique(annotation$Collection)
  sets <- lapply(collections, function(name) {
    annotation[annotation$Collection == name, c("Term", "gene")]
  })
  setNames(sets, collections)
}

run_gsea_once <- function(ranking, pairs) {
  columns <- c("ID", "setSize", "NES", "pvalue", "p.adjust", "core_enrichment")
  sizes <- table(pairs$Term[pairs$gene %in% names(ranking)])
  result <- data.frame()
  if (any(sizes >= 10 & sizes <= 500)) {
    set.seed(123L)
    result <- as.data.frame(clusterProfiler::GSEA(
      geneList = ranking, TERM2GENE = pairs, pvalueCutoff = 1, eps = 0, seed = TRUE,
      exponent = 1, minGSSize = 10, maxGSSize = 500, pAdjustMethod = "BH", verbose = FALSE
    ))
  }
  if (!nrow(result)) {
    return(data.frame(ID = character(), setSize = integer(), NES = numeric(), pvalue = numeric(),
                      FDR = numeric(), Leading_Edge = character()))
  }
  setNames(result[columns], c("ID", "setSize", "NES", "pvalue", "FDR", "Leading_Edge"))
}

run_gsea_sensitivity <- function(data_dir, output_dir, alpha = 0.05) {
  needed <- c("clusterProfiler", "data.table")
  missing_packages <- needed[!vapply(needed, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))

  dea <- as.data.frame(data.table::fread(file.path(data_dir, "DEA_Full_Results.csv")))
  raw <- as.data.frame(data.table::fread(file.path(data_dir, "Normalized_Matrix_Before_Imputation.csv")))
  observed_in <- function(condition) {
    columns <- grep(paste0("^Int_", condition, "_R[0-9]+$"), names(raw))
    rowSums(raw[columns] > 0, na.rm = TRUE) > 0
  }
  in_both <- raw$Protein_ID[observed_in("C") & observed_in("LLDPE")]

  # No filter by significance, effect size or direction. Ambiguous protein groups
  # and proteins never observed in a biological sample are left out.
  scores <- setNames(dea$logFC, dea[["PG.ProteinAccessions"]])
  if (any(!is.finite(scores)) || anyDuplicated(names(scores))) stop("Check IDs and logFC values")
  scores <- scores[order(-scores, names(scores), method = "radix")]
  full <- scores[names(scores) %in% raw$Protein_ID]
  restricted <- full[names(full) %in% in_both]

  gsea_dir <- file.path(output_dir, "2_GSEA")
  dir.create(gsea_dir, showWarnings = FALSE, recursive = TRUE)
  save_csv <- function(x, name) write.csv(x, file.path(gsea_dir, name), row.names = FALSE)
  save_csv(data.frame(Protein_ID = names(full), log2FC = unname(full),
                      Condition_Exclusive = !names(full) %in% in_both), "Ranking.csv")

  sets <- load_annotation(data_dir, raw$Protein_ID)
  summary <- do.call(rbind, lapply(names(sets), function(name) {
    message("GSEA: ", name)
    a <- run_gsea_once(full, sets[[name]])
    b <- run_gsea_once(restricted, sets[[name]])
    names(a)[-1L] <- paste0(names(a)[-1L], "_Full")
    names(b)[-1L] <- paste0(names(b)[-1L], "_Restricted")
    both <- merge(a, b, by = "ID", all = TRUE)
    full_hit <- !is.na(both$FDR_Full) & both$FDR_Full < alpha
    restricted_hit <- !is.na(both$FDR_Restricted) & both$FDR_Restricted < alpha
    both$Significant_In <- ifelse(full_hit & restricted_hit, "Both",
                           ifelse(full_hit, "Full only", ifelse(restricted_hit, "Restricted only", "Neither")))
    save_csv(both, paste0("GSEA_", name, ".csv"))
    data.frame(Collection = name, Tested_Full = nrow(a), Tested_Restricted = nrow(b),
               Significant_Full = sum(full_hit), Significant_Restricted = sum(restricted_hit),
               Significant_Both = sum(full_hit & restricted_hit))
  }))
  save_csv(summary, "GSEA_Summary.csv")
  writeLines(c(
    paste("Quantified entries:", length(scores)),
    paste("Entries left out (ambiguous groups or observed only in QC):", length(scores) - length(full)),
    paste("Full ranking:", length(full), "proteins;", sum(full > 0), "positive and", sum(full < 0), "negative"),
    paste("Restricted ranking (condition-exclusive proteins excluded):", length(restricted), "proteins"),
    paste("Gene-set size 10-500; exponent 1; eps 0; seed 123; Benjamini-Hochberg FDR <", alpha),
    paste("R:", R.version.string),
    paste("clusterProfiler:", utils::packageVersion("clusterProfiler"))
  ), file.path(gsea_dir, "GSEA_Parameters.txt"))
  message("GSEA results saved in ", gsea_dir)
}

# ------------------------------------------------------------------------------
# RUN
# ------------------------------------------------------------------------------
if (!file.exists(file.path(data_dir, "DEA_Full_Results.csv"))) {
  stop("data/DEA_Full_Results.csv not found. Set the working directory to the repository folder.")
}
if (run_fc) {
  candidates <- data.frame(
    Source = c(paste("Figure 7, no.", seq_along(figure7_proteins)),
               rep("Text or Table 3", length(text_proteins))),
    Protein_ID = paste0("megahit_", c(figure7_proteins, text_proteins))
  )
  run_fc_sensitivity(data_dir, output_dir, candidates, n_qrilc = n_qrilc, alpha = alpha)
}
if (run_gsea) run_gsea_sensitivity(data_dir, output_dir, alpha = alpha)
