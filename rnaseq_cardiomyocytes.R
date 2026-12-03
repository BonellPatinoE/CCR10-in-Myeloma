# =============================================================================
# Cardiomyocyte RNA-seq (C8HWN3)
#   QC + top expressed genes vs CCR10 + MM CAR target antigen heatmap
#
# NOTE: this run contains ONE condition (Cardiomyocytes, n = 3). There is no
# second group, so no differential expression is possible - this is descriptive
# QC and expression-level analysis only.
#
# UNITS - set UNIT below. All plots use log2(value + 1).
#   "cpm"    counts per million, as delivered. Comparable across samples for a
#            given gene; NOT length-corrected, so cross-gene comparisons
#            (CCR10 vs MYL7) are approximate.
#   "deseq2" DESeq2 median-of-ratios normalised counts. Corrects library size
#            and composition BETWEEN samples. Does NOT make genes comparable to
#            each other within a sample - same caveat as CPM. On this dataset
#            the size factors are 0.948 / 1.038 / 1.023, i.e. ~1, so the values
#            are CPM x ~9.3 and the relative picture is unchanged.
#            Requires integer counts - see the round() note below.
#   "tpm"    transcripts per million. Length-corrected, so this is the only
#            option that makes CCR10-vs-MYL7 a fair comparison. Needs gene
#            lengths, which are NOT in the delivered files - fetched by biomaRt.
#
# Input : C8HWN3-expression-matrix.tsv, C8HWN3-mapping-stats-reads.csv
# Output: RNAseq_QC_top5_CCR10.{pdf,png}, RNAseq_heatmap_targets.{pdf,png},
#         rnaseq_qc_summary.csv, rnaseq_expression_used.csv
# =============================================================================

UNIT <- "cpm"          # "cpm" | "deseq2" | "tpm"
exclude_MT <- TRUE     # drop mitochondrial genes from the "top 5" ranking

pkgs <- c("readr", "tidyr", "dplyr", "ggplot2", "scales", "patchwork")
new  <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
invisible(lapply(pkgs, library, character.only = TRUE))

## ---- 1. load ----------------------------------------------------------------
expr <- read_tsv("C8HWN3-expression-matrix.tsv", show_col_types = FALSE)
map  <- read_csv("C8HWN3-mapping-stats-reads.csv", show_col_types = FALSE) |>
  rename(sample = 1)

cpm_cols <- grep("_cpm$",   names(expr), value = TRUE)
cnt_cols <- grep("_count$", names(expr), value = TRUE)

expr <- expr |>
  mutate(mean_cpm   = rowMeans(across(all_of(cpm_cols))),
         mean_count = rowMeans(across(all_of(cnt_cols))),
         is_MT      = grepl("^MT-", gene_name))

## ---- 2. QC ------------------------------------------------------------------
qc <- map |>
  mutate(total        = `Uniquely Mapped` + `Multi-mapped` + Unmapped,
         pct_unique   = 100 * `Uniquely Mapped` / total,
         pct_multi    = 100 * `Multi-mapped`   / total,
         pct_unmapped = 100 * Unmapped         / total)

qc$detected_genes <- sapply(cnt_cols, function(c) sum(expr[[c]] >= 5))
qc$pct_MT         <- sapply(cpm_cols, function(c) sum(expr[[c]][expr$is_MT]) / 1e4)
write.csv(qc, "rnaseq_qc_summary.csv", row.names = FALSE)
print(as.data.frame(qc))

det <- expr |> filter(mean_count >= 5)
cat("\nReplicate correlation (Pearson, log2 CPM of detected genes):\n")
print(round(cor(log2(det[cpm_cols] + 1), method = "pearson"), 4))

qc_long <- qc |>
  select(sample, pct_unique, pct_multi, pct_unmapped) |>
  pivot_longer(-sample, names_to = "type", values_to = "pct") |>
  mutate(type = factor(type,
                       levels = c("pct_unmapped", "pct_multi", "pct_unique"),
                       labels = c("Unmapped", "Multi-mapped", "Uniquely mapped")))

pA <- ggplot(qc_long, aes(sample, pct, fill = type)) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Uniquely mapped" = "#3D8B5F",
                               "Multi-mapped"    = "#D2691E",
                               "Unmapped"        = "#B0B0B0"),
                    breaks = c("Uniquely mapped", "Multi-mapped", "Unmapped")) +
  labs(title = "A   Mapping quality", x = NULL, y = "Reads (%)", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), legend.position = "bottom")

## ---- 3. build the expression matrix in the requested unit -------------------
# Returns a genes x samples matrix, plus a label for the axes.

get_values <- function(unit) {
  
  if (unit == "cpm") {
    m <- as.matrix(expr[, cpm_cols])
    return(list(mat = m, lab = "CPM", ok = rep(TRUE, nrow(expr))))
  }
  
  if (unit == "deseq2") {
    if (!requireNamespace("DESeq2", quietly = TRUE))
      stop("DESeq2 not installed. BiocManager::install('DESeq2')")
    cts <- as.matrix(expr[, cnt_cols])
    rownames(cts) <- expr$gene_id
    
    # featureCounts assigned multi-mapping reads FRACTIONALLY, so ~14,300 genes
    # carry non-integer counts (e.g. TSPAN6 = 590.33). DESeq2 requires integers,
    # so they are rounded here. This is a real modification of the data - small,
    # but state it in methods if you report DESeq2-normalised values.
    n_frac <- sum(apply(cts, 1, function(r) any(r %% 1 != 0)))
    message("Rounding ", n_frac, " genes with non-integer counts for DESeq2.")
    cts <- round(cts)
    
    dds <- DESeq2::DESeqDataSetFromMatrix(
      cts, data.frame(row.names = colnames(cts), s = colnames(cts)), design = ~ 1)
    dds <- DESeq2::estimateSizeFactors(dds)
    cat("\nDESeq2 size factors:\n"); print(round(DESeq2::sizeFactors(dds), 4))
    
    m <- DESeq2::counts(dds, normalized = TRUE)
    return(list(mat = m, lab = "DESeq2-normalised counts", ok = rep(TRUE, nrow(expr))))
  }
  
  if (unit == "tpm") {
    if (!requireNamespace("biomaRt", quietly = TRUE))
      stop("biomaRt not installed. BiocManager::install('biomaRt')")
    # Gene lengths are NOT in the delivered files, so fetch union-exon lengths.
    # If your provider can send the raw featureCounts output, its `Length`
    # column is preferable - it is the exact length used for quantification.
    mart <- biomaRt::useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
    ann  <- biomaRt::getBM(
      attributes = c("ensembl_gene_id", "start_position", "end_position"),
      filters = "ensembl_gene_id", values = expr$gene_id, mart = mart)
    # NOTE: this is genomic span, a rough proxy. For a publication figure use
    # union-exon length (GenomicFeatures::exonicParts) or featureCounts$Length.
    len <- setNames(ann$end_position - ann$start_position + 1, ann$ensembl_gene_id)
    L   <- len[expr$gene_id] / 1000                       # kb
    ok  <- !is.na(L) & L > 0
    message(sum(!ok), " genes have no length and will be dropped from TPM.")
    
    cts <- as.matrix(expr[, cnt_cols])
    rpk <- sweep(cts, 1, L, "/")                          # reads per kb
    rpk[!ok, ] <- NA
    m <- sweep(rpk, 2, colSums(rpk, na.rm = TRUE) / 1e6, "/")
    return(list(mat = m, lab = "TPM", ok = ok))
  }
  
  stop("UNIT must be one of: cpm, deseq2, tpm")
}

v      <- get_values(UNIT)
val    <- v$mat
colnames(val) <- c("Rep 1", "Rep 2", "Rep 3")
unit_lab <- v$lab

expr$mean_val <- rowMeans(val, na.rm = TRUE)
expr_used <- expr |>
  filter(v$ok) |>
  select(gene_id, gene_name, gene_biotype, mean_val, mean_count, is_MT)
write.csv(expr_used, "rnaseq_expression_used.csv", row.names = FALSE)

# log2(x + 1): the +1 is a pseudocount so that true zeros (BCMA, GPRC5D) map to
# 0 instead of -Inf. It barely affects large values but does inflate small ones,
# so read low numbers as "near zero" rather than as exact.
log2p1 <- function(x) log2(x + 1)

## ---- 4. top 5 expressed vs CCR10 (panel B) ---------------------------------
pool  <- if (exclude_MT) filter(expr, !is_MT, v$ok) else filter(expr, v$ok)
top5  <- pool |> slice_max(mean_val, n = 5)
ccr10 <- expr |> filter(gene_name == "CCR10")
stopifnot(nrow(ccr10) == 1)

idx <- match(c(top5$gene_id, ccr10$gene_id), expr$gene_id)
sel <- as.data.frame(val[idx, , drop = FALSE]) |>
  mutate(gene_name = c(top5$gene_name, "CCR10")) |>
  pivot_longer(-gene_name, names_to = "sample", values_to = "value") |>
  mutate(group     = ifelse(gene_name == "CCR10", "CCR10", "Top 5"),
         gene_name = factor(gene_name, levels = c(top5$gene_name, "CCR10")),
         log_value = log2p1(value))

summ <- sel |>
  group_by(gene_name, group) |>
  summarise(mean = mean(log_value), sd = sd(log_value), .groups = "drop")

pal   <- c("Top 5" = "#3B6BA5", "CCR10" = "#B93A3E")
y_max <- ceiling(max(summ$mean + summ$sd, na.rm = TRUE)) + 1

pB <- ggplot(sel, aes(gene_name, log_value, colour = group)) +
  geom_col(data = summ, aes(gene_name, mean, colour = group),
           fill = NA, width = 0.6, linewidth = 0.7, inherit.aes = FALSE) +
  geom_errorbar(data = summ, aes(gene_name, ymin = pmax(mean - sd, 0),
                                 ymax = mean + sd, colour = group),
                width = 0.15, linewidth = 0.5, inherit.aes = FALSE) +
  geom_point(aes(fill = group), shape = 21, size = 2.4, stroke = 0.8,
             position = position_jitter(width = 0.09, height = 0, seed = 1)) +
  geom_vline(xintercept = 5.5, linetype = "dashed", colour = "grey60",
             linewidth = 0.4) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_fill_manual(values = alpha(pal, 0.5), guide = "none") +
  scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0.02))) +
  labs(title = paste0("B   Top 5 expressed genes",
                      if (exclude_MT) " (excl. MT)" else "", " vs CCR10"),
       x = NULL,
       y = bquote(log[2]*"("*.(unit_lab)*" + 1)")) +
  theme_classic(base_size = 12) +
  theme(axis.text   = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1))

p <- pA + pB + plot_layout(widths = c(1, 1.35))
ggsave("RNAseq_QC_top5_CCR10.pdf", p, width = 11, height = 5)
ggsave("RNAseq_QC_top5_CCR10.png", p, width = 11, height = 5, dpi = 300, bg = "white")

## ---- 5. CCR10 in context ----------------------------------------------------
genes_of_interest <- c("CCR10", "CCL27", "CCL28", "SIRPA", "TNFRSF17",
                       "CD48", "CD244", "TNNT2", "MYH7", "NPPA")
expr |>
  filter(gene_name %in% genes_of_interest) |>
  select(gene_name, gene_biotype, all_of(cnt_cols), mean_val) |>
  arrange(desc(mean_val)) |>
  as.data.frame() |>
  print()

det_used <- expr |> filter(v$ok, mean_count >= 5)
cat("\nCCR10 percentile among detected genes: ",
    round(100 * mean(det_used$mean_val < ccr10$mean_val), 1), "%\n", sep = "")

## ---- 6. heatmap: MM CAR target antigens vs top 5 expressed ------------------
# Official symbol on the left, figure label on the right. FcRL5's official
# symbol is FCRL5 (older papers use FCRH5 / IRTA2) - "FcRL5" matches nothing.
car_targets <- c(TNFRSF17 = "BCMA", CD38 = "CD38", GPRC5D = "GPRC5D",
                 FCRL5 = "FcRL5", CD70 = "CD70", CCR10 = "CCR10")

hm_idx <- c(match(top5$gene_id, expr$gene_id),
            match(names(car_targets), expr$gene_name))
stopifnot(!any(is.na(hm_idx)))          # a renamed symbol would drop a row

hm <- as.data.frame(val[hm_idx, , drop = FALSE]) |>
  mutate(label = c(top5$gene_name, unname(car_targets)),
         panel = rep(c("Top 5 expressed", "MM CAR targets"),
                     c(nrow(top5), length(car_targets)))) |>
  pivot_longer(-c(label, panel), names_to = "sample", values_to = "value") |>
  mutate(log_value = log2p1(value),
         label = factor(label, levels = rev(c(top5$gene_name, unname(car_targets)))),
         panel = factor(panel, levels = c("Top 5 expressed", "MM CAR targets")))

fill_max <- ceiling(max(hm$log_value, na.rm = TRUE))

p_hm <- ggplot(hm, aes(sample, label, fill = log_value)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(value >= 10, comma(value, accuracy = 1),
                               ifelse(value > 0, sprintf("%.2f", value), "0")),
                colour = log_value < fill_max * 0.65),
            size = 3.2, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_viridis_c(name = bquote(log[2]*"("*.(unit_lab)*" + 1)"),
                       limits = c(0, fill_max)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "Cardiomyocyte expression: MM CAR target antigens vs top 5 expressed genes",
       x = NULL, y = NULL,
       caption = paste0("Cell labels show ", unit_lab,
                        " per replicate; colour is log2(", unit_lab, " + 1). n = 3.")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid        = element_blank(),
        axis.text         = element_text(colour = "black"),
        strip.placement   = "outside",
        strip.text.y.left = element_text(angle = 90, face = "bold", size = 10),
        plot.title        = element_text(face = "bold", size = 12),
        plot.caption      = element_text(size = 8, colour = "grey40", hjust = 0))

ggsave("RNAseq_heatmap_targets.pdf", p_hm, width = 7.5, height = 6.5)
ggsave("RNAseq_heatmap_targets.png", p_hm, width = 7.5, height = 6.5, dpi = 300, bg = "white")

expr |>
  filter(gene_name %in% names(car_targets)) |>
  mutate(label = unname(car_targets[gene_name]),
         percentile = sapply(mean_val, function(x) 100 * mean(det_used$mean_val < x))) |>
  select(label, gene_name, all_of(cnt_cols), mean_val, percentile) |>
  arrange(desc(mean_val)) |>
  as.data.frame() |>
  print()

p
p_hm