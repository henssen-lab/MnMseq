library(dplyr)


#analysis ecDNA

ecDNA_read_counts_all_samples <- readRDS("./data/experiments/ecDNA/data_processed_r1_r2.rds")
sample_pass_vec <- readRDS("./data/experiments/ecDNA/samples_pass.rds")
#subset for MN samples
ecDNA_read_counts_MN_samples <- ecDNA_read_counts_all_samples[ecDNA_read_counts_all_samples$samplename %in% sample_pass_vec$MN,1:8]


#collapse from 25kb bins into 5Mb bins


bin_size <- 10e6

ecDNA_read_counts_MN_samples_25Mb <- ecDNA_read_counts_MN_samples %>%
  group_by(samplename, chr) %>%
  arrange(start, .by_group = TRUE) %>%
  mutate(bin_group = (row_number() - 1) %/% 100) %>%
  group_by(samplename, chr, bin_group) %>%
  summarise(
    start          = first(start),
    end            = last(end),
    nReads         = sum(nReads),
    nBases_covered = sum(nBases_covered),
    binsize        = sum(binsize),
    n_bins         = n(),
    .groups = "drop"
  ) %>%
  mutate(percent_covered = 100 * nBases_covered / binsize) %>%
  select(chr, start, end, nReads, nBases_covered, binsize, percent_covered, n_bins, samplename)



ecDNA_read_counts_MN_samples_25Mb <- data.frame(ecDNA_read_counts_MN_samples_25Mb)

#table(ecDNA_read_counts_MN_samples_25Mb[ecDNA_read_counts_MN_samples_25Mb$samplename == "A1",]$chr)



library(dplyr)
library(tidyr)
library(pheatmap)

# keep canonical chromosomes, order them naturally
chr_levels <- paste0("chr", c(1:22, "X", "Y"))


gw_df <- ecDNA_read_counts_MN_samples_25Mb %>%
  filter(chr %in% chr_levels) %>%
  mutate(chr = factor(chr, levels = chr_levels)) %>%
  arrange(chr, start) %>%
  mutate(bin_id = paste(chr, start, sep = "_"))

gw_mat <- gw_df %>%
  select(samplename, bin_id, percent_covered) %>%
  pivot_wider(names_from = bin_id, values_from = percent_covered, values_fill = 0) %>%
  as.data.frame()
rownames(gw_mat) <- gw_mat$samplename
gw_mat$samplename <- NULL

bin_info <- gw_df %>% distinct(bin_id, chr, start) %>% arrange(chr, start)
gw_mat <- gw_mat[, bin_info$bin_id]

col_anno <- data.frame(Chromosome = bin_info$chr, row.names = bin_info$bin_id)
chr_present <- levels(droplevels(bin_info$chr))
ann_colors <- list(
  Chromosome = setNames(rep(c("grey70", "black"), length.out = length(chr_present)), chr_present)
)

gaps <- cumsum(table(droplevels(bin_info$chr)))
gaps <- gaps[-length(gaps)]

pdf("./data/out/raw_plots/ecDNA/perc_bin10Mb_covered.pdf", width = 14, height = 5)
pheatmap(as.matrix(gw_mat),
         color = colorRampPalette(c("white", "red", "darkred"))(200),
         cluster_rows = FALSE, cluster_cols = FALSE,
         gaps_col = gaps,
         annotation_col = col_anno,
         annotation_colors = ann_colors,
         show_colnames = FALSE, show_rownames = TRUE,
         border_color = NA)
dev.off()