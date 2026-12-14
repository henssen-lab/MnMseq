################################################################################
###############################################################################
##Analysis Reversine
###############################################################################
###############################################################################


setwd("/Users/robinxu/Documents/Projects/MNMseq/manuscript/manuscript/github/MnMseq")
meta <- fread("./data/meta_all_plates.txt", select = 1:17)

meta <- data.frame(meta)
meta_PN <- meta[meta$Experiment_ID %in% c("Reversine_E2") & meta$visual_qc == "pass" & meta$Class == "PN" & meta$high_aneuploidy == "n" & meta$Filter_pass == "y", ]
meta_MN <- meta[meta$Experiment_ID %in% c("Reversine_E2") & meta$visual_qc == "pass" & meta$Class == "MN", ]
meta_paired <- meta[meta$Experiment_ID %in% c("Reversine_E2") & meta$visual_qc == "pass" & meta$high_aneuploidy == "n" & meta$Filter_pass == "y" & meta$paired == "y", ]


#read in table
reversine_all_samples <- read.csv("./data/out/CN_profiles/reversine_ploidy_corrected/reversine_ploidy_corrected.txt", sep="\t", header = T) 


#analysis for all PN passing QC
#1 make CN table
PN_reversine <- make_cn_table(reversine_all_samples, phase_df ,meta_PN,"./data/static/cytoBand.txt") 
#2 call abberations
segments_cn_abb_PN <- call_segment_abberations(PN_reversine,phase_df,"PN","./data/static/cytoBand.txt")
#3 classify them by event
segments_cn_abb_class_PN <- classify_segments(segments_cn_abb_PN,"PN")
#4 reclassify chrX 10 transloaction events
segments_gains_class_re_PN <- reclassify_chrX_chr10_translocation(segments_cn_abb_class_PN)
#4.5 reclassify acrocentric chromosomes to whole chromosome loss/gain
segments_gains_class_re_re_PN <- reclassify_acrocentric(segments_gains_class_re_PN)
#5 plot barplot (exclude focal events)
plot_bar_plot_hap_anno(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/reversine","PN_reversine_bar")
plot_bar_plot_hap_anno_aneuploidy(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/reversine","PN_reversine_bar")
plot_aneuploidy_bar(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")), "./data/out/raw_plots/reversine","PN_reversine_bar_aneuploidy")
plot_hap_fraction_stacked(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/reversine/hap_PN")

#6 plot heatmap
plot_heat_map_hap(PN_reversine,"./data/out/raw_plots/reversine/PN_reversine_hm.pdf")


unique(segments_gains_class_re_re_PN$sample)


######

#analysis for all MN passing QC
#1 make CN table
MN_reversine <- make_cn_table(reversine_all_samples, phase_df ,meta_MN,"./data/static/cytoBand.txt") 
#2 call abberations
segments_cn_abb_MN <- call_segment_abberations(MN_reversine,phase_df, "MN","./data/static/cytoBand.txt")
#3 classify them by event
segments_cn_abb_class_MN <- classify_segments(segments_cn_abb_MN,"MN")
#4 reclassify chrX 10 transloaction events
segments_gains_class_re_MN <- reclassify_chrX_chr10_translocation_MN(segments_cn_abb_class_MN)
#4.5 reclassify acrocentric
segments_gains_class_re_re_MN <- reclassify_acrocentric(segments_gains_class_re_MN)

#5 plot barplot 
plot_bar_plot_hap_anno(segments_gains_class_re_re_MN,NULL,"./data/out/raw_plots/reversine/","MN_reversine_bar")
plot_bar_plot_hap_anno_aneuploidy(segments_gains_class_re_re_MN,NULL,"./data/out/raw_plots/reversine/","MN_reversine_bar_aneu", MN = T)
#6 plot heatmap
plot_heat_map_hap(MN_reversine,"./data/out/raw_plots/reversine/MN_reversine_hm.pdf", class = "MN")
plot_hap_fraction_stacked(segments_gains_class_re_re_MN[segments_gains_class_re_re_MN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/reversine/hap_MN")




unique(meta_paired$Pair_ID)
#######
#analysis for all PN/MN pairs passing QC
#1. only run it for PN (to get the order from hclust)
PN_paired_reversine <- make_cn_table(reversine_all_samples, phase_df ,meta_paired[meta_paired$Class == "PN",],"./data/static/cytoBand.txt") 
PN_paired_reversine_hm <- plot_heat_map_hap(PN_paired_reversine,"./data/out/raw_plots/reversine/PN_paired_reversine_hm.pdf", class = "PN")


#MN
MN_paired_reversine <- make_cn_table(reversine_all_samples, phase_df ,meta_paired[meta_paired$Class == "MN",],"./data/static/cytoBand.txt") 
MN_paired_reversine_hm <- plot_heat_map_hap(MN_paired_reversine,"./data/out/raw_plots/reversine/MN_paired_reversine_hm.pdf", class = "MN")


#plot joint heatmap
#row order from hclust (PN)
PN_pair_order <- rownames(PN_paired_reversine_hm$combined_hap_ordered)[PN_paired_reversine_hm$row_order]
#split MN and PN and bring mn into the correspnding order
pn_pair_df <- meta_paired[meta_paired$Class == "PN", ]
mn_pair_df <- meta_paired[meta_paired$Class == "MN", ]
pn_pair_ordered_df <- pn_pair_df[match(PN_pair_order, pn_pair_df$Experiment_sample_id), ]
MN_pair_order <- mn_pair_df[match(pn_pair_ordered_df$Unique_pair_ID, mn_pair_df$Unique_pair_ID), "Experiment_sample_id"]


paired_reversine_final_order <- as.vector(rbind(PN_pair_order, MN_pair_order))

#now construct the heatmap
paired_df_hm <- rbind(PN_paired_reversine_hm$combined_hap_ordered,MN_paired_reversine_hm$combined_hap_ordered)

paired_df_hm[paired_reversine_final_order,]

####HM
#make a gap between every chr for plotting as heatmap
chr_hm <- sub("_(hap1|hap2)", "", colnames(paired_df_hm[paired_reversine_final_order,]))
hap_hm <- sub(".*_(hap1|hap2)", "\\1", colnames(paired_df_hm[paired_reversine_final_order,]))

chr_hm <- factor(chr_hm, levels = unique(chr_hm))

n_chr <- length(unique(chr_hm))
n_slices <- n_chr * 2          # hap1 + hap2 per chromosome
n_gaps <- n_slices - 1

#row annotation
row_type <- rep(c("PN","MN"), length.out = nrow(paired_df_hm[paired_reversine_final_order,]))
row_ha <- rowAnnotation(
  Class = row_type,
  col = list(Class = c("PN" = "steelblue", "MN" = "orange")),
  annotation_width = unit(3, "mm")
)
pair_id_plit_vec <- rep(seq_len(nrow(paired_df_hm[paired_reversine_final_order,])/2), each = 2)

#Pattern: 0mm between hap1/hap2, 4mm between chromosomes
gap_vec <- rep(unit(c(0.0, 0.5), "mm"), length.out = n_gaps)

#top annotation
ha <- HeatmapAnnotation(
  Haplotype = hap_hm,
  col = list(Haplotype = c("hap1" = "gray80", "hap2" = "gray50")),
  annotation_height = unit(2, "mm")
)

pdf("./data/out/raw_plots/reversine/paired_HM.pdf")
Heatmap(
  paired_df_hm[paired_reversine_final_order,],
  name = paste0("n=",(dim(paired_df_hm[paired_reversine_final_order,])[1])),
  
  column_split = data.frame(
    chr = chr_hm,
    hap = hap_hm
  ),
  top_annotation = ha,
  col = c("0" = "blue","1" = "white","2" = "red"),
  cluster_columns = FALSE,
  cluster_rows = F,
  show_row_dend = F,
  show_column_names = FALSE,
  show_row_names = TRUE,
  border = T,
  left_annotation = row_ha,
  row_split = pair_id_plit_vec,
  row_gap = unit(0.7, "mm"),
  use_raster = T,
  #  raster_device = "CairoPNG",
  raster_quality = 20,
  column_gap = gap_vec
)

dev.off()

#concordance

reversine_concordance <- make_concordance_table(meta_paired[meta_paired$Class == "PN" & meta_paired$Experiment_sample_id != "Noco_GAM1_H3" ,],meta_paired[meta_paired$Class == "MN",],segments_gains_class_re_re_PN,segments_gains_class_re_re_MN,c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2"))) 
res_reversine <- plot_event_concordance(reversine_concordance,"./data/out/raw_plots/reversine/concordance")



###arm perc and n fragments perc

#plot arm_events proportion
pdf("./data/out/raw_plots/reversine/arm_event_proportions_reversine.pdf")

segments_gains_class_re_re_MN %>%
  filter(arm %in% c("p", "q", "pq")) %>%
  mutate(arm = factor(arm, levels = c("p", "q", "pq"))) %>%
  ggplot(aes(x = "rev", fill = arm)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = NULL, y = "Percentage", fill = "Arm") +
  theme_minimal()

dev.off()


#plot number of chr per sample
df_chr_per_sample <- segments_gains_class_re_re_MN %>%
  group_by(sample) %>%
  summarise(n_chr = n_distinct(chr), .groups = "drop") %>%
  mutate(
    chr_cat = case_when(
      n_chr == 1 ~ "1",
      n_chr == 2 ~ "2",
      n_chr > 2 ~ "3",
    ),
    chr_cat = factor(chr_cat, levels = c("3", "2", "1"))
  )

pdf("./data/out/raw_plots/reversine/per_sample_chr_proportions_reversine.pdf")

ggplot(df_chr_per_sample, aes(x = "rev", fill = chr_cat)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = NULL,
    y = "Percentage",
    fill = "# Chromosomes per sample"
  ) +
  theme_minimal()
dev.off()



