###############################################################################
###############################################################################
##Analysis Cas9
###############################################################################
###############################################################################


setwd("/Users/robinxu/Documents/Projects/MNMseq/manuscript/manuscript/github/MnMseq")
meta <- read.csv("./data/meta_all_plates.txt", sep="\t", header = T) 
meta <- fread("./data/meta_all_plates.txt", select = 1:17)

meta_PN <- meta[meta$Experiment_ID %in% c("Cas9_E1","Cas9_E2") & meta$visual_qc == "pass" & meta$Class == "PN" & meta$high_aneuploidy == "n" & meta$Filter_pass == "y", ]
meta_MN <- meta[meta$Experiment_ID %in% c("Cas9_E1","Cas9_E2") & meta$visual_qc == "pass" & meta$Class == "MN", ]
meta_paired <- meta[meta$Experiment_ID %in% c("Cas9_E1","Cas9_E2") & meta$visual_qc == "pass" & meta$high_aneuploidy == "n" & meta$Filter_pass == "y" & meta$paired == "y", ]

#read in both tables from process_CN_cas9.R
master_tableE1 <- read.csv("./data/out/CN_profiles/cas9_E1_ploidy_corrected/cas9_E1_ploidy_corrected.txt", sep="\t", header = T) 
master_tableE2 <- read.csv("./data/out/CN_profiles/cas9_E2_ploidy_corrected/cas9_E2_ploidy_corrected.txt", sep="\t", header = T) 
cas9_all_samples <- rbind(master_tableE1,master_tableE2)
rm(master_tableE1)
rm(master_tableE2)

#analysis for all PN passing QC
#1 make CN table
PN_cas9 <- make_cn_table(cas9_all_samples, phase_df ,meta_PN,"./data/static/cytoBand.txt") 
#2 call abberations
segments_cn_abb_PN <- call_segment_abberations(PN_cas9,phase_df,"PN","./data/static/cytoBand.txt")
#3 classify them by event
segments_cn_abb_class_PN <- classify_segments(segments_cn_abb_PN,"PN")
#4 reclassify chrX 10 transloaction events
segments_gains_class_re_PN <- reclassify_chrX_chr10_translocation(segments_cn_abb_class_PN)
#4.5 reclassify acrocentric chromosomes to whole chromosome loss/gain
segments_gains_class_re_re_PN <- reclassify_acrocentric(segments_gains_class_re_PN)
#5 plot barplot (exclude focal events)
plot_bar_plot_hap_anno(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/cas9/","PN_cas9_bar")
plot_bar_plot_hap_anno_aneuploidy(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/cas9/","PN_cas9_bar")
plot_aneuploidy_bar(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")), "./data/out/raw_plots/cas9/","PN_cas9_bar_aneuploidy")
plot_hap_fraction_stacked(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$focal == "n",],c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2")),"./data/out/raw_plots/cas9/")

#6 plot heatmap
plot_heat_map_hap(PN_cas9,"./data/out/raw_plots/cas9/PN_cas9_hm.pdf")





######

#analysis for all MN passing QC
#1 make CN table
MN_cas9 <- make_cn_table(cas9_all_samples, phase_df ,meta_MN,"./data/static/cytoBand.txt")
#2 call abberations
segments_cn_abb_MN <- call_segment_abberations(MN_cas9,phase_df, "MN","./data/static/cytoBand.txt")
#3 classify them by event
segments_cn_abb_class_MN <- classify_segments(segments_cn_abb_MN,"MN")
#4 reclassify chrX 10 transloaction events
segments_gains_class_re_MN <- reclassify_chrX_chr10_translocation_MN(segments_cn_abb_class_MN)
#4.5 reclassify acrocentric
segments_gains_class_re_re_MN <- reclassify_acrocentric(segments_gains_class_re_MN)

#5 plot barplot (exclude focal events)
plot_bar_plot_hap_anno(segments_gains_class_re_re_MN,NULL,"./data/out/raw_plots/cas9/","MN_cas9_bar")
plot_bar_plot_hap_anno_aneuploidy(segments_gains_class_re_re_MN,NULL,"./data/out/raw_plots/cas9/","MN_cas9_bar", MN = T)
plot_hap_fraction_stacked(segments_gains_class_re_re_MN,NULL,"./data/out/raw_plots/cas9/")

#6 plot heatmap
plot_heat_map_hap(MN_cas9,"./data/out/raw_plots/cas9/MN_cas9_hm.pdf", class = "MN")

######






#analysis for all PN/MN pairs passing QC
#1. only run it for PN (to get the order from hclust)
PN_paired_cas9 <- make_cn_table(cas9_all_samples, phase_df ,meta_paired[meta_paired$Class == "PN",],"./data/static/cytoBand.txt") 
PN_paired_cas9_hm <- plot_heat_map_hap(PN_paired_cas9,"./data/out/raw_plots/cas9/PN_paired_cas9_hm.pdf", class = "PN")


#MN
MN_paired_cas9 <- make_cn_table(cas9_all_samples, phase_df ,meta_paired[meta_paired$Class == "MN",],"./data/static/cytoBand.txt") 
MN_paired_cas9_hm <- plot_heat_map_hap(MN_paired_cas9,"./data/out/raw_plots/cas9/MN_paired_cas9_hm.pdf", class = "MN")


#plot joint heatmap
#row order from hclust (PN)
PN_pair_order <- rownames(PN_paired_cas9_hm$combined_hap_ordered)[PN_paired_cas9_hm$row_order]
#split MN and PN and bring mn into the correspnding order
pn_pair_df <- meta_paired[meta_paired$Class == "PN", ]
mn_pair_df <- meta_paired[meta_paired$Class == "MN", ]
pn_pair_ordered_df <- pn_pair_df[match(PN_pair_order, pn_pair_df$Experiment_sample_id), ]
MN_pair_order <- mn_pair_df[match(pn_pair_ordered_df$Unique_pair_ID, mn_pair_df$Unique_pair_ID), "Experiment_sample_id"]

paired_cas9_final_order <- as.vector(rbind(PN_pair_order, MN_pair_order$Experiment_sample_id))

#now construct the heatmap
paired_df_hm <- rbind(PN_paired_cas9_hm$combined_hap_ordered,MN_paired_cas9_hm$combined_hap_ordered)

paired_df_hm[paired_cas9_final_order,]

####HM
#make a gap between every chr for plotting as heatmap
chr_hm <- sub("_(hap1|hap2)", "", colnames(paired_df_hm[paired_cas9_final_order,]))
hap_hm <- sub(".*_(hap1|hap2)", "\\1", colnames(paired_df_hm[paired_cas9_final_order,]))

chr_hm <- factor(chr_hm, levels = unique(chr_hm))

n_chr <- length(unique(chr_hm))
n_slices <- n_chr * 2          # hap1 + hap2 per chromosome
n_gaps <- n_slices - 1

#row annotation
row_type <- rep(c("PN","MN"), length.out = nrow(paired_df_hm[paired_cas9_final_order,]))
row_ha <- rowAnnotation(
  Class = row_type,
  col = list(Class = c("PN" = "steelblue", "MN" = "orange")),
  annotation_width = unit(3, "mm")
)
pair_id_plit_vec <- rep(seq_len(nrow(paired_df_hm[paired_cas9_final_order,])/2), each = 2)

#Pattern: 0mm between hap1/hap2, 4mm between chromosomes
gap_vec <- rep(unit(c(0.0, 0.5), "mm"), length.out = n_gaps)

#top annotation
ha <- HeatmapAnnotation(
  Haplotype = hap_hm,
  col = list(Haplotype = c("hap1" = "gray80", "hap2" = "gray50")),
  annotation_height = unit(2, "mm")
)

pdf("./data/out/raw_plots/cas9/paired_HM.pdf")
Heatmap(
  paired_df_hm[paired_cas9_final_order,],
  name = paste0("n=",(dim(paired_df_hm[paired_cas9_final_order,])[1])),
  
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



#plot pie plots

#plot the percentage of 5q in MN as 5q / n samples
n_samples_mn <- length(unique(segments_gains_class_re_re_MN$sample))
n_samples_mn_5q <- dim(segments_gains_class_re_MN[segments_gains_class_re_re_MN$chr == "chr5" & segments_gains_class_re_re_MN$arm == "q",])[1]
perc_5q <- n_samples_mn_5q/n_samples_mn
perc_non_5q <- 1-perc_5q

perc_MN_5q <- data.frame(
  chr = c("5q", "non"),
  percentage = c(perc_5q, perc_non_5q)  
)

pdf("./data/out/raw_plots/cas9/MN_5q_perc.pdf")

ggplot(perc_MN_5q, aes(x = "", y = percentage, fill = chr)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  labs(fill = "chr") + ggtitle(paste("5q:",perc_5q,"non 5q:",perc_non_5q))
dev.off()

#plot the percentage of 5q loss in PN as 5q loss / n samples
n_samples_pn <- length(unique(segments_gains_class_re_re_PN$sample))
n_samples_pn_5q <- dim(segments_gains_class_re_re_PN[segments_gains_class_re_re_PN$chr == "chr5" & segments_gains_class_re_re_PN$arm == "q"& segments_gains_class_re_re_PN$status == "loss",])[1]
perc_5q_loss <- n_samples_pn_5q/n_samples_pn
perc_non_5q_loss <- 1-perc_5q_loss


perc_PN_5q <- data.frame(
  chr = c("5q loss", "non"),
  percentage = c(perc_5q_loss, perc_non_5q_loss)  
)
pdf("./data/out/raw_plots/cas9/PN_5q_perc.pdf")

ggplot(perc_PN_5q, aes(x = "", y = percentage, fill = chr)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  labs(fill = "chr") + ggtitle(paste("5q loss:",perc_5q_loss,"non:",perc_non_5q_loss))
dev.off()


#plot the percentage of paired outcomes
42/49 #MN 5q gain + PN Loss
6/49 #MN 5q gain + PN neutral
1/49  #MN 5q neutral + PN loss
1/49  #MN 5q neutral + PN gain

perc_pair_outcomes_5q <- data.frame(
  chr = c("5q gain + PN Loss", "5q gain + PN neutral", "MN 5q neutral + PN loss"),
  percentage = c(41/49, 7/49, 1/49)  
)
pdf("./data/out/raw_plots/cas9/PN_MN_paired_outcomes.pdf")

ggplot(perc_pair_outcomes_5q, aes(x = "", y = percentage, fill = chr)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  labs(fill = "chr") + ggtitle(paste("5q gain + PN Loss:",41/49,"5q gain + PN neutral:",7/49,"MN 5q neutral + PN loss:", 1/49))
dev.off()



##plot concordances

cas9_concordance <- make_concordance_table(meta_paired[meta_paired$Class == "PN",],meta_paired[meta_paired$Class == "MN",],segments_gains_class_re_re_PN,segments_gains_class_re_re_MN,c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2"))) #remove one pair of the triplet case
res_cas9 <- plot_event_concordance(cas9_concordance,"./data/out/raw_plots/cas9/concordance/")


