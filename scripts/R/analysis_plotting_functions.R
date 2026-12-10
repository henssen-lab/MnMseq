#functions to convert the results from segment_cell() and segment_cell_MN() into per haplotype heatmaps and for calling haplotype specific arm-level abberations

#helper function for make_cn_table()
#maps each segment into a common genomic space and elongates segments to fit this space
map_segments_to_genome <- function(sample_df,phase_df,cytotable_path){
  ##load all positions
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  phase_df <- phase_df %>%
    mutate(chr = factor(chr, levels = chr_levels))
  position_df <- phase_df[,c("chr","start","end","bin_id")]%>%
    arrange(chr, start) %>%
    mutate(global_idx = row_number())%>%
    group_by(chr) %>%
    mutate(chr_idx = row_number()) %>%
    ungroup()
  
  ##add arm annotation
  position_df <- data.frame(annotate_arms(position_df,cytotable_path))
  
  #map segment coordinates to all positions
  sample_df_mapped <- position_df %>%
    left_join(
      sample_df %>% select(bin_id, sequence_cov, hap1_cov, hap2_cov,segmentation_hap1,segmentation_hap2, segment_id_hap1, segment_id_hap2),
      by = "bin_id"
    ) 
  
  sample_df_mapped_segment_pos <- sample_df_mapped  %>%
    filter(!is.na(sequence_cov))%>%
    group_by(chr, segment_id_hap1) %>%
    mutate(
      seg_start_hap1 = min(global_idx),
      seg_end_hap1   = max(global_idx)
    ) %>%
    ungroup() %>%
    group_by(chr, segment_id_hap2) %>%
    mutate(
      seg_start_hap2 = min(global_idx),
      seg_end_hap2   = max(global_idx)
    ) %>%
    ungroup() %>% select(bin_id,seg_start_hap1,seg_end_hap1,seg_start_hap2,seg_end_hap2)
  
  sample_df_mapped <- sample_df_mapped  %>% left_join(
    sample_df_mapped_segment_pos %>% select(bin_id,seg_start_hap1,seg_end_hap1,seg_start_hap2,seg_end_hap2),
    by = "bin_id"
  ) 
  ##
  sample_df_mapped$segmentation_hap1_long <- NA
  sample_df_mapped$segmentation_hap2_long <- NA
  sample_df_mapped$segment_id_hap1_long <- NA
  sample_df_mapped$segment_id_hap2_long <- NA
  
  
  #extend segments for hap1
  for(segment in unique(na.omit(sample_df_mapped$segment_id_hap1))){
    segment_start_idx <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap1) & sample_df_mapped$segment_id_hap1 == segment,][1,]$seg_start_hap1
    segment_end_idx <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap1) & sample_df_mapped$segment_id_hap1 == segment,][1,]$seg_end_hap1
    sample_df_mapped[segment_start_idx:segment_end_idx,]$segment_id_hap1_long <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap1) & sample_df_mapped$segment_id_hap1 == segment,][1,]$segment_id_hap1
    sample_df_mapped[segment_start_idx:segment_end_idx,]$segmentation_hap1_long <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap1) & sample_df_mapped$segment_id_hap1 == segment,][1,]$segmentation_hap1
  }
  #extend segments for hap2
  for(segment in unique(na.omit(sample_df_mapped$segment_id_hap2))){
    segment_start_idx <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap2) & sample_df_mapped$segment_id_hap2 == segment,][1,]$seg_start_hap2
    segment_end_idx <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap2) & sample_df_mapped$segment_id_hap2 == segment,][1,]$seg_end_hap2
    sample_df_mapped[segment_start_idx:segment_end_idx,]$segment_id_hap2_long <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap2) & sample_df_mapped$segment_id_hap2 == segment,][1,]$segment_id_hap2
    sample_df_mapped[segment_start_idx:segment_end_idx,]$segmentation_hap2_long <- sample_df_mapped[!is.na(sample_df_mapped$segment_id_hap2) & sample_df_mapped$segment_id_hap2 == segment,][1,]$segmentation_hap2
  }
  
  return(sample_df_mapped)
  
}


#maps all samples into the same genomic space and prepares data for calling
#divides 4n samples by 2 so that <1 equals losses 1 equals neutral and >1 equals gains

#meta df must have at least a "Experiment_ID", "Sample" and "ploidy column
make_cn_table <- function(experiment_df, phase_df, meta, cytotable_path){
  meta <- meta[,c("Experiment_ID","Pair_ID","Unique_pair_ID","Sample","Class","ploidy","visual_qc","high_aneuploidy")]
  meta$unique_sample_id <- paste0(meta$Experiment_ID,"_",meta$Sample)
  
  ##initialize empty df
  #chr_empty_df_vec <- map_segments_to_genome(experiment_df[experiment_df$sample == unique(meta$unique_sample_id)[1],],phase_df) 
  empty_df_hap1 <- data.frame(matrix(nrow = length(phase_df$chr), ncol = 0))
  empty_df_hap2 <- data.frame(matrix(nrow = length(phase_df$chr), ncol = 0))
  empty_df_hap_comb <- data.frame(matrix(nrow = length(phase_df$chr), ncol = 0))
  
  for(sample in unique(meta$unique_sample_id)){
    print(sample)
    sample_meta <- meta[meta$unique_sample_id == sample,]
    sample_df <- map_segments_to_genome(experiment_df[experiment_df$sample == sample,],phase_df,cytotable_path)
    if(sample_meta$ploidy == "4n"){
      empty_df_hap1[[sample]]<- sample_df$segmentation_hap1_long / 2
      empty_df_hap2[[sample]]<- sample_df$segmentation_hap2_long / 2 
      empty_df_hap_comb[[sample]]<- sample_df$segmentation_hap1_long / 2 + sample_df$segmentation_hap2_long / 2
    }else{
      empty_df_hap1[[sample]]<- sample_df$segmentation_hap1_long
      empty_df_hap2[[sample]]<- sample_df$segmentation_hap2_long  
      empty_df_hap_comb[[sample]]<- sample_df$segmentation_hap1_long +sample_df$segmentation_hap2_long
    }
  }
  return(list(
    hap1 = empty_df_hap1,
    hap2 = empty_df_hap2,
    combined = empty_df_hap_comb, 
    chr_vec = phase_df$chr[order(match(phase_df$chr, c(paste0("chr", 1:22), "chrX")))]
  ))
}


#helper function to annotate bins into p q and centromeric
annotate_arms_cen <- function(df,cytotable_path){
  df <- df[order(df$chr, df$start), ]
  bins_gr <- GRanges(
    seqnames = df$chr,
    ranges   = IRanges(start = df$start, end = df$start)
  )
  
  centromere_table <- read.table(cytotable_path, sep = "\t")
  colnames(centromere_table) <- c("chrom","chromStart","chromEnd","name","gieStain")
  centromere_gr <- GRanges(
    seqnames = centromere_table$chrom,
    ranges   = IRanges(start = centromere_table$chromStart,
                       end   = centromere_table$chromEnd),
    name     = centromere_table$name
  )
  
  arm_anno_idx <- findOverlaps(bins_gr, centromere_gr, select = "first")
  df$arm <- substr(centromere_gr$name[arm_anno_idx], 1, 1)
  cent_ignore <- centromere_table[centromere_table$gieStain %in% c("acen"),]
  cent_ignore_gr <- GRanges(
    seqnames = cent_ignore$chrom,
    ranges   = IRanges(start = cent_ignore$chromStart,
                       end   = cent_ignore$chromEnd),
    name     = cent_ignore$gieStain
  )
  cen_anno_idx <-findOverlaps(bins_gr, cent_ignore_gr, select = "first")
  df$arm[!is.na(cen_anno_idx)] <- "acen"
  return(df)
}


#helper function for make_combined_haplotype_table()
make_arm_annotation_skeleton <- function(phase_df, cytotable_path){
  phase_df_ordered<- phase_df[, c("chr", "start", "end", "bin_id")] %>%
    mutate(chr = factor(chr, levels = c(paste0("chr", 1:22), "chrX"))) %>%
    arrange(chr, start)
  return(annotate_arms_cen(phase_df_ordered,cytotable_path))
}


#function to combine haplotype-specific tables into Haplotype1/2 tables. Concatenates haplotype tables for plotting combined heatmaps
make_combined_haplotype_table <- function(cn_tables, phase_df,cytotable_path){
  
  empty_df_hap_combined <- data.frame(matrix(nrow = length(phase_df$chr) * 2, ncol = 0))
  
  
  for(sample in colnames(cn_tables[["hap1"]])){
    position_df <- make_arm_annotation_skeleton(phase_df,cytotable_path)
    position_df$hap1 <- cn_tables[["hap1"]][,sample]
    position_df$hap2 <- cn_tables[["hap2"]][,sample]
    
    position_df_hap_mapped <- position_df %>%
      mutate(chr = factor(chr, levels = c(paste0("chr", 1:22), "chrX"))) %>%
      pivot_longer(
        cols = c(hap1, hap2),
        names_to  = "haplotype",
        values_to = "cn"
      ) %>%
      arrange(chr, haplotype, start)
    
    empty_df_hap_combined[[sample]]<- position_df_hap_mapped$cn
    
  }
  return(list(
    hap_combined = empty_df_hap_combined,
    bin_positions = data.frame(position_df_hap_mapped[,1:6])
  ))
  
}


#function to call arm level abberations
#calculates the percentage of per arm gains/losses
call_segment_abberations <- function(seg_tables, phase_df ,class = "PN",cytotable_path){
  
  #initiate table for segment calling
  segment_call_df <- data.frame(
    sample = character(),
    chr = character(),
    hap = character(),
    perc_p_gain = numeric(),
    perc_q_gain = numeric(),
    perc_p_loss = numeric(),
    perc_q_loss = numeric(),
    perc_p_neutral = numeric(),
    perc_q_neutral = numeric(),
    stringsAsFactors = FALSE
  )
  position_df <- make_arm_annotation_skeleton(phase_df,cytotable_path)
  
  if (class == "PN"){
    for (sample in colnames(seg_tables[["hap1"]])){
      position_df$hap1 <- seg_tables[["hap1"]][,sample]
      position_df$hap2 <- seg_tables[["hap2"]][,sample]
      for (chr in unique(position_df$chr)){
        for (hap in c("hap1","hap2")){
          #gain
          perc_p_gain <- dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]) & position_df[,hap] > 1, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]), ])[1]
          perc_q_gain <- dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]) & position_df[,hap] > 1, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]), ])[1]
          #loss
          perc_p_loss <- dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]) & position_df[,hap] < 1, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]), ])[1]
          perc_q_loss <- dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]) & position_df[,hap] < 1, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]), ])[1]
          #neutral
          perc_p_neutral <- dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]) & position_df[,hap] == 1, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]), ])[1]
          perc_q_neutral <- dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]) & position_df[,hap] == 1, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]), ])[1]
          
          segment_call_df <- rbind(segment_call_df, data.frame(sample = sample, chr = chr, hap = hap, perc_p_gain = perc_p_gain, perc_q_gain = perc_q_gain, perc_p_loss = perc_p_loss, perc_q_loss = perc_q_loss, perc_p_neutral = perc_p_neutral, perc_q_neutral = perc_q_neutral))
        }
      }
    }
  }
  if(class == "MN"){
    for (sample in colnames(seg_tables[["hap1"]])){
      position_df$hap1 <- seg_tables[["hap1"]][,sample]
      position_df$hap2 <- seg_tables[["hap2"]][,sample]
      for (chr in unique(position_df$chr)){
        for (hap in c("hap1","hap2")){
          #gain
          perc_p_gain <- dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]) & position_df[,hap] > 0, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]), ])[1]
          perc_q_gain <- dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]) & position_df[,hap] > 0, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]), ])[1]
          #loss
          #perc_p_loss <- dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]) & position_df[,hap] == 0, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]), ])[1]
          #perc_q_loss <- dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]) & position_df[,hap] == 0, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]), ])[1]
          perc_p_loss <- NaN
          perc_q_loss <- NaN
          #neutral
          #perc_p_neutral <- dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]) & position_df[,hap] == 0, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "p" & !is.na(position_df[,hap]), ])[1]
          #perc_q_neutral <- dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]) & position_df[,hap] == 0, ])[1]/dim(position_df[position_df$chr == chr & position_df$arm == "q" & !is.na(position_df[,hap]), ])[1]
          perc_p_neutral <- NaN 
          perc_q_neutral <- NaN 
          segment_call_df <- rbind(segment_call_df, data.frame(sample = sample, chr = chr, hap = hap, perc_p_gain = perc_p_gain, perc_q_gain = perc_q_gain, perc_p_loss = perc_p_loss, perc_q_loss = perc_q_loss, perc_p_neutral = perc_p_neutral, perc_q_neutral = perc_q_neutral))
        }
      }
    }
  }
  
  return(segment_call_df)
}

#takes the output from call_segment_abberations() and makes a df of single p/q abberations, also classifies into whole vs arm level gains/losses + focal events
#returns a df with single abberations for plotting
classify_segments <- function(df, class = "PN"){
  classify_table <- data.frame(
    sample = character(),
    chr = character(),
    hap = character(),
    call = character()
  )
  for (i in seq_len(nrow(df))) {
    sample <- df$sample[i] 
    chr <- df$chr[i] 
    hap <- df$hap[i] 
    
    p_gain <- df$perc_p_gain[i] 
    q_gain <- df$perc_q_gain[i]
    p_loss <- df$perc_p_loss[i]
    q_loss <- df$perc_q_loss[i]
    p_neutr <- df$perc_p_neutral[i]
    q_neutr <- df$perc_q_neutral[i]
    
    if (!is.na(p_gain) && !is.na(q_gain) &&
        p_gain >= 0.5 && q_gain >= 0.5) {
      
      classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "pq gain chromosome"))
      
      ## focal losses only
      if (!is.na(p_loss) && p_loss > 0 && p_loss < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p loss focal"))
      if (!is.na(q_loss) && q_loss > 0 && q_loss < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q loss focal"))
    } else if (!is.na(p_loss) && !is.na(q_loss) &&
               p_loss >= 0.5 && q_loss >= 0.5) {
      
      classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "pq loss chromosome"))
      ## focal gains only
      if (!is.na(p_gain) && p_gain > 0 && p_gain < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p gain focal"))
      if (!is.na(q_gain) && q_gain > 0 && q_gain < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q gain focal"))
    } else {
      
      ## neutral
      if (!is.na(p_neutr) && p_neutr == 1)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p neutral arm"))
      if (!is.na(q_neutr) && q_neutr == 1)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q neutral arm"))
      ## arm-level gain/loss
      if (!is.na(p_gain) && p_gain >= 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p gain arm"))
      if (!is.na(q_gain) && q_gain >= 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q gain arm"))
      if (!is.na(p_loss) && p_loss >= 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p loss arm"))
      if (!is.na(q_loss) && q_loss >= 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q loss arm"))
      ## focal events
      if (!is.na(p_gain) && p_gain > 0 && p_gain < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p gain focal"))
      if (!is.na(q_gain) && q_gain > 0 && q_gain < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q gain focal"))
      if (!is.na(p_loss) && p_loss > 0 && p_loss < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "p loss focal"))
      if (!is.na(q_loss) && q_loss > 0 && q_loss < 0.5)
        classify_table <- rbind(classify_table,data.frame(sample = sample, chr = chr, hap = hap, call = "q loss focal"))
    }
    
  }
  
  
  classify_table <- classify_table %>%
    mutate(
      arm = sapply(strsplit(as.character(call), " "), `[`, 1),
      status = sapply(strsplit(as.character(call), " "), `[`, 2),
      focal = sapply(strsplit(as.character(call), " "), `[`, 3)
    )
  classify_table <- classify_table[classify_table$status != "neutral",]
  focal_flag <- ifelse(classify_table$focal == "focal", "y", "n")
  classify_table$focal <- focal_flag
  if(class == "MN") classify_table$focal <- "n"
  
  
  
  
  return(classify_table[classify_table$status != "neutral",])
  
}

#not deprecated anymore (23/02/2026)
#this one only works for gins in MN, since they cannot have the neutral + loss case
#function to reclassify chrX chr10 translocation. scans through all samples containing chrX and chr10 abberations and merges them if necessary
reclassify_chrX_chr10_translocation_MN <- function(df){
  tranlocated_samples <- df %>%
    group_by(.data[["sample"]]) %>%
    summarise(
      has_chrX = any(
        .data[["chr"]] == "chrX" &
          .data[["hap"]] == "hap1" &
          .data[["arm"]] %in% c("q", "pq") &
          .data[["status"]] == "gain"
      ),
      has_chr10 = any(
        .data[["chr"]] == "chr10" &
          .data[["hap"]] == "hap2" &
          .data[["arm"]] == "q" &
          .data[["status"]] == "gain"
      ),
      has_chrX_loss = any(
        .data[["chr"]] == "chrX" &
          .data[["hap"]] == "hap1" &
          .data[["arm"]] %in% c("q", "pq") &
          .data[["status"]] == "loss"
      ),
      has_chr10_loss = any(
        .data[["chr"]] == "chr10" &
          .data[["hap"]] == "hap2" &
          .data[["arm"]] == "q" &
          .data[["status"]] == "loss"
      ),
      .groups = "drop"
    ) %>%
    filter(
      (has_chrX & has_chr10) |
        (has_chrX_loss & has_chr10_loss)
    ) %>%
    pull(.data[["sample"]])
  
  
  
  df2 <- df %>%
    mutate(
      .is_trans =
        .data[["sample"]] %in% tranlocated_samples &
        (
          (.data[["chr"]] == "chrX" &
             .data[["hap"]] == "hap1" &
             .data[["arm"]] %in% c("q", "pq")) |
            (.data[["chr"]] == "chr10" &
               .data[["hap"]] == "hap2" &
               .data[["arm"]] == "q")
        ),
      .is_chr10_partner = .is_trans & .data[["chr"]] == "chr10",
      chr = if_else(.is_trans, "chrX_10", .data[["chr"]]),
      hap = if_else(.is_trans, "hap1", .data[["hap"]])
    ) %>%
    filter(!.is_chr10_partner) %>%
    select(-.is_chr10_partner)
  
  df2$focal[df2$.is_trans] <- "n"
  
  return(df2)
}

#function to reclassify chrX chr10 translocation. scans through all samples containing chrX and chr10 abberations and merges them if necessary (this one includes chr10 neutral and chrX loss) for PN
reclassify_chrX_chr10_translocation <- function(df){
  
  #1 Detect translocated samples based on gain/loss
  tranlocated_samples <- df %>%
    group_by(.data[["sample"]]) %>%
    summarise(
      has_chrX = any(chr == "chrX" & hap == "hap1" & arm %in% c("q","pq") & status == "gain"),
      has_chr10 = any(chr == "chr10" & hap == "hap2" & arm == "q" & status == "gain"),
      has_chrX_loss = any(chr == "chrX" & hap == "hap1" & arm %in% c("q","pq") & status == "loss"),
      has_chr10_loss = any(chr == "chr10" & hap == "hap2" & arm == "q" & status == "loss"),
      .groups = "drop"
    ) %>%
    filter((has_chrX & has_chr10) | (has_chrX_loss & has_chr10_loss)) %>%
    pull(.data[["sample"]])
  
  #2 Add samples where chrX hap1 is lost and chr10 hap2 is absent
  chrX_loss_samples <- df %>%
    filter(chr == "chrX", hap == "hap1", arm %in% c("q","pq"), status == "loss") %>%
    pull(sample) %>% unique()
  
  chr10_hap2_missing <- df %>%
    filter(sample %in% chrX_loss_samples) %>%
    group_by(sample) %>%
    summarise(chr10_present = any(chr == "chr10" & hap == "hap2"), .groups = "drop") %>%
    filter(!chr10_present) %>%
    pull(sample)
  
  tranlocated_samples <- unique(c(tranlocated_samples, chr10_hap2_missing))
  
  #3 Mark translocations in the dataframe
  df2 <- df %>%
    mutate(
      .is_trans = sample %in% tranlocated_samples &
        ((chr == "chrX" & hap == "hap1" & arm %in% c("q","pq")) |
           (chr == "chr10" & hap == "hap2" & arm == "q")),
      .is_chr10_partner = .is_trans & chr == "chr10",
      chr = if_else(.is_trans, "chrX_10", chr),
      hap = if_else(.is_trans, "hap1", hap),
      focal = if_else(.is_trans, "n", focal)
    ) %>%
    filter(!.is_chr10_partner) %>%
    select(-.is_chr10_partner)
  
  return(df2)
}


#plot as barplot with haplotype annotation
plot_bar_plot_hap_anno <- function(df,exlude_vec = NULL,out_dir_plot = "",file_name_plot=""){
  
  n_samples <- length(unique(df$sample))
  segments_gains_loss_class <- df %>%
    mutate(
      gain = case_when(
        grepl("^p gain", call)  ~ "p",
        grepl("^q gain", call)  ~ "q",
        grepl("^pq gain", call) ~ "pq"
      ),
      loss = case_when(
        grepl("^p loss", call)  ~ "p",
        grepl("^q loss", call)  ~ "q",
        grepl("^pq loss", call) ~ "pq"
      )
    )
  segments_gains_loss_class_counts <- segments_gains_loss_class %>%
    count(chr, hap, gain,loss)
  
  
  segments_plot_df <- segments_gains_loss_class_counts %>%
    pivot_longer(
      cols = c(gain, loss),
      names_to = "type",
      values_to = "arm"
    ) %>%
    filter(!is.na(arm)) %>%          # keep only actual events
    mutate(
      value = if_else(type == "loss", -n, n),
      type  = factor(type, levels = c("loss", "gain")),
      arm   = factor(arm, levels = c("p", "q", "pq"))
    )
  
  segments_plot_df$arm <- factor(
    segments_plot_df$arm,
    levels = c("p", "q", "pq")
  )
  
  
  #width_arm <- 0.8  # wider main bar
  #width_hap <- width_arm / 8   # thin hap bar
  #offset_hap <- width_arm / 2 + width_hap / 2  # position hap right beside main
  
  
  width_arm  <- 0.4
  width_hap  <- 0.4
  offset_hap <- 0.4   # arm at x-0.2, hap at x+0.2
  
  
  plot_df <- segments_plot_df %>%
    mutate(
      chr_f = factor(chr, levels = c(paste0("chr", 1:22), "chrX", "chrX_10")),
      x_num = as.numeric(chr_f),
      x_arm = x_num - 0.2,
      x_hap = x_num + 0.2
    )
  label_df <- plot_df %>%
    group_by(x_arm) %>%
    summarise(
      total_pos = sum(value[value > 0], na.rm = TRUE),
      total_neg = sum(value[value < 0], na.rm = TRUE)
    )
  pdf(paste0(out_dir_plot,"/",file_name_plot,".pdf"), width = 10, height = 10)
  
  plot_df_hap_bar <- ggplot() +
    # ARM-colored bar (main)
    geom_col(
      data = plot_df,
      aes(x = x_arm, y = value / n_samples, fill = arm,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_arm
    ) +
    
    geom_col(
      data = plot_df,
      aes(x = x_hap, y = value / n_samples, fill = hap,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_hap
    ) +
    
    # Positive summed n label
    geom_text(
      data = label_df,
      aes(
        x = x_arm,
        y = total_pos / n_samples,
        label = total_pos
      ),
      vjust = -0.3,
      size = 3
    ) +
    
    # Negative summed n label
    geom_text(
      data = label_df,
      aes(
        x = x_arm,
        y = total_neg / n_samples,
        label = total_neg
      ),
      vjust = 1.2,
      size = 3
    ) +
    
    geom_hline(yintercept = 0, color = "black") +
    
    scale_x_continuous(
      breaks = 1:length(levels(plot_df$chr_f)),
      labels = levels(plot_df$chr_f)
    ) +
    scale_y_continuous(
      breaks = seq(
        floor(min(plot_df$value / n_samples)),
        ceiling(max(plot_df$value / n_samples)),
        by = 0.5
      )
    )+
    
    scale_fill_manual(
      values = c(
        p    = "#66c2a5",
        q    = "#fc8d62",
        pq   = "#8da0cb",
        hap1 = "grey50",
        hap2 = "grey30"
      )
    ) +
    
    theme_classic() +
    
    labs(
      x = "Chromosome",
      y = "Fraction of samples",
      fill = "Category"
    )
  print(plot_df_hap_bar)
  dev.off()
  
  ##plot the same, but filter out known abberations as supplied by the vector with format (chr,arm[p,q,pq],status[gain,loss],haplotype[hap1,hap2])
  if (!is.null(exlude_vec)) {
    
    stopifnot(length(exlude_vec) %% 4 == 0)
    
    exclude_keys <- apply(
      matrix(exlude_vec, ncol = 4, byrow = TRUE),
      1,
      paste,
      collapse = "_"
    )
    
    df <- df[
      !paste0(df$chr, "_", df$arm, "_", df$status, "_", df$hap) %in% exclude_keys,
    ]
  }
  
  segments_gains_loss_class <- df %>%
    mutate(
      gain = case_when(
        grepl("^p gain", call)  ~ "p",
        grepl("^q gain", call)  ~ "q",
        grepl("^pq gain", call) ~ "pq"
      ),
      loss = case_when(
        grepl("^p loss", call)  ~ "p",
        grepl("^q loss", call)  ~ "q",
        grepl("^pq loss", call) ~ "pq"
      )
    )
  segments_gains_loss_class_counts <- segments_gains_loss_class %>%
    count(chr, hap, gain,loss)
  
  
  segments_plot_df <- segments_gains_loss_class_counts %>%
    pivot_longer(
      cols = c(gain, loss),
      names_to = "type",
      values_to = "arm"
    ) %>%
    filter(!is.na(arm)) %>%          # keep only actual events
    mutate(
      value = if_else(type == "loss", -n, n),
      type  = factor(type, levels = c("loss", "gain")),
      arm   = factor(arm, levels = c("p", "q", "pq"))
    )
  
  segments_plot_df$arm <- factor(
    segments_plot_df$arm,
    levels = c("p", "q", "pq")
  )
  
  
  
  plot_df <- segments_plot_df %>%
    mutate(
      chr_f = factor(chr, levels = c(paste0("chr", 1:22), "chrX", "chrX_10")),
      x_num = as.numeric(chr_f),
      x_arm = x_num - 0.2,
      x_hap = x_num + 0.2
    )
  label_df <- plot_df %>%
    group_by(x_arm) %>%
    summarise(
      total_pos = sum(value[value > 0], na.rm = TRUE),
      total_neg = sum(value[value < 0], na.rm = TRUE)
    )
  pdf(paste0(out_dir_plot,"/",file_name_plot,"_filtered.pdf"), width = 10, height = 10)
  
  plot_df_hap_bar <- ggplot() +
    # ARM-colored bar (main)
    geom_col(
      data = plot_df,
      aes(x = x_arm, y = value / n_samples, fill = arm,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_arm
    ) +
    
    geom_col(
      data = plot_df,
      aes(x = x_hap, y = value / n_samples, fill = hap,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_hap
    ) +
    
    # Positive summed n label
    geom_text(
      data = label_df,
      aes(
        x = x_arm,
        y = total_pos / n_samples,
        label = total_pos
      ),
      vjust = -0.3,
      size = 3
    ) +
    
    # Negative summed n label
    geom_text(
      data = label_df,
      aes(
        x = x_arm,
        y = total_neg / n_samples,
        label = total_neg
      ),
      vjust = 1.2,
      size = 3
    ) +
    
    geom_hline(yintercept = 0, color = "black") +
    
    scale_x_continuous(
      breaks = 1:length(levels(plot_df$chr_f)),
      labels = levels(plot_df$chr_f)
    ) +
    scale_y_continuous(
      breaks = seq(
        floor(min(plot_df$value / n_samples)),
        ceiling(max(plot_df$value / n_samples)),
        by = 0.05
      )
    )+
    
    scale_fill_manual(
      values = c(
        p    = "#66c2a5",
        q    = "#fc8d62",
        pq   = "#8da0cb",
        hap1 = "grey50",
        hap2 = "grey30"
      )
    ) +
    
    theme_classic() +
    
    labs(
      x = "Chromosome",
      y = "Fraction of samples",
      fill = "Category"
    )
  print(plot_df_hap_bar)
  dev.off()
  return(plot_df) #return filtered
}


#plots heatmap of gain loss events seperated by haplotype
plot_heat_map_hap <- function(cntable_haps, outfile, class = "PN"){
  hap1_df <- t(cntable_haps$hap1)
  hap2_df <- t(cntable_haps$hap2)
  colnames(hap1_df) <- paste0(cntable_haps$chr_vec, "_hap1") #add hap
  colnames(hap2_df) <- paste0(cntable_haps$chr_vec, "_hap2")
  combined_hap <- cbind(hap1_df,hap2_df)
  
  #reorder so that the columns are chr1hap1 chr1hap1 chr1hap2 chr1hap2 chr2hap1 ...
  n <- ncol(hap1_df)
  chr_factor <- factor(cntable_haps$chr_vec,
                       levels = unique(cntable_haps$chr_vec))
  
  hap1_idx <- split(seq_len(n), chr_factor)
  hap2_idx <- lapply(hap1_idx, function(x) x + n)
  hap_order <- unlist(Map(c, hap1_idx, hap2_idx), use.names = FALSE)
  combined_hap_ordered <- combined_hap[, hap_order]
  
  str(dim(combined_hap_ordered)[1])
  
  #make a gap between every chr for plotting as heatmap
  chr_hm <- sub("_(hap1|hap2)", "", colnames(combined_hap_ordered))
  hap_hm <- sub(".*_(hap1|hap2)", "\\1", colnames(combined_hap_ordered))
  
  chr_hm <- factor(chr_hm, levels = unique(chr_hm))
  
  n_chr <- length(unique(chr_hm))
  n_slices <- n_chr * 2          # hap1 + hap2 per chromosome
  n_gaps <- n_slices - 1
  
  #Pattern: 0mm between hap1/hap2, 4mm between chromosomes
  gap_vec <- rep(unit(c(0.0, 0.5), "mm"), length.out = n_gaps)
  
  #top annotation
  ha <- HeatmapAnnotation(
    Haplotype = hap_hm,
    col = list(Haplotype = c("hap1" = "gray80", "hap2" = "gray50")),
    annotation_height = unit(2, "mm")
  )
  
  if(class == "PN"){
    #now convert to gain/loss
    combined_hap_ordered[combined_hap_ordered > 1] <- 2
    combined_hap_ordered[combined_hap_ordered < 1] <- 0
    combined_hap_ordered[is.na(combined_hap_ordered)] <- 1
    colour_vec <- c("0" = "blue","1" = "white","2" = "red")
  }
  if(class == "MN"){
    #now convert to gain
    combined_hap_ordered[combined_hap_ordered > 0] <- 1
    combined_hap_ordered[is.na(combined_hap_ordered)] <- 0
    combined_hap_ordered <- combined_hap_ordered + 1
    colour_vec <- c("0" = "blue","1" = "white","2" = "red")
  }
  
  
  
  #plot using complexheatmaps
  pdf(outfile)
  hm_hap_df <- Heatmap(
    combined_hap_ordered,
    name = paste0("n=",(dim(combined_hap_ordered)[1])),
    
    column_split = data.frame(
      chr = chr_hm,
      hap = hap_hm
    ),
    top_annotation = ha,
    col = colour_vec,
    cluster_columns = FALSE,
    cluster_rows = T,
    show_row_dend = F,
    show_column_names = FALSE,
    show_row_names = TRUE,
    border = T,
    use_raster = T,
    #  raster_device = "CairoPNG",
    raster_quality = 20,
    column_gap = gap_vec
  )
  #draw(hm_hap_df)
  hm_drawn <- draw(hm_hap_df)
  row_order_vec <- row_order(hm_drawn)
  dev.off()
  return(list(
    combined_hap_ordered = combined_hap_ordered,
    heatmap = hm_drawn,
    row_order = row_order_vec))
}

reclassify_acrocentric <- function(class_df, acro = c("chr13","chr14","chr15","chr21","chr22")){
  idx <- class_df$chr %in% acro & class_df$focal == "n" & class_df$status %in% c("gain","loss")
  class_df$call[idx] <- paste0("pq ", class_df$status[idx], " chromosome")
  class_df$arm[idx]  <- "pq"
  return(class_df)
}

clean_up_focal_events <- function(segment_abb_table,CN_table,phase_df, cytotable_path){
  hap_df <- CN_table
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  arm_anno_vec <- phase_df[, c("chr","start","end","bin_id")] %>%
    mutate(chr = factor(chr, levels = chr_levels)) %>%
    arrange(chr, start)
  arm_anno_vec <- data.frame(annotate_arms(arm_anno_vec, cytotable_path))
  
  #prepare data (adds arm and chr annotation)
  hap1_df <- hap_df$hap1
  hap1_df$chr <- hap_df$chr_vec
  hap1_df$arm <- arm_anno_vec$arm
  
  hap2_df <- hap_df$hap2
  hap2_df$chr <- hap_df$chr_vec
  hap2_df$arm <- arm_anno_vec$arm
  
  segment_abb_table$focal_single <- sapply(strsplit(segment_abb_table$call, " "), `[`, 3)
  
  #get a subset of focal events, which are localiszed on chromosome arms without any other abberation
  focal_kept <- segment_abb_table %>%
    group_by(sample, chr, hap, arm) %>%
    filter(!any(focal == "n")) %>%
    ungroup()
  focal_kept <- data.frame(focal_kept)
  #replace all focal events with a neutral state
  for (i in 1:dim(focal_kept)[1]){
    print(focal_kept[i,])
    if(focal_kept[i,]$hap == "hap1"){
      idx <- hap1_df$chr == focal_kept[i,]$chr & hap1_df$arm == focal_kept[i,]$arm
      col <- focal_kept[i,]$sample
      
      hap1_df[idx & !is.na(hap1_df[[col]]), col] <- 1
    }
    if(focal_kept[i,]$hap == "hap2"){
      idx <- hap2_df$chr == focal_kept[i,]$chr & hap2_df$arm == focal_kept[i,]$arm
      col <- focal_kept[i,]$sample
      
      hap2_df[idx & !is.na(hap2_df[[col]]), col] <- 1
    }
  }
  #return cleaned up table
  hap1_df <- hap1_df[, !colnames(hap1_df) %in% c("chr", "arm")]
  hap2_df <- hap2_df[, !colnames(hap2_df) %in% c("chr", "arm")]
  
  hap_df_cleaned <- list()
  hap_df_cleaned$hap1 <-  hap1_df
  hap_df_cleaned$hap2 <-  hap2_df
  hap_df_cleaned$combined <-  hap1_df + hap2_df
  hap_df_cleaned$chr_vec <- hap_df$chr_vec
  
  return(hap_df_cleaned)
}


plot_hap_fraction_stacked <- function(df,
                                      exclude_vec    = NULL,
                                      out_dir_plot   = "",
                                      file_name_plot = "hap_fraction",
                                      chr_levels     = c(paste0("chr", 1:22), "chrX", "chrX_10"),
                                      hap_levels     = c("hap1", "hap2"),
                                      hap_colours    = c(hap1 = "#4575b4", hap2 = "#d73027"),
                                      single_pdf     = FALSE) {
  
  ## ---- optional exclusion of known aberrations (same logic as the bar plot fn)
  if (!is.null(exclude_vec)) {
    stopifnot(length(exclude_vec) %% 4 == 0)
    exclude_keys <- apply(
      matrix(exclude_vec, ncol = 4, byrow = TRUE),
      1, paste, collapse = "_"
    )
    df <- df[
      !paste0(df$chr, "_", df$arm, "_", df$status, "_", df$hap) %in% exclude_keys,
    ]
  }
  
  ## ---- one row per event, labelled gain / loss (same regexes as before)
  events <- df %>%
    mutate(
      gain = case_when(
        grepl("^p gain",  call) ~ "p",
        grepl("^q gain",  call) ~ "q",
        grepl("^pq gain", call) ~ "pq"
      ),
      loss = case_when(
        grepl("^p loss",  call) ~ "p",
        grepl("^q loss",  call) ~ "q",
        grepl("^pq loss", call) ~ "pq"
      )
    ) %>%
    pivot_longer(
      cols      = c(gain, loss),
      names_to  = "type",
      values_to = "arm_call"
    ) %>%
    filter(!is.na(arm_call)) %>%
    mutate(
      chr_f = factor(chr, levels = chr_levels),
      hap   = factor(hap, levels = hap_levels)
    )
  
  ## ---- helper: counts -> within-chromosome fractions -> plot
  make_hap_plot <- function(dat, plot_title) {
    
    counts <- dat %>%
      count(chr_f, hap, .drop = FALSE) %>%
      group_by(chr_f) %>%
      mutate(
        total = sum(n),
        frac  = if_else(total > 0, n / total, NA_real_)
      ) %>%
      ungroup() %>%
      filter(total > 0)                       # chromosomes without events
    
    totals <- counts %>% distinct(chr_f, total)
    
    ggplot(counts, aes(x = chr_f, y = frac, fill = hap)) +
      geom_col(position = "stack", width = 0.7) +
      
      # n per haplotype inside the bar
      geom_text(
        aes(label = if_else(n > 0, as.character(n), "")),
        position = position_stack(vjust = 0.5),
        size = 3, colour = "white"
      ) +
      
      # total n on top of the bar
      geom_text(
        data = totals,
        aes(x = chr_f, y = 1.02, label = paste0("n=", total)),
        inherit.aes = FALSE, size = 2.5, vjust = 0
      ) +
      
      geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey30") +
      
      scale_x_discrete(drop = FALSE) +        # keep all chromosomes on the axis
      scale_y_continuous(
        breaks = seq(0, 1, 0.25),
        labels = function(x) paste0(x * 100, "%"),
        expand = expansion(mult = c(0, 0.08))
      ) +
      scale_fill_manual(values = hap_colours, drop = FALSE) +
      
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(
        x     = "Chromosome",
        y     = "Fraction of events",
        fill  = "Haplotype",
        title = plot_title
      )
  }
  
  plots <- list(
    gains    = make_hap_plot(filter(events, type == "gain"), "Gains only"),
    losses   = make_hap_plot(filter(events, type == "loss"), "Losses only"),
    combined = make_hap_plot(events,                         "Gains + losses")
  )
  
  ## ---- write pdfs
  if (single_pdf) {
    pdf(file.path(out_dir_plot, paste0(file_name_plot, ".pdf")),
        width = 10, height = 6)
    for (p in plots) print(p)
    dev.off()
  } else {
    for (nm in names(plots)) {
      pdf(file.path(out_dir_plot, paste0(file_name_plot, "_", nm, ".pdf")),
          width = 10, height = 6)
      print(plots[[nm]])
      dev.off()
    }
  }
}

