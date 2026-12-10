####################
##functions for single cell segmentation in MnMseq data
####################
library(BSgenome.Hsapiens.UCSC.hg38)
library(rtracklayer)
library(DNAcopy)
library(data.table)
library(lsa)
library(circlize)  
library(ComplexHeatmap)
library(ggplot2)
library(dplyr)
library(circlize)
library(grid) 
library(gridExtra)
library(HMMcopy)
library(patchwork)
library(tidyr)

#loads file
prepare_data <- function(path){
  file_phase <- path # "/Volumes/Robin_Xu_APFS/all_data_mnm/MPS1_Cas9/sorted_A5386_B2_H10_S374_dedup.500kb.phasing"
  phase_df_raw <- read.csv(file_phase, header = T,sep = "\t")
  #filter non-canonical chromosomes
  phase_df_canonical <- phase_df_raw[phase_df_raw$chr %in% c(paste0("chr",1:22), "chrX"),]
  phase_df_canonical$bin_id <- paste0(phase_df_canonical$chr , "_", phase_df_canonical$start)
  #remove second to last bin of each chromosome (exceeds chromosome length)
  phase_df_canonical_cleaned <- phase_df_canonical %>%
    group_by(chr) %>%
    dplyr::slice(- (n() - 1)) %>%
    ungroup()
  phase_df <- data.frame(phase_df_canonical_cleaned)
  return(phase_df)
}

#only run on one sample; get GC content per bin for normalzing before segmentation; also retrieves telomere and centromere positions to ignore
get_gc_vector <- function(input_df, cytoband_table_path, gap_table_path, additional_bed_path){
  # Import centromere and telomere annotation from UCSC tables (without header:https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ )
  chr_sizes <- seqlengths(Hsapiens)
  cytoband_table <- read.table(cytoband_table_path,header = F, sep = "\t")
  cent_ignore <- cytoband_table[cytoband_table$V5 %in% c("acen"),][,1:3]
  colnames(cent_ignore) <- c("chr","start","end")
  gap_table <- read.table(gap_table_path,header = F, sep = "\t")
  telomere_ignore <- gap_table[gap_table$V8 %in% c("telomere","short_arm","heterochromatin"),][,2:4]
  colnames(telomere_ignore) <- c("chr","start","end")
  if (additional_bed_path == ""){
    ignore_regions <- rbind(cent_ignore,telomere_ignore)
  } else {
    add_bed <- read.table(additional_bed_path ,header = F, sep = "\t")
    colnames(add_bed) <- c("chr","start","end")
    ignore_regions <- rbind(cent_ignore,telomere_ignore,add_bed)
    
  }
  
  #load data
  per_bin_means_df <- input_df
  #subset autosomes + chrX+chrY
  autosomes <- paste0("chr",c(1:22))
  sex_chrom <- paste0("chr",c("X","Y"))
  
  per_bin_means_df <- per_bin_means_df[per_bin_means_df$chr %in% c(autosomes,sex_chrom),]
  #get GC_vector
  per_bin_means_df$gc <- NA
  #add gc perc per bin
  for (i in 1:dim(per_bin_means_df)[1]){
    #print(paste0(i/dim(per_bin_means_df)[1]*100,"%"))
    current_bin <- per_bin_means_df[i,]
    binsize <- current_bin$end - current_bin$start
    #check if chr in chromsize
    if (current_bin$end <= chr_sizes[current_bin$chr]){per_bin_means_df[i,]$gc <- (letterFrequency(Views(Hsapiens, GRanges(seqnames = per_bin_means_df[i,]$chr, ranges = IRanges(start = per_bin_means_df[i,]$start + 1, end = per_bin_means_df[i,]$end +1 ))), "GC") / (binsize-letterFrequency(Views(Hsapiens, GRanges(seqnames = per_bin_means_df[i,]$chr, ranges = IRanges(start = per_bin_means_df[i,]$start + 1, end = per_bin_means_df[i,]$end +1 ))), "N")))}
  }
  
  gc_vec <- per_bin_means_df$gc
  return(list(gc_vec,ignore_regions))
  
  
}

##################
#only run on one sample; get GC content per bin for normalzing before segmentation


gc_correction <- function(df, gc_vec, exclude_regions){
  
  per_bin_means_df <- df
  #GC correction and filtering
  autosomes <- paste0("chr",c(1:22))
  sex_chrom <- paste0("chr",c("X","Y"))
  
  per_bin_means_df <- per_bin_means_df[per_bin_means_df$chr %in% c(autosomes,sex_chrom),]
  per_bin_means_df$gc <- gc_vec
  #remove telomeric and centromeric regions
  ignore_regions_sample <- unique(queryHits(findOverlaps(GRanges(per_bin_means_df),GRanges(exclude_regions))))
  
  per_bin_means_df_subset_telcen_filtered <- per_bin_means_df[-ignore_regions_sample,] #subset for regions not centromeric or telomeric
  per_bin_means_df_subset_telcen_filtered <- per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$log2_mean_cov != -Inf,] #subset for rows with counts
  per_bin_means_df_subset_telcen_filtered <- per_bin_means_df_subset_telcen_filtered[complete.cases(per_bin_means_df_subset_telcen_filtered), ] #remove rows with NA
  
  #GC correction (LOESS)
  
  loess_model <- loess(log2_mean_cov ~ gc, data = per_bin_means_df_subset_telcen_filtered, span = 0.5)
  per_bin_means_df_subset_telcen_filtered$gc_bias <- predict(loess_model, per_bin_means_df_subset_telcen_filtered$gc)
  per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected <- per_bin_means_df_subset_telcen_filtered$log2_mean_cov - per_bin_means_df_subset_telcen_filtered$gc_bias
  
  #median centering for corrected values (compute median only for autosomes)
  autosmome_median_corrected <- median(per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$chr %in% autosomes,]$log2_mean_cov_corrected)
  per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected_centered <- per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected - autosmome_median_corrected
  #median centering for raw values (compute median only for autosomes)
  autosmome_median_raw <- median(per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$chr %in% autosomes,]$log2_mean_cov)
  per_bin_means_df_subset_telcen_filtered$log2_mean_cov_raw_centered <- per_bin_means_df_subset_telcen_filtered$log2_mean_cov - autosmome_median_raw
  per_bin_means_df_subset_telcen_filtered$sequence_cov <- 2^per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected_centered
  return(per_bin_means_df_subset_telcen_filtered)
}

gc_correction_aneuploid <- function(df, gc_vec, exclude_regions){
  
  per_bin_means_df <- df
  #GC correction and filtering
  autosomes <- paste0("chr",c(1:22))
  sex_chrom <- paste0("chr",c("X","Y"))
  
  per_bin_means_df <- per_bin_means_df[per_bin_means_df$chr %in% c(autosomes,sex_chrom),]
  per_bin_means_df$gc <- gc_vec
  #remove telomeric and centromeric regions
  ignore_regions_sample <- unique(queryHits(findOverlaps(GRanges(per_bin_means_df),GRanges(exclude_regions))))
  
  per_bin_means_df_subset_telcen_filtered <- per_bin_means_df[-ignore_regions_sample,] #subset for regions not centromeric or telomeric
  per_bin_means_df_subset_telcen_filtered <- per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$log2_mean_cov != -Inf,] #subset for rows with counts
  per_bin_means_df_subset_telcen_filtered <- per_bin_means_df_subset_telcen_filtered[complete.cases(per_bin_means_df_subset_telcen_filtered), ] #remove rows with NA
  
  #GC correction (LOESS)
  
  loess_model <- loess(log2_mean_cov ~ gc, data = per_bin_means_df_subset_telcen_filtered, span = 0.5)
  per_bin_means_df_subset_telcen_filtered$gc_bias <- predict(loess_model, per_bin_means_df_subset_telcen_filtered$gc)
  per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected <- per_bin_means_df_subset_telcen_filtered$log2_mean_cov - per_bin_means_df_subset_telcen_filtered$gc_bias
  
  #median centering for corrected values (compute median only for autosomes) - at high levels of aneuploidy (shift from newar 2n): compute median only for chromsomes with haplotype proportions around 0.5
  autosomes_normal <- c()
  for(chr in unique(per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$chr %in% autosomes,]$chr)){
    hap_prop_median <- median(per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$chr == chr,]$hap1_proportion)
    if(hap_prop_median > 0.4 & hap_prop_median < 0.6){
      autosomes_normal <- c(autosomes_normal,chr)
    }
  }
  
  autosmome_median_corrected <- median(per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$chr %in% autosomes_normal,]$log2_mean_cov_corrected)
  per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected_centered <- per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected - autosmome_median_corrected
  #median centering for raw values (compute median only for autosomes)
  autosmome_median_raw <- median(per_bin_means_df_subset_telcen_filtered[per_bin_means_df_subset_telcen_filtered$chr %in% autosomes_normal,]$log2_mean_cov)
  per_bin_means_df_subset_telcen_filtered$log2_mean_cov_raw_centered <- per_bin_means_df_subset_telcen_filtered$log2_mean_cov - autosmome_median_raw
  per_bin_means_df_subset_telcen_filtered$sequence_cov <- 2^per_bin_means_df_subset_telcen_filtered$log2_mean_cov_corrected_centered
  return(per_bin_means_df_subset_telcen_filtered)
}


#add arm annotation (p/q)

annotate_arms <- function(df, cytoband_table_path){
  centromere_table <-  read.table(cytoband_table_path, header = F, sep = "\t")
  df <- df[order(df$chr, df$start), ]
  bins_gr <- GRanges(
    seqnames = df$chr,
    ranges   = IRanges(start = df$start, end = df$start)
  )
  centromere_gr <- GRanges(
    seqnames = centromere_table$V1,
    ranges   = IRanges(start = centromere_table$V2,
                       end   = centromere_table$V3),
    name     = centromere_table$V4
  )
  arm_anno_idx <- findOverlaps(bins_gr, centromere_gr, select = "first")
  df$arm <- substr(centromere_gr$name[arm_anno_idx], 1, 1)
  return(df)
}


#iterative smoothing and segmentation (2n):
segment_cell <- function(phase_df_gc, window_size = 5, max_iter = 100, cov_outlier_thresh = 6){
  phase_df_gc$segmentation_hap1 <- NA
  phase_df_gc$segmentation_hap2 <- NA
  chr_levels <- c(paste0("chr", 1:22),"chrX")
  
  phase_df_gc$chr <- factor(phase_df_gc$chr, levels = chr_levels)
  
  phase_df_gc <- phase_df_gc[order(phase_df_gc$chr,
                                   phase_df_gc$arm,
                                   phase_df_gc$start), ]
  
  half_window <- floor(window_size / 2)
  
  for (chr in unique(phase_df_gc$chr)){
    for (arm in unique(phase_df_gc[phase_df_gc$chr == chr,]$arm)){
      
      print(paste0(chr,arm))
      #hap1
      cov_vec_raw_h1 <- phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$hap1_cov
      cov_vec_smooothed_h1 <- rep(NA,length(cov_vec_raw_h1))
      extreme_outliers_h1 <- which(cov_vec_raw_h1 > cov_outlier_thresh) #hardcoded because 5 copies per haplotype in a diploid (would be 10 copies) is just not biologically plausible
      
      ##checkpoint: if there are fewer bins than bins size, then replace with NA (because its too uncertain to call)
      if (length(cov_vec_raw_h1) < window_size) {
        
        phase_df_gc[
          phase_df_gc$chr == chr & phase_df_gc$arm == arm,
        ]$segmentation_hap1 <- NA
        
        phase_df_gc[
          phase_df_gc$chr == chr & phase_df_gc$arm == arm,
        ]$segmentation_hap2 <- NA
        
        next  
      }
      
      ##replaces outliers with median of its window
      for (outlier_idx in extreme_outliers_h1){
        if(outlier_idx <= half_window){
          cov_vec_raw_h1[outlier_idx] <- mean(cov_vec_raw_h1[outlier_idx:min(length(cov_vec_raw_h1), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
        } else if (outlier_idx >= length(cov_vec_raw_h1)-half_window+1){
          cov_vec_raw_h1[outlier_idx] <- median(cov_vec_raw_h1[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
        } else{
          start_idx <- outlier_idx - half_window
          end_idx <- outlier_idx + half_window
          cov_vec_raw_h1[outlier_idx] <- round(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
        }
      }
      #hap2
      cov_vec_raw_h2 <- phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$hap2_cov
      cov_vec_smooothed_h2 <- rep(NA,length(cov_vec_raw_h2))
      extreme_outliers_h2 <- which(cov_vec_raw_h2 > cov_outlier_thresh) #hardcoded because 5 copies per haplotype in a diploid (would be 10 copies) is just not biologically feasiable
      ##replaces outliers with median of its window
      for (outlier_idx in extreme_outliers_h2){
        if(outlier_idx <= half_window){
          cov_vec_raw_h2[outlier_idx] <- mean(cov_vec_raw_h2[outlier_idx:min(length(cov_vec_raw_h2), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
        } else if (outlier_idx >= length(cov_vec_raw_h2)-half_window+1){
          cov_vec_raw_h2[outlier_idx] <- median(cov_vec_raw_h2[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
        } else{
          start_idx <- outlier_idx - half_window
          end_idx <- outlier_idx + half_window
          cov_vec_raw_h2[outlier_idx] <- round(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
        }
      }
      
      for (iter in 1:max_iter){  ### CHANGED (renamed outer loop variable)
        print(iter)
        for (pos in 1:length(cov_vec_raw_h1)){  ### CHANGED (renamed inner loop variable)
          if (pos <= half_window){
            cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[pos:min(length(cov_vec_raw_h1), pos+window_size-1)], na.rm = F)) ### CHANGED
            cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[pos:min(length(cov_vec_raw_h2), pos+window_size-1)], na.rm = F)) ### CHANGED
          } else if (pos >= length(cov_vec_raw_h1)-half_window+1){
            cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
            cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
          } else{
            start_idx <- pos - half_window
            end_idx <- pos + half_window
            cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
            cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
          }
        }
        
        if (identical(cov_vec_smooothed_h1,cov_vec_raw_h1)== TRUE & identical(cov_vec_smooothed_h2,cov_vec_raw_h2)== TRUE){
          print("break")
          break
        } else{
          cov_vec_raw_h1 <- cov_vec_smooothed_h1
          cov_vec_raw_h2 <- cov_vec_smooothed_h2
        }
      }
      
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1 <- cov_vec_smooothed_h1
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2 <- cov_vec_smooothed_h2
    }
  }
  
  ##replace all segments with < window size with previous segment
  
  for(chr in unique(phase_df_gc$chr)){
    for(arm in c("p","q")){
      r_hap1 <- rle(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1)
      for(i in seq_along(r_hap1$lengths)) {
        if(r_hap1$lengths[i] < window_size && i > 1) {
          r_hap1$values[i] <- r_hap1$values[i-1]
        }
      }
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1 <- inverse.rle(r_hap1)
      
      r_hap2 <- rle(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2)
      for(i in seq_along(r_hap2$lengths)) {
        if(r_hap2$lengths[i] < window_size && i > 1) {
          r_hap2$values[i] <- r_hap2$values[i-1]
        }
      }
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2 <- inverse.rle(r_hap2)
    }
  }
  
  ##now assign a new segmentd ID per breakpoint
  
  segment_hap1 <- with(phase_df_gc,
                       is.na(lag(segmentation_hap1)) |
                         chr != lag(chr) |
                         arm != lag(arm) |
                         segmentation_hap1  != lag(segmentation_hap1))
  phase_df_gc$segment_id_hap1 <- cumsum(segment_hap1)
  segment_hap2 <- with(phase_df_gc,
                       is.na(lag(segmentation_hap2)) |
                         chr != lag(chr) |
                         arm != lag(arm) |
                         segmentation_hap2  != lag(segmentation_hap2))
  phase_df_gc$segment_id_hap2 <- cumsum(segment_hap2)
  return(phase_df_gc)
}


#median haplotype fraction of hap1 and hap2 on autosomes only
convert_to_haplotype_cov <- function(phase_df_gc){
  hap_fraction_median <- median(c(phase_df_gc[phase_df_gc$chr %in% paste0("chr", 1:22),]$hap1_proportion,phase_df_gc[phase_df_gc$chr %in% paste0("chr", 1:22),]$hap2_proportion))
  
  phase_df_gc$hap1_cov <- (phase_df_gc$sequence_cov * phase_df_gc$hap1_proportion) / hap_fraction_median
  phase_df_gc$hap2_cov <- (phase_df_gc$sequence_cov * phase_df_gc$hap2_proportion) / hap_fraction_median
  return(phase_df_gc)
}


#iterative smoothing and segmentation (4n), also calls half integer states:

segment_cell_4n <- function(phase_df_gc, window_size = 5, max_iter = 100, cov_outlier_thresh = 6){
  
  half_integer_segments <- c()
  phase_df_gc$segmentation_hap1 <- NA
  phase_df_gc$segmentation_hap2 <- NA
  chr_levels <- c(paste0("chr", 1:22),"chrX")
  
  phase_df_gc$chr <- factor(phase_df_gc$chr, levels = chr_levels)
  
  phase_df_gc <- phase_df_gc[order(phase_df_gc$chr,
                                   phase_df_gc$arm,
                                   phase_df_gc$start), ]
  
  half_window <- floor(window_size / 2)
  
  for (chr in unique(phase_df_gc$chr)){
    for (arm in unique(phase_df_gc[phase_df_gc$chr == chr,]$arm)){
      
      print(paste0(chr,arm))
      #hap1
      cov_vec_raw_h1 <- phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$hap1_cov
      cov_vec_smooothed_h1 <- rep(NA,length(cov_vec_raw_h1))
      extreme_outliers_h1 <- which(cov_vec_raw_h1 > cov_outlier_thresh) #hardcoded because 5 copies per haplotype in a diploid (would be 10 copies) is just not biologically plausible
      
      ##replaces outliers with median of its window
      for (outlier_idx in extreme_outliers_h1){
        if(outlier_idx <= half_window){
          cov_vec_raw_h1[outlier_idx] <- mean(cov_vec_raw_h1[outlier_idx:min(length(cov_vec_raw_h1), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
        } else if (outlier_idx >= length(cov_vec_raw_h1)-half_window+1){
          cov_vec_raw_h1[outlier_idx] <- median(cov_vec_raw_h1[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
        } else{
          start_idx <- outlier_idx - half_window
          end_idx <- outlier_idx + half_window
          cov_vec_raw_h1[outlier_idx] <- round(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
        }
      }
      #hap2
      cov_vec_raw_h2 <- phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$hap2_cov
      cov_vec_smooothed_h2 <- rep(NA,length(cov_vec_raw_h2))
      extreme_outliers_h2 <- which(cov_vec_raw_h2 > cov_outlier_thresh) #hardcoded because 5 copies per haplotype in a diploid (would be 10 copies) is just not biologically feasiable
      ##replaces outliers with median of its window
      for (outlier_idx in extreme_outliers_h2){
        if(outlier_idx <= half_window){
          cov_vec_raw_h2[outlier_idx] <- mean(cov_vec_raw_h2[outlier_idx:min(length(cov_vec_raw_h2), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
        } else if (outlier_idx >= length(cov_vec_raw_h2)-half_window+1){
          cov_vec_raw_h2[outlier_idx] <- median(cov_vec_raw_h2[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
        } else{
          start_idx <- outlier_idx - half_window
          end_idx <- outlier_idx + half_window
          cov_vec_raw_h2[outlier_idx] <- round(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
        }
      }
      
      for (iter in 1:max_iter){  ### CHANGED (renamed outer loop variable)
        print(iter)
        for (pos in 1:length(cov_vec_raw_h1)){  ### CHANGED (renamed inner loop variable)
          if (pos <= half_window){
            cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[pos:min(length(cov_vec_raw_h1), pos+window_size-1)], na.rm = F)) ### CHANGED
            cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[pos:min(length(cov_vec_raw_h2), pos+window_size-1)], na.rm = F)) ### CHANGED
          } else if (pos >= length(cov_vec_raw_h1)-half_window+1){
            cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
            cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
          } else{
            start_idx <- pos - half_window
            end_idx <- pos + half_window
            cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
            cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
          }
        }
        
        if (identical(cov_vec_smooothed_h1,cov_vec_raw_h1)== TRUE & identical(cov_vec_smooothed_h2,cov_vec_raw_h2)== TRUE){
          print("break")
          break
        } else{
          cov_vec_raw_h1 <- cov_vec_smooothed_h1
          cov_vec_raw_h2 <- cov_vec_smooothed_h2
        }
      }
      
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1 <- cov_vec_smooothed_h1
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2 <- cov_vec_smooothed_h2
      
      
    }
    
  }
  
  #segment half copy number states
  round_half <- function(x){
    return(round(x * 2) / 2)
  }
  centers <- seq(0.5, 10.5, by = 1)
  tol <- 0.2
  is_half_integer <- function(x, centers, tol) {
    sapply(x, function(v) any(abs(v - centers) <= tol))
  }
  #iterate through each arm and check for half integer states by computing the median copynumber
  for (chr in unique(phase_df_gc$chr)){
    for (arm in unique(phase_df_gc[phase_df_gc$chr == chr,]$arm)){
      #hap1
      if(is_half_integer(median(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$hap1_cov),centers,tol)){
        half_integer_segments <- c(half_integer_segments, paste0(chr, "_", arm, "_", "hap1"))
      }
      if(is_half_integer(median(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$hap2_cov),centers,tol)){
        half_integer_segments <- c(half_integer_segments, paste0(chr, "_", arm, "_", "hap2"))
      }
    }
  }
  
  #now segment these segments into half integer states
  
  for (segment in half_integer_segments){
    sample <- strsplit(segment, "_")[[1]]
    sample_chr <- sample[1]
    sample_arm <- sample[2]
    sample_hap <- sample[3]
    
    print(sample_chr)
    print(sample_arm)
    print(sample_hap)
    
    cov_vec_raw <- phase_df_gc[phase_df_gc$chr == sample_chr & phase_df_gc$arm == sample_arm,][,paste0(sample_hap,"_cov")]
    cov_vec_smooothed <- rep(NA,length(cov_vec_raw))
    extreme_outliers <- which(cov_vec_raw > cov_outlier_thresh) #
    
    ##replaces outliers with median of its window
    for (outlier_idx in extreme_outliers){
      if(outlier_idx <= half_window){
        cov_vec_raw[outlier_idx] <- mean(cov_vec_raw[outlier_idx:min(length(cov_vec_raw), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
      } else if (outlier_idx >= length(cov_vec_raw)-half_window+1){
        cov_vec_raw[outlier_idx] <- median(cov_vec_raw[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
      } else{
        start_idx <- outlier_idx - half_window
        end_idx <- outlier_idx + half_window
        cov_vec_raw[outlier_idx] <- round(mean(cov_vec_raw[start_idx:end_idx], na.rm = F))
      }
    }
    
    for (iter in 1:max_iter){  ### CHANGED (renamed outer loop)
      print(iter)
      for (pos in 1:length(cov_vec_raw)){  ### CHANGED (renamed inner loop)
        if (pos <= half_window){
          cov_vec_smooothed[pos] <- round_half(mean(cov_vec_raw[pos:min(length(cov_vec_raw), pos+window_size-1)], na.rm = F)) ### CHANGED
        } else if (pos >= length(cov_vec_raw)-half_window+1){
          cov_vec_smooothed[pos] <- round_half(mean(cov_vec_raw[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
        } else{
          start_idx <- pos - half_window
          end_idx <- pos + half_window
          cov_vec_smooothed[pos] <- round_half(mean(cov_vec_raw[start_idx:end_idx], na.rm = F))
        }
      }
      
      if (identical(cov_vec_smooothed,cov_vec_raw)== TRUE){
        #print("break")
        break
      } else{
        cov_vec_raw <- cov_vec_smooothed
      }
    }
    
    phase_df_gc[phase_df_gc$chr == sample_chr & phase_df_gc$arm == sample_arm,][,paste0("segmentation_",sample_hap)] <- cov_vec_smooothed
    
  }
  
  ##replace all segments with < window size with previous segment
  for(chr in unique(phase_df_gc$chr)){
    for(arm in c("p","q")){
      r_hap1 <- rle(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1)
      for(i in seq_along(r_hap1$lengths)) {
        if(r_hap1$lengths[i] < window_size && i > 1) {
          r_hap1$values[i] <- r_hap1$values[i-1]
        }
      }
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1 <- inverse.rle(r_hap1)
      
      r_hap2 <- rle(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2)
      for(i in seq_along(r_hap2$lengths)) {
        if(r_hap2$lengths[i] < window_size && i > 1) {
          r_hap2$values[i] <- r_hap2$values[i-1]
        }
      }
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2 <- inverse.rle(r_hap2)
    }
  }
  
  ##now assign a new segmentd ID per breakpoint
  
  segment_hap1 <- with(phase_df_gc,
                       is.na(lag(segmentation_hap1)) |
                         chr != lag(chr) |
                         arm != lag(arm) |
                         segmentation_hap1  != lag(segmentation_hap1))
  phase_df_gc$segment_id_hap1 <- cumsum(segment_hap1)
  segment_hap2 <- with(phase_df_gc,
                       is.na(lag(segmentation_hap2)) |
                         chr != lag(chr) |
                         arm != lag(arm) |
                         segmentation_hap2  != lag(segmentation_hap2))
  phase_df_gc$segment_id_hap2 <- cumsum(segment_hap2)
  
  print(half_integer_segments)
  
  #multiply all by 2 for 4n
  phase_df_gc$hap1_cov <- phase_df_gc$hap1_cov *2
  phase_df_gc$hap2_cov <- phase_df_gc$hap2_cov *2
  phase_df_gc$segmentation_hap1 <- phase_df_gc$segmentation_hap1 *2
  phase_df_gc$segmentation_hap2 <- phase_df_gc$segmentation_hap2 *2
  
  return(phase_df_gc)
}

#iterative smoothing and segmentation for MN:

segment_cell_MN <- function(phase_df_gc, window_size = 5, max_iter = 100, cov_outlier_thresh = 6, phase_df = phase_df, mn_half_state = "n",cytoband_table_path){
  
  chr_levels <- c(paste0("chr", 1:22),"chrX")
  
  phase_df_gc$chr <- factor(phase_df_gc$chr, levels = chr_levels)
  
  phase_df_gc <- phase_df_gc[order(phase_df_gc$chr,
                                   phase_df_gc$arm,
                                   phase_df_gc$start), ]
  
  half_window <- floor(window_size / 2)
  
  phase_df_gc
  
  phase_df_gc_hap <- annotate_arms(phase_df,cytoband_table_path) %>%
    left_join(
      phase_df_gc %>% 
        select(bin_id, hap1_cov, hap2_cov),
      by = "bin_id")
  
  phase_df_gc_hap$segmentation_hap1 <- 0
  phase_df_gc_hap$segmentation_hap2 <- 0
  
  phase_df_gc_hap1 <- phase_df_gc_hap[,c("chr","arm","bin_id","hap1_cov")]
  phase_df_gc_hap2 <- phase_df_gc_hap[,c("chr","arm","bin_id","hap2_cov")]
  phase_df_gc_hap1$hap1_cov[is.na(phase_df_gc_hap1$hap1_cov)] <- 0
  phase_df_gc_hap2$hap2_cov[is.na(phase_df_gc_hap2$hap2_cov)] <- 0
  
  for (chr in unique(phase_df_gc_hap$chr)){
    for (arm in unique(phase_df_gc_hap[phase_df_gc_hap$chr == chr,]$arm)){
      
      print(paste0(chr,arm))
      
      #add back bins with 0 coverage
      
      cov_vec_raw_h1 <- phase_df_gc_hap1[phase_df_gc_hap1$chr == chr & phase_df_gc_hap1$arm == arm,]$hap1_cov
      cov_vec_smooothed_h1 <- rep(NA,length(cov_vec_raw_h1))
      cov_vec_raw_h2 <- phase_df_gc_hap2[phase_df_gc_hap2$chr == chr & phase_df_gc_hap2$arm == arm,]$hap2_cov
      cov_vec_smooothed_h2 <- rep(NA,length(cov_vec_raw_h2))
      
      ##checkpoint: if there are fewer bins than bins size + half bin size, then replace with 0 (because its too uncertain to call)
      if (length(cov_vec_raw_h1) < window_size + half_window) {
        
        phase_df_gc_hap[phase_df_gc_hap$chr == chr & phase_df_gc_hap$arm == arm,]$segmentation_hap1 <- 0
        phase_df_gc_hap[phase_df_gc_hap$chr == chr & phase_df_gc_hap$arm == arm,]$segmentation_hap2 <- 0
        next  
      }
      
      ##replaces outliers with median of its window (in MN samples, at also considers bins, where neighboring bins had no reads)
      extreme_outliers_h1 <- which(cov_vec_raw_h1 > cov_outlier_thresh)
      for (outlier_idx in extreme_outliers_h1){
        if(outlier_idx <= half_window){
          cov_vec_raw_h1[outlier_idx] <- mean(cov_vec_raw_h1[outlier_idx:min(length(cov_vec_raw_h1), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
        } else if (outlier_idx >= length(cov_vec_raw_h1)-half_window+1){
          cov_vec_raw_h1[outlier_idx] <- median(cov_vec_raw_h1[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
        } else{
          start_idx <- outlier_idx - half_window
          end_idx <- outlier_idx + half_window
          cov_vec_raw_h1[outlier_idx] <- round(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
        }
      }
      ##replaces outliers with median of its window
      extreme_outliers_h2 <- which(cov_vec_raw_h2 > cov_outlier_thresh)
      for (outlier_idx in extreme_outliers_h2){
        if(outlier_idx <= half_window){
          cov_vec_raw_h2[outlier_idx] <- mean(cov_vec_raw_h2[outlier_idx:min(length(cov_vec_raw_h2), outlier_idx+window_size-1)], na.rm = F) ### CHANGED
        } else if (outlier_idx >= length(cov_vec_raw_h2)-half_window+1){
          cov_vec_raw_h2[outlier_idx] <- median(cov_vec_raw_h2[max(1, outlier_idx-window_size+1):outlier_idx], na.rm = F) ### CHANGED
        } else{
          start_idx <- outlier_idx - half_window
          end_idx <- outlier_idx + half_window
          cov_vec_raw_h2[outlier_idx] <- round(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
        }
      }
      #segment half copy number states
      round_half <- function(x){
        return(round(x * 2) / 2)
      }
      
      if (mn_half_state == "n"){
        for (iter in 1:max_iter){ ### CHANGED (renamed outer loop)
          print(iter)
          for (pos in 1:length(cov_vec_raw_h1)){ ### CHANGED (renamed inner loop)
            if (pos <= half_window){
              cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[pos:min(length(cov_vec_raw_h1), pos+window_size-1)], na.rm = F)) ### CHANGED
              cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[pos:min(length(cov_vec_raw_h2), pos+window_size-1)], na.rm = F)) ### CHANGED
            } else if (pos >= length(cov_vec_raw_h1)-half_window+1){
              cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
              cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
            } else{
              start_idx <- pos - half_window
              end_idx <- pos + half_window
              cov_vec_smooothed_h1[pos] <- round(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
              cov_vec_smooothed_h2[pos] <- round(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
            }
          }
          
          if (identical(cov_vec_smooothed_h1,cov_vec_raw_h1)== TRUE & identical(cov_vec_smooothed_h2,cov_vec_raw_h2)== TRUE){
            print("break")
            break
          } else{
            cov_vec_raw_h1 <- cov_vec_smooothed_h1
            cov_vec_raw_h2 <- cov_vec_smooothed_h2
          }
        }
      }
      
      if (mn_half_state == "y"){
        
        for (iter in 1:max_iter){ ### CHANGED (renamed outer loop)
          print(iter)
          for (pos in 1:length(cov_vec_raw_h1)){ ### CHANGED (renamed inner loop)
            if (pos <= half_window){
              cov_vec_smooothed_h1[pos] <- round_half(mean(cov_vec_raw_h1[pos:min(length(cov_vec_raw_h1), pos+window_size-1)], na.rm = F)) ### CHANGED
              cov_vec_smooothed_h2[pos] <- round_half(mean(cov_vec_raw_h2[pos:min(length(cov_vec_raw_h2), pos+window_size-1)], na.rm = F)) ### CHANGED
            } else if (pos >= length(cov_vec_raw_h1)-half_window+1){
              cov_vec_smooothed_h1[pos] <- round_half(mean(cov_vec_raw_h1[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
              cov_vec_smooothed_h2[pos] <- round_half(mean(cov_vec_raw_h2[max(1, pos-window_size+1):pos], na.rm = F)) ### CHANGED
            } else{
              start_idx <- pos - half_window
              end_idx <- pos + half_window
              cov_vec_smooothed_h1[pos] <- round_half(mean(cov_vec_raw_h1[start_idx:end_idx], na.rm = F))
              cov_vec_smooothed_h2[pos] <- round_half(mean(cov_vec_raw_h2[start_idx:end_idx], na.rm = F))
            }
          }
          
          if (identical(cov_vec_smooothed_h1,cov_vec_raw_h1)== TRUE & identical(cov_vec_smooothed_h2,cov_vec_raw_h2)== TRUE){
            print("break")
            break
          } else{
            cov_vec_raw_h1 <- cov_vec_smooothed_h1
            cov_vec_raw_h2 <- cov_vec_smooothed_h2
          }
        }
      }
      
      phase_df_gc_hap[phase_df_gc_hap$chr == chr & phase_df_gc_hap$arm == arm,]$segmentation_hap1 <- cov_vec_smooothed_h1
      phase_df_gc_hap[phase_df_gc_hap$chr == chr & phase_df_gc_hap$arm == arm,]$segmentation_hap2 <- cov_vec_smooothed_h2
      
    }
    
  }
  
  #map back
  phase_df_gc <- phase_df_gc %>%
    left_join(
      phase_df_gc_hap %>% 
        select(bin_id, segmentation_hap1, segmentation_hap2),
      by = "bin_id"
    )
  
  ##replace all segments with < window size with previous segment
  for(chr in unique(phase_df_gc$chr)){
    for(arm in c("p","q")){
      r_hap1 <- rle(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1)
      for(i in seq_along(r_hap1$lengths)) {
        if(r_hap1$lengths[i] < window_size && i > 1) {
          r_hap1$values[i] <- r_hap1$values[i-1]
        }
      }
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap1 <- inverse.rle(r_hap1)
      
      r_hap2 <- rle(phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2)
      for(i in seq_along(r_hap2$lengths)) {
        if(r_hap2$lengths[i] < window_size && i > 1) {
          r_hap2$values[i] <- r_hap2$values[i-1]
        }
      }
      phase_df_gc[phase_df_gc$chr == chr & phase_df_gc$arm == arm,]$segmentation_hap2 <- inverse.rle(r_hap2)
    }
    
  }
  
  ##now assign a new segmentd ID per breakpoint
  segment_hap1 <- with(phase_df_gc,
                       is.na(lag(segmentation_hap1)) |
                         chr != lag(chr) |
                         arm != lag(arm) |
                         segmentation_hap1  != lag(segmentation_hap1))
  phase_df_gc$segment_id_hap1 <- cumsum(segment_hap1)
  segment_hap2 <- with(phase_df_gc,
                       is.na(lag(segmentation_hap2)) |
                         chr != lag(chr) |
                         arm != lag(arm) |
                         segmentation_hap2  != lag(segmentation_hap2))
  phase_df_gc$segment_id_hap2 <- cumsum(segment_hap2)
  
  return(phase_df_gc)
}



get_median_arm_level <- function(df,min_bin_n){
  median_arm_vec <- c()
  for(chr in unique(df$chr)){
    chr_p <- median(df[df$chr == chr & df$arm == "p",]$log2_mean_cov_corrected)
    chr_q <-median(df[df$chr == chr & df$arm == "q",]$log2_mean_cov_corrected)
    if(length(df[df$chr == chr & df$arm == "q",]$log2_mean_cov_corrected) > min_bin_n){
      median_arm_vec <- c(median_arm_vec,chr_q)
    }
    if(length(df[df$chr == chr & df$arm == "p",]$log2_mean_cov_corrected) > min_bin_n){
      median_arm_vec <- c(median_arm_vec,chr_p)
    }
    
  }
  
  return(max(median_arm_vec, na.rm = T))
}


convert_to_haplotype_cov_single_mn <- function(phase_df_gc,min_bin_n = 10){
  mn_median_arm_level <- get_median_arm_level(phase_df_gc,min_bin_n)
  phase_df_gc$log2_mean_cov_corrected_centered <- phase_df_gc$log2_mean_cov_corrected - mn_median_arm_level
  phase_df_gc$sequence_cov <- 2^phase_df_gc$log2_mean_cov_corrected_centered
  phase_df_gc$hap1_cov <- (phase_df_gc$sequence_cov * phase_df_gc$hap1_proportion) 
  phase_df_gc$hap2_cov <- (phase_df_gc$sequence_cov * phase_df_gc$hap2_proportion) 
  return(phase_df_gc)
}


###plotting



#maps all data to the same coordinate system
plot_WGS_chr <- function(phase_df_gc, phase_df, outfile_path = "", sample = "", type_MN_PN = "PN", chr_levels = c(paste0("chr", 1:22),"chrX")){
  if(type_MN_PN == "MN"){
    y_lim <- 2
  }else{
    y_lim <- 6
  }
  
  file_out_wgs <- paste0(outfile_path, "/", sample, ".wgs.pdf") 
  file_out_chr <- paste0(outfile_path, "/", sample, ".chr.pdf") 
  
  plot_df <- phase_df[,c("chr","start","end","bin_id")]
  plot_df$chr <- factor(plot_df$chr, levels = chr_levels)
  plot_df <- plot_df[order(plot_df$chr,
                           plot_df$start), ]
  plot_df <- plot_df %>%
    arrange(chr, start) %>%
    mutate(global_idx = row_number())%>%
    group_by(chr) %>%
    mutate(chr_idx = row_number()) %>%
    ungroup()
  
  plot_df_extended <- plot_df %>%
    left_join(
      phase_df_gc,
      by = "bin_id"
    )
  
  #segments
  plot_df_extended_filtered <- plot_df_extended %>%
    filter(!is.na(n_bases_covered)) 
  plot_df_extended_filtered <- plot_df_extended_filtered %>%
    group_by(chr.x, segment_id_hap1) %>%
    mutate(
      seg_start_hap1 = min(global_idx),
      seg_end_hap1   = max(global_idx)
    ) %>%
    ungroup() %>%
    group_by(chr.x, segment_id_hap2) %>%
    mutate(
      seg_start_hap2 = min(global_idx),
      seg_end_hap2   = max(global_idx)
    ) %>%
    ungroup()
  
  plot_df_extended_filtered <- data.frame(plot_df_extended_filtered)
  plot_df_extended <- plot_df %>%
    left_join(
      plot_df_extended_filtered %>%
        select(bin_id, sequence_cov, arm, gc_bias, hap1_cov, hap2_cov,segmentation_hap1,segmentation_hap2, segment_id_hap1, segment_id_hap2, seg_start_hap1, seg_end_hap1, seg_start_hap2, seg_end_hap2),
      by = "bin_id"
    )
  plot_df_extended <- data.frame(plot_df_extended)
  
  chr_bounds_plotting <- plot_df_extended %>%
    group_by(chr) %>%
    summarise(
      start = min(global_idx),
      end   = max(global_idx),
      center = (start + end) / 2
    ) %>%
    ungroup()
  
  
  hap1_plot <- ggplot(
    plot_df_extended
  ) +
    geom_point(
      aes(x = global_idx, y = hap1_cov),
      color = "#E69F00",
      alpha = 0.3,
      size = 0.5
    ) +
    geom_vline(
      data = chr_bounds_plotting,
      aes(xintercept = end),
      linewidth = 0.3
    ) +
    scale_x_continuous(
      breaks = chr_bounds_plotting$center,
      labels = chr_bounds_plotting$chr
    ) +
    coord_cartesian(ylim = c(0, y_lim)) +
    theme_minimal() +
    scale_y_continuous(
      limits = c(0, y_lim),
      breaks = seq(0, y_lim, by = 1)
    )+
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    geom_segment(data = plot_df_extended, aes(x = seg_start_hap1, xend = seg_end_hap1, y = segmentation_hap1, yend = segmentation_hap1), 
                 color = "#E69F00", size = 1,alpha = 1) + xlab(NULL) + ylab("Copy number")
  
  hap2_plot <-ggplot(
    plot_df_extended
  ) +
    geom_point(
      aes(x = global_idx, y = hap2_cov),
      color = "#009E73",
      alpha = 0.3,
      size = 0.5
    ) +
    geom_vline(
      data = chr_bounds_plotting,
      aes(xintercept = end),
      linewidth = 0.3
    ) +
    scale_x_continuous(
      breaks = chr_bounds_plotting$center,
      labels = chr_bounds_plotting$chr
    ) +
    coord_cartesian(ylim = c(0, y_lim)) +
    theme_minimal() +
    scale_y_continuous(
      limits = c(0, y_lim),
      breaks = seq(0, y_lim, by = 1)
    )+
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )+
    geom_segment(data = plot_df_extended, aes(x = seg_start_hap2, xend = seg_end_hap2, y = segmentation_hap2, yend = segmentation_hap2), 
                 color = "#009E73", size = 1, alpha = 1) + xlab(NULL) + ylab("Copy number")
  
  
  pdf(file_out_wgs, width = 10, height = 4)
  plot(hap1_plot / hap2_plot)   # stack vertically
  dev.off()
  
  
  plot_df_extended_per_chr <- plot_df %>%
    left_join(
      phase_df_gc,
      by = "bin_id"
    ) %>% filter(!is.na(n_bases_covered)) 
  
  plot_df_extended_per_chr <- data.frame(plot_df_extended_per_chr)
  
  plot_df_extended_per_chr <- plot_df_extended_per_chr %>%
    group_by(chr.x, segment_id_hap1) %>%
    mutate(
      seg_start_hap1 = min(chr_idx),
      seg_end_hap1   = max(chr_idx)
    ) %>%
    ungroup() %>%
    group_by(chr.x, segment_id_hap2) %>%
    mutate(
      seg_start_hap2 = min(chr_idx),
      seg_end_hap2   = max(chr_idx)
    ) %>%
    ungroup()
  
  plot_df_extended_per_chr <- plot_df %>%
    left_join(
      plot_df_extended_per_chr %>%
        select(bin_id, sequence_cov, arm, gc_bias, hap1_cov, hap2_cov,segmentation_hap1,segmentation_hap2, segment_id_hap1, segment_id_hap2, seg_start_hap1, seg_end_hap1, seg_start_hap2, seg_end_hap2),
      by = "bin_id"
    ) 
  
  plot_df_extended_per_chr <- data.frame(plot_df_extended_per_chr)
  
  
  
  
  
  pdf(file_out_chr, width = 5, height = 2)
  
  
  
  max_bins_global <- plot_df_extended_per_chr %>%
    count(chr) %>%
    summarise(max(n)) %>%
    pull()
  
  
  for (chr_name in unique(plot_df_extended_per_chr$chr)) {
    
    chr_df <- plot_df_extended_per_chr %>% filter(chr == chr_name)
    
    p <- ggplot(chr_df) +
      geom_point(
        aes(x = chr_idx, y = hap1_cov),
        color = "#E69F00",
        alpha = 0.5,
        size = 0.5
      )  +
      geom_point(
        aes(x = chr_idx, y = hap2_cov),
        color = "#009E73",
        alpha = 0.5,
        size = 0.5
      ) +
      scale_x_continuous(
        limits = c(1, max_bins_global),
        expand = c(0, 0)
      ) +
      scale_y_continuous(
        limits = c(0, y_lim),
        breaks = seq(0, y_lim, by = 1)
      ) +
      geom_hline(
        yintercept = seq(0, y_lim, by = 1),
        color = "grey60",
        linewidth = 0.4
      ) +
      theme_minimal() +
      theme(
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
      ) +
      labs(
        title = chr_name,
        x = NULL,
        y = "Copy number"
      )   +
      geom_segment(aes(x = seg_start_hap1, xend = seg_end_hap1, y = segmentation_hap1, yend = segmentation_hap1), 
                   color = "#E69F00", size = 1, alpha = 1)+
      geom_segment(aes(x = seg_start_hap2, xend = seg_end_hap2, y = segmentation_hap2+0.05, yend = segmentation_hap2+0.05), 
                   color = "#009E73", size = 1, alpha = 1)
    
    print(p)
  }
  
  dev.off()
  
  
}





