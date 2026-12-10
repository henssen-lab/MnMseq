
##cas9

##MN handling
#source("/Users/robinxu/Documents/Projects/MNMseq/manuscript/scripts/segmentation_functions.R")


setwd("/Users/robinxu/Documents/Projects/MNMseq/manuscript/manuscript/github/MnMseq")
phase_df <- prepare_data("./data/experiments/MPS1_Cas9/sorted_A5386_A2_B8_S119_dedup.500kb.phasing") #read in one example to create chr positions
#get once
gc_vec_filt_reg <- get_gc_vector(phase_df,"./data/static/cytoBand.txt","./data/static/gap.txt","./data/static/ENCFF356LFX.bed")
gc_vec <- gc_vec_filt_reg[[1]]
filter_regions <- gc_vec_filt_reg[[2]]
#2. GC-correct
phase_df_gc <- gc_correction(phase_df,gc_vec,filter_regions)
#3. annotate arms
phase_df_gc <- annotate_arms(phase_df_gc,"./data/static/cytoBand.txt")
#4. compute haplotype spefic integer CN MN
phase_df_gc <- convert_to_haplotype_cov(phase_df_gc)

phase_df_gc <- segment_cell(phase_df_gc, window_size = 9, cov_outlier_thresh = 6)



#####run initial copy number profiling Cas9_E1
#make CN profiles for each samples to manually adjust ploidy by inspection of half integer CN states and remove low qual CN profile samples

meta <- read.csv("./data/meta_all_plates.txt", sep="\t", header = T) 
outdir <- "./data/out/CN_profiles/cas9_E1/"

experiment_meta <- meta[meta$Experiment_ID  %in% c("Cas9_E1") & meta$Class %in% c("MN","PN") & !(meta$Unique_pair_ID %in% c("Cas9_E1_19")),]

unique(meta$Experiment_ID)
for(pair_id in unique(experiment_meta$Unique_pair_ID)){
  current_pair_meta <- experiment_meta[experiment_meta$Unique_pair_ID == pair_id,]
  for (i in 1:nrow(current_pair_meta)){
    print(current_pair_meta[i, ])
    ##get file paths
    #Phasing_file
    #file_phase <- list.files(
    #  path = current_pair_meta[i, ]$Phase_directory,
    #  pattern = paste0(current_pair_meta[i, ]$Plate, "_", current_pair_meta[i, ]$Sample,"_"),  # regex pattern
    #  full.names = TRUE
    #)
    
    file_phase <- list.files(
      path = current_pair_meta[i, ]$Phase_directory,
      pattern = paste0("_", current_pair_meta[i, ]$Plate, "_",
                       current_pair_meta[i, ]$Sample, "_.*\\.phasing$"),
      full.names = TRUE
    )
    
    phase_df <- prepare_data(file_phase)
    #2. GC-correct
    phase_df_gc <- gc_correction(phase_df,gc_vec,filter_regions)
    #3. annotate arms
    phase_df_gc <- annotate_arms(phase_df_gc,"./data/static/cytoBand.txt")
    
    #4. compute haplotype spefic integer CN MN/PN
    if(current_pair_meta[i, ]$Class == "PN"){
      phase_df_gc <- convert_to_haplotype_cov(phase_df_gc)
      phase_df_gc <- segment_cell(phase_df_gc, window_size = 9, cov_outlier_thresh = 6)
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }else{
      phase_df_gc <- convert_to_haplotype_cov_single_mn(phase_df_gc)
      phase_df_gc <- segment_cell(phase_df_gc, window_size = 9, cov_outlier_thresh = 1)
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }
    
    
  }
  
}


#run actual CN profiling with ploidy adjustments
#Cas9_E1
meta <- fread("./data/meta_all_plates.txt", select = 1:17)
meta <- data.frame(meta)

outdir <- "./data/out/CN_profiles/cas9_E1_ploidy_corrected/"

experiment_meta <- meta[meta$Experiment_ID == "Cas9_E1" & meta$Class %in% c("MN","PN") & !(meta$Unique_pair_ID %in% c("Cas9_E1_19")),]
unique(meta$Experiment_ID)

master_table <- data.frame()
for(pair_id in unique(experiment_meta$Unique_pair_ID)){
  
  current_pair_meta <- experiment_meta[experiment_meta$Unique_pair_ID == pair_id,]
  for (i in 1:nrow(current_pair_meta)){
    print(current_pair_meta[i, ])
    ##get file paths
    #Phasing_file
    #file_phase <- list.files(
    #  path = current_pair_meta[i, ]$Phase_directory,
    #  pattern = paste0(current_pair_meta[i, ]$Plate, "_", current_pair_meta[i, ]$Sample,"_"),  # regex pattern
    #  full.names = TRUE
    #)
    
    file_phase <- list.files(
      path = current_pair_meta[i, ]$Phase_directory,
      pattern = paste0("_", current_pair_meta[i, ]$Plate, "_",
                       current_pair_meta[i, ]$Sample, "_.*\\.phasing$"),
      full.names = TRUE
    )
    
    phase_df <- prepare_data(file_phase)
    #2. GC-correct
    if(current_pair_meta[i, ]$high_aneuploidy == "n"){
      phase_df_gc <- gc_correction(phase_df,gc_vec,filter_regions)
    }else{
      phase_df_gc <- gc_correction_aneuploid(phase_df,gc_vec,filter_regions)
    }
    
    #3. annotate arms
    phase_df_gc <- annotate_arms(phase_df_gc,"./data/static/cytoBand.txt")
    
    #4. compute haplotype spefic integer CN MN/PN
    if(current_pair_meta[i, ]$Class == "PN"){
      phase_df_gc <- convert_to_haplotype_cov(phase_df_gc)
      if(current_pair_meta[i, ]$ploidy == "4n"){
        phase_df_gc <- segment_cell_4n(phase_df_gc, window_size = 19, cov_outlier_thresh = 6)
      }else{
        phase_df_gc <- segment_cell(phase_df_gc, window_size = 19, cov_outlier_thresh = 6)
      }
      
      
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }else{
      phase_df_gc <- convert_to_haplotype_cov_single_mn(phase_df_gc,19)
      
      if(current_pair_meta[i, ]$mn_half_state == "y"){
        phase_df_gc <- segment_cell_MN(phase_df_gc, window_size = 19, cov_outlier_thresh = 10, phase_df = phase_df, mn_half_state = "y",cytoband_table_path = "./data/static/cytoBand.txt")
      }
      if(current_pair_meta[i, ]$mn_half_state == "n"){
        phase_df_gc <- segment_cell_MN(phase_df_gc, window_size = 19, cov_outlier_thresh = 10, phase_df = phase_df, mn_half_state = "n",cytoband_table_path = "./data/static/cytoBand.txt")
        
      }
      
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }
    
    phase_df_gc$sample <- paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample)
    #save results to file
    master_table <- rbind(master_table,phase_df_gc)
  }
  
}

#repeat for both E1 and E2, adjust the path and so on concordingly (whole process)
data.table::fwrite(
  master_table,
  file = paste0(outdir,"/cas9_E1_ploidy_corrected.txt"),
  sep = "\t"
)




#####run initial Copynumber profiling for Cas9_E2
setwd("/Users/robinxu/Documents/Projects/MNMseq/manuscript/manuscript/github/MnMseq")
meta <- read.csv("./data/meta_all_plates.txt", sep="\t", header = T) 
outdir <- "./data/out/CN_profiles/cas9_E2/"
setwd(outdir)
experiment_meta <- meta[meta$Experiment_ID  %in% c("Cas9_E2") & meta$Class %in% c("MN","PN") & !(meta$Unique_pair_ID %in% c("Cas9_E1_19")),]

unique(meta$Experiment_ID)
for(pair_id in unique(experiment_meta$Unique_pair_ID)){
  current_pair_meta <- experiment_meta[experiment_meta$Unique_pair_ID == pair_id,]
  for (i in 1:nrow(current_pair_meta)){
    print(current_pair_meta[i, ])
    ##get file paths
    #Phasing_file
    #file_phase <- list.files(
    #  path = current_pair_meta[i, ]$Phase_directory,
    #  pattern = paste0(,current_pair_meta[i, ]$Plate, "_", current_pair_meta[i, ]$Sample,"_"),  # regex pattern
    #  full.names = TRUE
    #)
    
    
    file_phase <- list.files(
      path = current_pair_meta[i, ]$Phase_directory,
      pattern = paste0("_", current_pair_meta[i, ]$Plate, "_",
                       current_pair_meta[i, ]$Sample, "_.*\\.phasing$"),
      full.names = TRUE
    )
    
    phase_df <- prepare_data(file_phase)
    #2. GC-correct
    phase_df_gc <- gc_correction(phase_df,gc_vec,filter_regions)
    #3. annotate arms
    phase_df_gc <- annotate_arms(phase_df_gc,"./data/static/cytoBand.txt")
    
    #4. compute haplotype spefic integer CN MN/PN
    if(current_pair_meta[i, ]$Class == "PN"){
      phase_df_gc <- convert_to_haplotype_cov(phase_df_gc)
      phase_df_gc <- segment_cell(phase_df_gc, window_size = 9, cov_outlier_thresh = 6)
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }else{
      phase_df_gc <- convert_to_haplotype_cov_single_mn(phase_df_gc)
      phase_df_gc <- segment_cell(phase_df_gc, window_size = 9, cov_outlier_thresh = 1)
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }
    
    
  }
  
}



#Cas9_E2
meta <- fread("./data/meta_all_plates.txt", select = 1:17)
meta <- data.frame(meta)

outdir <- "./data/out/CN_profiles/cas9_E2_ploidy_corrected/"

experiment_meta <- meta[meta$Experiment_ID == "Cas9_E2" & meta$Class %in% c("MN","PN") & !(meta$Unique_pair_ID %in% c("Cas9_E1_19")),]
unique(meta$Experiment_ID)

master_table <- data.frame()
for(pair_id in unique(experiment_meta$Unique_pair_ID)){
  
  current_pair_meta <- experiment_meta[experiment_meta$Unique_pair_ID == pair_id,]
  for (i in 1:nrow(current_pair_meta)){
    print(current_pair_meta[i, ])
    ##get file paths
    #Phasing_file
    #file_phase <- list.files(
    #  path = current_pair_meta[i, ]$Phase_directory,
    #  pattern = paste0(current_pair_meta[i, ]$Plate, "_", current_pair_meta[i, ]$Sample,"_"),  # regex pattern
    #  full.names = TRUE
    #)
    
    
    file_phase <- list.files(
      path = current_pair_meta[i, ]$Phase_directory,
      pattern = paste0("_", current_pair_meta[i, ]$Plate, "_",
                       current_pair_meta[i, ]$Sample, "_.*\\.phasing$"),
      full.names = TRUE
    )
    
    phase_df <- prepare_data(file_phase)
    #2. GC-correct
    if(current_pair_meta[i, ]$high_aneuploidy == "n"){
      phase_df_gc <- gc_correction(phase_df,gc_vec,filter_regions)
    }else{
      phase_df_gc <- gc_correction_aneuploid(phase_df,gc_vec,filter_regions)
    }
    
    #3. annotate arms
    phase_df_gc <- annotate_arms(phase_df_gc,"./data/static/cytoBand.txt")
    
    #4. compute haplotype spefic integer CN MN/PN
    if(current_pair_meta[i, ]$Class == "PN"){
      phase_df_gc <- convert_to_haplotype_cov(phase_df_gc)
      if(current_pair_meta[i, ]$ploidy == "4n"){
        phase_df_gc <- segment_cell_4n(phase_df_gc, window_size = 19, cov_outlier_thresh = 6)
      }else{
        phase_df_gc <- segment_cell(phase_df_gc, window_size = 19, cov_outlier_thresh = 6)
      }
      
      
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }else{
      phase_df_gc <- convert_to_haplotype_cov_single_mn(phase_df_gc,19)
      
      if(current_pair_meta[i, ]$mn_half_state == "y"){
        phase_df_gc <- segment_cell_MN(phase_df_gc, window_size = 19, cov_outlier_thresh = 10, phase_df = phase_df, mn_half_state = "y",cytoband_table_path = "./data/static/cytoBand.txt")
      }
      if(current_pair_meta[i, ]$mn_half_state == "n"){
        phase_df_gc <- segment_cell_MN(phase_df_gc, window_size = 19, cov_outlier_thresh = 10, phase_df = phase_df, mn_half_state = "n",cytoband_table_path = "./data/static/cytoBand.txt")
        
      }
      
      plot_WGS_chr(phase_df_gc,phase_df,outdir, paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample), "PN")
    }
    
    phase_df_gc$sample <- paste0(current_pair_meta[i, ]$Experiment_ID,"_",current_pair_meta[i, ]$Sample)
    #save results to file
    master_table <- rbind(master_table,phase_df_gc)
  }
  
}

#repeat for both E1 and E2, adjust the path and so on concordingly (whole process)
data.table::fwrite(
  master_table,
  file = paste0(outdir,"/cas9_E2_ploidy_corrected.txt"),
  sep = "\t"
)
