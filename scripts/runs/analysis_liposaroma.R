#process liposarcoma data

library(DNAcopy)
library(data.table)
library(dplyr)
library(ggplot2)

gc_correction_lipo <- function(df, gc_vec, exclude_regions){
  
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


#segment using CBS
segment_lipo <- function(gc_corrected_df,
                         undo_SD = 1.5,
                         seg_value_col = "log2_mean_cov_corrected_centered") {
  
  per_bin_means_df_subset_telcen_filtered <- gc_corrected_df
  #convert to CNA objsect
  cna_data <- CNA(
    genomdat  = per_bin_means_df_subset_telcen_filtered[[seg_value_col]],
    chrom     = per_bin_means_df_subset_telcen_filtered$chr,
    maploc    = per_bin_means_df_subset_telcen_filtered$start,
    data.type = "logratio"
  )
  # Smooth noisy data before segmentation
  cna_data <- smooth.CNA(cna_data)
  # Run CBS segmentation
  cna_segmented <- segment(cna_data, undo.splits = "sdundo", undo.SD = undo_SD)
  seg_df <- cna_segmented$output
  
  setDT(per_bin_means_df_subset_telcen_filtered)
  setDT(seg_df)
  
  setnames(seg_df, c("chrom", "loc.start", "loc.end"), c("chr", "start", "end"))
  
  setkey(seg_df, chr, start, end)
  setkey(per_bin_means_df_subset_telcen_filtered, chr, start, end)
  
  df_matched <- foverlaps(
    per_bin_means_df_subset_telcen_filtered, seg_df,
    by.x = c("chr", "start", "end"),
    by.y = c("chr", "start", "end"),
    nomatch = 0
  )
  
  df_matched$chr <- factor(df_matched$chr,
                           levels = c(paste0("chr", 1:22), "chrX", "chrY"))
  
  return(data.frame(df_matched))
}


plot_column_WGS_LIPO_seg <- function(phase_df_gc, phase_df, column_name,
                                     outfile_path, sample, y_lim = c(0, 10)){
  
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  
  plot_df <- phase_df[, c("chr", "start", "end", "bin_id")]
  plot_df$chr <- factor(plot_df$chr, levels = chr_levels)
  plot_df <- plot_df[order(plot_df$chr, plot_df$start), ]
  plot_df <- plot_df %>%
    arrange(chr, start) %>%
    mutate(global_idx = row_number()) %>%
    group_by(chr) %>%
    mutate(chr_idx = row_number()) %>%
    ungroup()
  
  # Join plotted value + segment info by bin_id.
  # Rename the segment boundary cols (start/end) to avoid clashing with the
  # bin coordinate cols already in plot_df; keep the plotted column's own name.
  plot_df_extended <- plot_df %>%
    left_join(
      phase_df_gc %>% select(bin_id,
                             all_of(column_name),
                             seg_mean  = seg.mean,
                             seg_start = start,
                             seg_end   = end),
      by = "bin_id"
    ) %>%
    data.frame()
  
  # Chromosome boundaries for vertical lines and x axis labels
  chr_bounds_plotting <- plot_df_extended %>%
    group_by(chr) %>%
    summarise(start = min(global_idx),
              end   = max(global_idx),
              center = (start + end) / 2, .groups = "drop")
  
  # One horizontal line per segment, spanning the global_idx range of its bins
  seg_lines <- plot_df_extended %>%
    filter(!is.na(seg_mean)) %>%
    group_by(chr, seg_start, seg_end, seg_mean) %>%
    summarise(x_start = min(global_idx),
              x_end   = max(global_idx), .groups = "drop")
  
  # Plot
  p <- ggplot(plot_df_extended) +
    geom_point(
      aes(x = global_idx, y = .data[[column_name]]),
      color = "steelblue", alpha = 0.3, size = 0.5
    ) +
    geom_segment(
      data = seg_lines,
      aes(x = x_start, xend = x_end, y = seg_mean, yend = seg_mean),
      color = "red", linewidth = 0.7
    ) +
    geom_vline(
      data = chr_bounds_plotting,
      aes(xintercept = end), linewidth = 0.3
    ) +
    scale_x_continuous(
      breaks = chr_bounds_plotting$center,
      labels = chr_bounds_plotting$chr
    ) +
    coord_cartesian(ylim = y_lim) +
    scale_y_continuous(
      limits = y_lim,
      breaks = seq(y_lim[1], y_lim[2], by = 1)
    ) +
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6)
    ) +
    xlab(NULL) +
    ylab(column_name) +
    ggtitle(sample)
  
  file_out <- paste0(outfile_path, "/", sample, "_", column_name, "_segmented.pdf")
  pdf(file_out, width = 10, height = 3)
  print(p)
  dev.off()
  
  return(p)
}



plot_chromosome_WGS_LIPO_seg <- function(phase_df_gc, phase_df, column_name,
                                         outfile_path, sample, chrom,
                                         y_lim = c(0, 10)){
  
  plot_df <- phase_df[phase_df$chr == chrom, c("chr", "start", "end", "bin_id")]
  plot_df <- plot_df[order(plot_df$start), ]
  plot_df <- plot_df %>%
    arrange(start) %>%
    mutate(chr_idx = row_number()) %>%
    ungroup()
  
  plot_df_extended <- plot_df %>%
    left_join(
      phase_df_gc %>% select(bin_id,
                             all_of(column_name),
                             seg_mean  = seg.mean,
                             seg_start = start,
                             seg_end   = end),
      by = "bin_id"
    ) %>%
    data.frame()
  
  # x position in Mb (genomic coordinate)
  plot_df_extended$pos_mb <- plot_df_extended$start / 1e6
  
  # One line per segment on this chromosome, using its genomic coords in Mb
  seg_lines <- plot_df_extended %>%
    filter(!is.na(seg_mean)) %>%
    distinct(seg_start, seg_end, seg_mean) %>%
    mutate(x_start = seg_start / 1e6,
           x_end   = seg_end   / 1e6)
  
  p <- ggplot(plot_df_extended) +
    geom_point(
      aes(x = pos_mb, y = .data[[column_name]]),
      color = "steelblue", alpha = 0.3, size = 0.5
    ) +
    geom_segment(
      data = seg_lines,
      aes(x = x_start, xend = x_end, y = seg_mean, yend = seg_mean),
      color = "red", linewidth = 0.7
    ) +
    coord_cartesian(ylim = y_lim) +
    scale_y_continuous(
      limits = y_lim,
      breaks = seq(y_lim[1], y_lim[2], by = 1)
    ) +
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6)
    ) +
    xlab(paste0(chrom, " position (Mb)")) +
    ylab(column_name) +
    ggtitle(paste0(sample, " - ", chrom))
  
  file_out <- paste0(outfile_path, "/", sample, "_", chrom, "_", column_name, "_segmented.pdf")
  pdf(file_out, width = 10, height = 3)
  print(p)
  dev.off()
  
  return(p)
}


library(dplyr)
library(ggplot2)

library(dplyr)
library(ggplot2)

plot_region_WGS_LIPO_seg_MDM2 <- function(phase_df_gc, phase_df, column_name,
                                          outfile_path, sample,
                                          chrom = "chr12",
                                          region_start = NULL, region_end = NULL,
                                          gene_name = "MDM2",
                                          gene_start = 68808172, gene_end = 68850686,
                                          flank_mb = 5,
                                          tick_mb = 1,
                                          y_lim = c(0, 10)){
  
  gene_mid <- (gene_start + gene_end) / 2
  
  # Default window: gene +/- flank_mb
  if (is.null(region_start)) region_start <- gene_start - flank_mb * 1e6
  if (is.null(region_end))   region_end   <- gene_end   + flank_mb * 1e6
  region_start <- max(region_start, 0)
  
  # Bins on this chromosome within the window
  plot_df <- phase_df[phase_df$chr == chrom &
                        phase_df$end   >= region_start &
                        phase_df$start <= region_end,
                      c("chr", "start", "end", "bin_id")]
  plot_df <- plot_df[order(plot_df$start), ]
  
  plot_df_extended <- plot_df %>%
    left_join(
      phase_df_gc %>% select(bin_id,
                             all_of(column_name),
                             seg_mean  = seg.mean,
                             seg_start = start,
                             seg_end   = end),
      by = "bin_id"
    ) %>%
    data.frame()
  
  # x position in Mb
  plot_df_extended$pos_mb <- plot_df_extended$start / 1e6
  
  # Flag the bin that contains the gene midpoint (the "MDM2 bin")
  plot_df_extended$is_gene_bin <- with(plot_df_extended,
                                       start <= gene_mid & end >= gene_mid)
  
  # Segment lines (clipped to the window), in Mb
  seg_lines <- plot_df_extended %>%
    filter(!is.na(seg_mean)) %>%
    distinct(seg_start, seg_end, seg_mean) %>%
    mutate(x_start = pmax(seg_start, region_start) / 1e6,
           x_end   = pmin(seg_end,   region_end)   / 1e6)
  
  gene_bin <- plot_df_extended[plot_df_extended$is_gene_bin, ]
  
  # --- x-axis tick positions: every `tick_mb` Mb across the window ----------
  x_lo <- region_start / 1e6
  x_hi <- region_end   / 1e6
  x_breaks <- seq(floor(x_lo / tick_mb) * tick_mb,
                  ceiling(x_hi / tick_mb) * tick_mb,
                  by = tick_mb)
  
  p <- ggplot(plot_df_extended) +
    # all points
    geom_point(
      aes(x = pos_mb, y = .data[[column_name]]),
      color = "steelblue", alpha = 0.3, size = 0.5
    ) +
    # CBS segments
    geom_segment(
      data = seg_lines,
      aes(x = x_start, xend = x_end, y = seg_mean, yend = seg_mean),
      color = "red", linewidth = 0.7
    ) +
    # gene locus marker
    geom_vline(xintercept = gene_mid / 1e6,
               linetype = "dashed", color = "darkorange", linewidth = 0.4) +
    annotate("text", x = gene_mid / 1e6, y = y_lim[2],
             label = gene_name, color = "darkorange",
             hjust = -0.1, vjust = 1.2, size = 3, fontface = "italic") +
    coord_cartesian(ylim = y_lim, xlim = c(region_start, region_end) / 1e6) +
    scale_x_continuous(breaks = x_breaks) +
    scale_y_continuous(limits = y_lim,
                       breaks = seq(y_lim[1], y_lim[2], by = 1)) +
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      # draw actual tick marks on both axes
      axis.ticks = element_line(linewidth = 0.3, color = "black"),
      axis.ticks.length = unit(2, "pt"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6)
    ) +
    xlab(paste0(chrom, " position (Mb)")) +
    ylab(column_name) +
    ggtitle(paste0(sample, " - ", chrom, ":",
                   round(region_start / 1e6, 1), "-",
                   round(region_end / 1e6, 1), " Mb  (", gene_name, ")"))
  
  # highlight the gene-containing bin LAST so it sits on top
  if (nrow(gene_bin) > 0) {
    p <- p + geom_point(
      data = gene_bin,
      aes(x = pos_mb, y = .data[[column_name]]),
      color = "darkorange", size = 2.2, shape = 16
    )
  }
  
  file_out <- paste0(outfile_path, "/", sample, "_", chrom, "_",
                     gene_name, "_region_", column_name, "_segmented.pdf")
  pdf(file_out, width = 10, height = 3)
  print(p)
  dev.off()
  
  return(p)
}

#######
#######
#Pseudobulk processing
#######
#######
#get gc vector (only run once)
lipo_sample_cn_table <- prepare_data("./data/experiments/liposarcoma/pseudobulk/PN_merged.500000.cn")
gc_vec_lipo <- get_gc_vector1(lipo_sample_cn_table)


###
#gc correct
lipo_sample_cn_table <- prepare_data("./data/experiments/liposarcoma/pseudobulk/PN_merged.500000.cn")
ignore_regions_lipo <- get_excluded_regions1("./data/static/cytoBand.txt","./data/static/gap.txt","./data/static/ENCFF356LFX.bed")
lipo_sample_gc_corrected <- gc_correction_lipo(lipo_sample_cn_table,gc_vec_lipo,ignore_regions_lipo)

#segment
lipo_seg <- segment_lipo(lipo_sample_gc_corrected)


# genome-wide
plot_column_WGS_LIPO_seg(lipo_seg, phase_df,
                         column_name = "log2_mean_cov_corrected_centered",
                         outfile_path = "./data/out/raw_plots/liposarcoma/pseudobulk/", sample = "lipo_sample",
                         y_lim = c(-2, 2))

# single chromosome
plot_chromosome_WGS_LIPO_seg(lipo_seg, phase_df,
                             column_name = "log2_mean_cov_corrected_centered",
                             outfile_path = "./data/out/raw_plots/liposarcoma/pseudobulk/", sample = "chr12",
                             chrom = "chr12", y_lim = c(-2, 2))

#plot MDM2
plot_region_WGS_LIPO_seg_MDM2(lipo_seg, phase_df,
                              column_name = "log2_mean_cov_corrected_centered",
                              outfile_path = "./data/out/raw_plots/liposarcoma/pseudobulk/", sample = "lipo_sample_MDM2",
                              chrom = "chr12", region_start = 40e6, region_end = 120e6, y_lim = c(-1, 2))

###################################################################################################################################################
###################################################################################################################################################
###################################################################################################################################################
###################################################################################################################################################
###################################################################################################################################################
#single MN


########
#iterative smoothing and segmentation for MN:



# Single-track segmentation adapted from segment_cell_MN.
# - operates on ONE continuous column (default "median_centered")
# - all hap1/hap2 logic removed
# - integer round() generalized to round(x, round_digits), because median_centered
#   is a small positive ratio (~0.003-0.05); rounding to integers would zero it out
#   AND the convergence check needs values to snap to a fixed precision to terminate.
#
# Mechanism (unchanged in spirit): per chromosome ARM, replace extreme spikes with a
# local median, then iteratively replace each bin with the rounded window-mean until
# a pass changes nothing (convergence) or max_iter is reached. Rounding to a fixed
# precision makes the result a step function whose plateaus become segments.
#
#   phase_df_gc : corrected/centered df containing `bin_id` and `value_col`
#   phase_df    : FULL bin set (coordinate backbone); annotate_arms() adds `arm`,
#                 and bins missing from phase_df_gc are re-included as 0 (= deletion,
#                 which is correct on this linear-ratio scale where 0 = no signal).
segment_cell_single_lipo <- function(phase_df_gc,
                                     phase_df, cytoband_table_path,
                                     value_col = "median_centered",
                                     window_size = 5,
                                     max_iter = 100,
                                     round_digits = 0,
                                     cov_outlier_thresh = NULL){
  
  phase_df_gc <- as.data.frame(phase_df_gc)   # guard against data.table [ semantics
  phase_df    <- as.data.frame(phase_df)
  
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  phase_df_gc$chr <- factor(phase_df_gc$chr, levels = chr_levels)
  phase_df_gc <- phase_df_gc[order(phase_df_gc$chr, phase_df_gc$arm, phase_df_gc$start), ]
  
  half_window <- floor(window_size / 2)
  
  # Build the working frame from the full bin set, join the single value column,
  # and treat absent bins as 0.
  work <- annotate_arms(phase_df,cytoband_table_path) %>%
    left_join(phase_df_gc %>% select(bin_id, val = all_of(value_col)), by = "bin_id") %>%
    as.data.frame()
  work$val[is.na(work$val)] <- 0
  work$segmentation <- 0
  
  # Resolve the spike threshold. Default to a high quantile so it adapts to this
  # column's scale (the original's 6 is meaningless here). NOTE: on tumour data,
  # real amplifications can be high — set cov_outlier_thresh = Inf to disable
  # clipping, or a value above your known amplicons, if this flattens real gains.
  if (is.null(cov_outlier_thresh)) {
    cov_outlier_thresh <- as.numeric(quantile(work$val, 0.999, na.rm = TRUE))
    message("cov_outlier_thresh not set; using 99.9th percentile = ",
            signif(cov_outlier_thresh, 4))
  }
  
  round_to <- function(x) round(x, round_digits)
  
  for (chr in unique(work$chr)){
    for (arm in unique(work$arm[work$chr == chr])){
      
      print(paste0(chr, arm))
      
      idx <- which(work$chr == chr & work$arm == arm)
      cov_vec_raw      <- work$val[idx]
      cov_vec_smoothed <- rep(NA_real_, length(cov_vec_raw))
      
      # Too few bins to form a full window -> too uncertain, set 0 and skip
      if (length(cov_vec_raw) < window_size + half_window) {
        work$segmentation[idx] <- 0
        next
      }
      
      # --- Replace extreme spikes with the median of their window -----------
      extreme_outliers <- which(cov_vec_raw > cov_outlier_thresh)
      for (o in extreme_outliers){
        if (o <= half_window){
          win <- cov_vec_raw[o:min(length(cov_vec_raw), o + window_size - 1)]
        } else if (o >= length(cov_vec_raw) - half_window + 1){
          win <- cov_vec_raw[max(1, o - window_size + 1):o]
        } else {
          win <- cov_vec_raw[(o - half_window):(o + half_window)]
        }
        cov_vec_raw[o] <- round_to(median(win, na.rm = FALSE))
      }
      
      # --- Iterative window-mean smoothing to convergence ------------------
      for (iter in 1:max_iter){
        for (pos in 1:length(cov_vec_raw)){
          if (pos <= half_window){
            win <- cov_vec_raw[pos:min(length(cov_vec_raw), pos + window_size - 1)]
          } else if (pos >= length(cov_vec_raw) - half_window + 1){
            win <- cov_vec_raw[max(1, pos - window_size + 1):pos]
          } else {
            win <- cov_vec_raw[(pos - half_window):(pos + half_window)]
          }
          cov_vec_smoothed[pos] <- round_to(mean(win, na.rm = FALSE))
        }
        
        if (identical(cov_vec_smoothed, cov_vec_raw)){
          break
        } else {
          cov_vec_raw <- cov_vec_smoothed
        }
      }
      
      work$segmentation[idx] <- cov_vec_smoothed
    }
  }
  
  # --- Map segmentation back onto phase_df_gc ------------------------------
  phase_df_gc <- phase_df_gc %>%
    left_join(work %>% select(bin_id, segmentation), by = "bin_id")
  
  # --- Absorb segments shorter than window_size into the previous one ------
  for (chr in unique(phase_df_gc$chr)){
    for (arm in unique(phase_df_gc$arm[phase_df_gc$chr == chr])){
      sub_idx <- which(phase_df_gc$chr == chr & phase_df_gc$arm == arm)
      r <- rle(phase_df_gc$segmentation[sub_idx])
      for (i in seq_along(r$lengths)) {
        if (r$lengths[i] < window_size && i > 1) {
          r$values[i] <- r$values[i - 1]
        }
      }
      phase_df_gc$segmentation[sub_idx] <- inverse.rle(r)
    }
  }
  
  # --- Assign a segment ID per breakpoint ----------------------------------
  brk <- with(phase_df_gc,
              is.na(lag(segmentation)) |
                chr != lag(chr) |
                arm != lag(arm) |
                segmentation != lag(segmentation))
  phase_df_gc$segment_id <- cumsum(brk)
  
  return(phase_df_gc)
}





library(dplyr)
library(ggplot2)

# Genome-wide plot of the single-track segmentation (output of segment_cell_single).
# Same format as the earlier plots: steelblue points, red segment lines, chr
# boundaries, global_idx x-axis, theme_minimal.
#
# Points and segment lines are on the SAME scale here (segmentation IS the smoothed
# value_col), so they overlay directly — no scale matching needed.
#
#   seg_df : output of segment_cell_single() — has chr, start, bin_id, the plotted
#            value column, `segmentation`, and `segment_id`.
#   y_lim  : NULL -> auto-range from the data (recommended for the small
#            median_centered scale); or pass c(lo, hi) to fix it.
plot_segmentation_WGS <- function(seg_df,
                                  outfile_path, sample,
                                  value_col  = "median_centered",
                                  seg_col    = "segmentation",
                                  seg_id_col = "segment_id",
                                  y_lim = NULL){
  
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  
  df <- as.data.frame(seg_df)
  df$chr <- factor(df$chr, levels = chr_levels)
  df <- df[!is.na(df$chr), ]
  df <- df[order(df$chr, df$start), ]
  df <- df %>%
    arrange(chr, start) %>%
    mutate(global_idx = row_number())
  
  # Chromosome boundaries for vertical lines + axis labels
  chr_bounds <- df %>%
    group_by(chr) %>%
    summarise(start = min(global_idx),
              end   = max(global_idx),
              center = (start + end) / 2, .groups = "drop")
  
  # One horizontal line per segment: span its bins' global_idx, y = segment value
  seg_lines <- df %>%
    filter(!is.na(.data[[seg_col]])) %>%
    group_by(seg_id = .data[[seg_id_col]]) %>%
    summarise(x_start = min(global_idx),
              x_end   = max(global_idx),
              y       = dplyr::first(.data[[seg_col]]), .groups = "drop")
  
  p <- ggplot(df) +
    geom_point(
      aes(x = global_idx, y = .data[[value_col]]),
      color = "steelblue", alpha = 0.3, size = 0.5
    ) +
    geom_segment(
      data = seg_lines,
      aes(x = x_start, xend = x_end, y = y, yend = y),
      color = "red", linewidth = 0.7
    ) +
    geom_vline(
      data = chr_bounds,
      aes(xintercept = end), linewidth = 0.3
    ) +
    scale_x_continuous(
      breaks = chr_bounds$center,
      labels = chr_bounds$chr
    ) +
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks = element_line(linewidth = 0.3, color = "black"),
      axis.ticks.length = unit(2, "pt"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6)
    ) +
    xlab(NULL) +
    ylab(value_col) +
    ggtitle(sample)
  
  # Fix the y range only if asked; otherwise let it auto-fit the small scale
  if (!is.null(y_lim)) {
    p <- p + coord_cartesian(ylim = y_lim)
  }
  
  file_out <- paste0(outfile_path, "/", sample, "_segmentation.pdf")
  pdf(file_out, width = 10, height = 3)
  print(p)
  dev.off()
  
  return(p)
}

library(dplyr)
library(ggplot2)

# Single-chromosome plot of the single-track segmentation (output of segment_cell_single).
# Same look as plot_segmentation_WGS; x-axis is genomic position in Mb since there
# is only one chromosome. Segment lines use each segment's own genomic coordinates.
#
#   seg_df : output of segment_cell_single() — chr, start, end, bin_id, value_col,
#            `segmentation`, `segment_id`.
#   chrom  : chromosome to plot (e.g. "chr12").
#   y_lim  : NULL -> auto-range from the data; or pass c(lo, hi) to fix it.
plot_segmentation_chr <- function(seg_df,
                                  outfile_path, sample, chrom = "chr12",
                                  value_col  = "median_centered",
                                  seg_col    = "segmentation",
                                  seg_id_col = "segment_id",
                                  tick_mb = 10,
                                  y_lim = NULL){
  
  df <- as.data.frame(seg_df)
  df <- df[df$chr == chrom, ]
  df <- df[order(df$start), ]
  
  # x position in Mb
  df$pos_mb <- df$start / 1e6
  
  # One horizontal line per segment on this chromosome, in Mb, using bin extents
  seg_lines <- df %>%
    filter(!is.na(.data[[seg_col]])) %>%
    group_by(seg_id = .data[[seg_id_col]]) %>%
    summarise(x_start = min(start) / 1e6,
              x_end   = max(end)   / 1e6,
              y       = dplyr::first(.data[[seg_col]]), .groups = "drop")
  
  # x-axis ticks every tick_mb Mb across the chromosome's plotted range
  x_lo <- min(df$pos_mb, na.rm = TRUE)
  x_hi <- max(df$end / 1e6, na.rm = TRUE)
  x_breaks <- seq(floor(x_lo / tick_mb) * tick_mb,
                  ceiling(x_hi / tick_mb) * tick_mb,
                  by = tick_mb)
  
  p <- ggplot(df) +
    geom_point(
      aes(x = pos_mb, y = .data[[value_col]]),
      color = "steelblue", alpha = 0.3, size = 0.5
    ) +
    geom_segment(
      data = seg_lines,
      aes(x = x_start, xend = x_end, y = y, yend = y),
      color = "red", linewidth = 0.7
    ) +
    scale_x_continuous(breaks = x_breaks) +
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks = element_line(linewidth = 0.3, color = "black"),
      axis.ticks.length = unit(2, "pt"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6)
    ) +
    xlab(paste0(chrom, " position (Mb)")) +
    ylab(value_col) +
    ggtitle(paste0(sample, " - ", chrom))
  
  if (!is.null(y_lim)) {
    p <- p + coord_cartesian(ylim = y_lim)
  }
  
  file_out <- paste0(outfile_path, "/", sample, "_", chrom, "_segmentation.pdf")
  pdf(file_out, width = 10, height = 3)
  print(p)
  dev.off()
  
  return(p)
}

# Reconstruction of segment_cell_single_MN_lipo2(), based on segment_cell_single_lipo().
# Same algorithm; differences:
#   * round_base   : round to the nearest multiple of round_base (1 = integers,
#                    0.5 = half steps). round_base = 1 gives the same result as
#                    segment_cell_single_lipo(..., round_digits = 0).
#   * min_segment_bins : segments shorter than this get absorbed into the previous
#                    one. Default = window_size (same as segment_cell_single_lipo).
#                    Lower it if a focal amplicon (e.g. MDM2) gets absorbed.
#   * dplyr verbs are namespaced (dplyr::select, dplyr::lag, ...) so Bioconductor
#     packages loaded later can't mask them.
# Requires annotate_arms() and magrittr's %>% (attached with dplyr).

segment_cell_single_MN_lipo2 <- function(phase_df_gc,
                                         phase_df, cytoband_table_path,
                                         value_col = "median_arm_centered",
                                         window_size = 5,
                                         max_iter = 100,
                                         round_base = 1,
                                         cov_outlier_thresh = NULL,
                                         min_segment_bins = window_size){
  
  phase_df_gc <- as.data.frame(phase_df_gc)   # guard against data.table [ semantics
  phase_df    <- as.data.frame(phase_df)
  
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  phase_df_gc$chr <- factor(phase_df_gc$chr, levels = chr_levels)
  phase_df_gc <- phase_df_gc[order(phase_df_gc$chr, phase_df_gc$arm, phase_df_gc$start), ]
  
  half_window <- floor(window_size / 2)
  
  # Build the working frame from the full bin set, join the single value column,
  # and treat absent bins as 0.
  work <- annotate_arms(phase_df, cytoband_table_path) %>%
    dplyr::left_join(phase_df_gc %>% dplyr::select(bin_id, val = dplyr::all_of(value_col)),
                     by = "bin_id") %>%
    as.data.frame()
  work$val[is.na(work$val)] <- 0
  work$segmentation <- 0
  
  # Spike threshold. Default = 99.9th percentile of the column.
  # For focal amplifications set cov_outlier_thresh = Inf to disable clipping.
  if (is.null(cov_outlier_thresh)) {
    cov_outlier_thresh <- as.numeric(quantile(work$val, 0.999, na.rm = TRUE))
    message("cov_outlier_thresh not set; using 99.9th percentile = ",
            signif(cov_outlier_thresh, 4))
  }
  
  round_to <- function(x) round(x / round_base) * round_base
  
  for (chr in unique(work$chr)){
    for (arm in unique(work$arm[work$chr == chr])){
      
      print(paste0(chr, arm))
      
      idx <- which(work$chr == chr & work$arm == arm)
      cov_vec_raw      <- work$val[idx]
      cov_vec_smoothed <- rep(NA_real_, length(cov_vec_raw))
      
      # Too few bins to form a full window -> too uncertain, set 0 and skip
      if (length(cov_vec_raw) < window_size + half_window) {
        work$segmentation[idx] <- 0
        next
      }
      
      # --- Replace extreme spikes with the median of their window -----------
      extreme_outliers <- which(cov_vec_raw > cov_outlier_thresh)
      for (o in extreme_outliers){
        if (o <= half_window){
          win <- cov_vec_raw[o:min(length(cov_vec_raw), o + window_size - 1)]
        } else if (o >= length(cov_vec_raw) - half_window + 1){
          win <- cov_vec_raw[max(1, o - window_size + 1):o]
        } else {
          win <- cov_vec_raw[(o - half_window):(o + half_window)]
        }
        cov_vec_raw[o] <- round_to(median(win, na.rm = FALSE))
      }
      
      # --- Iterative window-mean smoothing to convergence ------------------
      for (iter in 1:max_iter){
        for (pos in 1:length(cov_vec_raw)){
          if (pos <= half_window){
            win <- cov_vec_raw[pos:min(length(cov_vec_raw), pos + window_size - 1)]
          } else if (pos >= length(cov_vec_raw) - half_window + 1){
            win <- cov_vec_raw[max(1, pos - window_size + 1):pos]
          } else {
            win <- cov_vec_raw[(pos - half_window):(pos + half_window)]
          }
          cov_vec_smoothed[pos] <- round_to(mean(win, na.rm = FALSE))
        }
        
        if (identical(cov_vec_smoothed, cov_vec_raw)){
          break
        } else {
          cov_vec_raw <- cov_vec_smoothed
        }
      }
      
      work$segmentation[idx] <- cov_vec_smoothed
    }
  }
  
  # --- Map segmentation back onto phase_df_gc ------------------------------
  phase_df_gc <- phase_df_gc %>%
    dplyr::left_join(work %>% dplyr::select(bin_id, segmentation), by = "bin_id")
  
  # --- Absorb segments shorter than min_segment_bins into the previous one --
  for (chr in unique(phase_df_gc$chr)){
    for (arm in unique(phase_df_gc$arm[phase_df_gc$chr == chr])){
      sub_idx <- which(phase_df_gc$chr == chr & phase_df_gc$arm == arm)
      r <- rle(phase_df_gc$segmentation[sub_idx])
      for (i in seq_along(r$lengths)) {
        if (r$lengths[i] < min_segment_bins && i > 1) {
          r$values[i] <- r$values[i - 1]
        }
      }
      phase_df_gc$segmentation[sub_idx] <- inverse.rle(r)
    }
  }
  
  # --- Assign a segment ID per breakpoint ----------------------------------
  brk <- with(phase_df_gc,
              is.na(dplyr::lag(segmentation)) |
                chr != dplyr::lag(chr) |
                arm != dplyr::lag(arm) |
                segmentation != dplyr::lag(segmentation))
  phase_df_gc$segment_id <- cumsum(brk)
  
  return(phase_df_gc)
}

##MDM2 case, need speacial treatment because of focal amplification, therefore we did manual centering by the 90 percentile of the chr12 datapoints


lipo_sample_cn_table_single_MN <- prepare_data("./data/experiments/liposarcoma/mn/sorted_A6275_G3_S33_dedup.500000.cn")
ignore_regions_lipo <- get_excluded_regions1("./data/static/cytoBand.txt","./data/static/gap.txt","./data/static/ENCFF356LFX.bed")
lipo_sample_gc_corrected_single_MN <- gc_correction_lipo(lipo_sample_cn_table_single_MN,gc_vec_lipo,ignore_regions_lipo)
lipo_sample_gc_corrected_single_MN <- annotate_arms(lipo_sample_gc_corrected_single_MN,"./data/static/cytoBand.txt")
lipo_sample_gc_corrected_single_MN$median_arm_centered <-  2^(lipo_sample_gc_corrected_single_MN$log2_mean_cov_corrected - quantile(lipo_sample_gc_corrected_single_MN[lipo_sample_gc_corrected_single_MN$chr == "chr12",]$log2_mean_cov_corrected, 0.90))
single_MN_lipo_seg <- segment_cell_single_MN_lipo2(lipo_sample_gc_corrected_single_MN,phase_df,"./data/static/cytoBand.txt","median_arm_centered",5,round_base = 1)
plot_segmentation_WGS(single_MN_lipo_seg, "./data/out/CN_profiles/liposarcoma/", "sorted_A6275_G3_S33_dedup.500000.cn", "median_arm_centered",
                      y_lim = c(0,2.5))

single_MN_lipo_seg$sample <- "sorted_A6275_G3_S33_dedup.500000.cn"

lipo_mn_cn_df <- single_MN_lipo_seg

#all other cases
MN_lipo_pass <- c("sorted_A6275_A1_S1_dedup.500000.cn","sorted_A6275_C1_S11_dedup.500000.cn","sorted_A6275_D2_S17_dedup.500000.cn","sorted_A6275_D3_S18_dedup.500000.cn","sorted_A6275_D4_S19_dedup.500000.cn","sorted_A6275_F1_S26_dedup.500000.cn","sorted_A6275_F2_S27_dedup.500000.cn","sorted_A6275_F3_S28_dedup.500000.cn","sorted_A6275_G4_S34_dedup.500000.cn")
lipo_cn_dir <- "./data/experiments/liposarcoma/mn/"
for (file in MN_lipo_pass){
  print(file)
  lipo_sample_cn_table_single_MN <- prepare_data(paste0(lipo_cn_dir,"/",file))
  ignore_regions_lipo <- get_excluded_regions1("./data/static/cytoBand.txt","./data/static/gap.txt","./data/static/ENCFF356LFX.bed")
  lipo_sample_gc_corrected_single_MN <- gc_correction_lipo(lipo_sample_cn_table_single_MN,gc_vec_lipo,ignore_regions_lipo)
  lipo_sample_gc_corrected_single_MN <- annotate_arms(lipo_sample_gc_corrected_single_MN,"./data/static/cytoBand.txt")
  lipo_sample_gc_corrected_single_MN$median_arm_centered <-  2^(lipo_sample_gc_corrected_single_MN$log2_mean_cov_corrected - get_median_arm_level(lipo_sample_gc_corrected_single_MN,10))
  single_MN_lipo_seg <- segment_cell_single_lipo(lipo_sample_gc_corrected_single_MN,phase_df,"./data/static/cytoBand.txt","median_arm_centered",10)
  plot_segmentation_WGS(single_MN_lipo_seg, "./data/out/CN_profiles/liposarcoma/", file, "median_arm_centered",
                        y_lim = c(0, 4))
  single_MN_lipo_seg$sample <- file
  lipo_mn_cn_df <- rbind(lipo_mn_cn_df,single_MN_lipo_seg)
}
table(lipo_mn_cn_df$sample)

#plotting


library(ComplexHeatmap)
library(circlize)
library(tidyr)

# ---- input: your long, multi-sample segmentation table -------------------
seg_df_long <- lipo_mn_cn_df          # one row per bin per sample
outfile     <- "./data/out/raw_plots/liposarcoma/heatmap.pdf"
neutral     <- 0                # value coloured white; set to your CN baseline

chr_levels <- c(paste0("chr", 1:22), "chrX", "chrY")

# ---- pull needed columns under fixed names -------------------------------
df2 <- data.frame(
  sample = seg_df_long$sample,
  bin    = seg_df_long$bin_id,
  chr    = seg_df_long$chr,
  start  = seg_df_long$start,
  val    = seg_df_long$segmentation,
  stringsAsFactors = FALSE
)

# ---- genomic column order ------------------------------------------------
bin_order <- unique(df2[, c("bin", "chr", "start")])
bin_order$chr <- factor(bin_order$chr, levels = chr_levels)
bin_order <- bin_order[!is.na(bin_order$chr), ]
bin_order <- bin_order[order(bin_order$chr, bin_order$start), ]

# ---- pivot to matrix: rows = sample, cols = bin --------------------------
wide <- pivot_wider(df2[, c("sample", "bin", "val")],
                    names_from = bin, values_from = val)
mat <- as.matrix(wide[, -1, drop = FALSE])
rownames(mat) <- wide$sample

# reorder columns to genomic order
keep <- bin_order$bin[bin_order$bin %in% colnames(mat)]
mat  <- mat[, keep, drop = FALSE]
chr_vec     <- as.character(bin_order$chr[match(keep, bin_order$bin)])
chr_per_col <- factor(chr_vec, levels = unique(chr_vec))

# ---- continuous colour scale, white at `neutral` -------------------------
vals <- mat[is.finite(mat)]
lo <- min(vals, na.rm = TRUE)
hi <- max(vals, na.rm = TRUE)
if (lo == hi) { lo <- neutral - 1; hi <- neutral + 1 }
col_fun <- colorRamp2(c(lo, neutral, 1), c("white", "white", "red"))

# ---- per-chromosome annotation bar (alternating shades) ------------------
chr_present <- levels(chr_per_col)
chr_shades  <- setNames(rep(c("gray80", "gray55"), length.out = length(chr_present)),
                        chr_present)
ha <- HeatmapAnnotation(
  Chr = chr_per_col,
  col = list(Chr = chr_shades),
  show_legend = FALSE,
  show_annotation_name = FALSE,
  simple_anno_size = unit(2, "mm")
)

# ---- draw -----------------------------------------------------------------
pdf(outfile, width = 12, height = 6)
hm <- Heatmap(
  mat,
  name = "segmentation",
  col = col_fun,
  na_col = "gray90",
  column_split = chr_per_col,
  top_annotation = ha,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_row_dend = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 6),
  column_title_gp = gpar(fontsize = 7),
  border = TRUE,
  use_raster = TRUE,
  raster_quality = 5,
  column_gap = unit(1, "mm")
)
hm_drawn <- draw(hm)
row_order_vec <- row_order(hm_drawn)
dev.off()



#########
#plot barplot event types

call_segment_presence_MN <- function(seg_df, value_col = "segmentation", threshold = 1){
  
  seg_df <- as.data.frame(seg_df)
  seg_df$chr <- as.character(seg_df$chr)
  chr_levels <- c(paste0("chr", 1:22), "chrX")
  
  #initiate table for segment calling
  segment_call_df <- data.frame(
    sample = character(),
    chr = character(),
    perc_p_gain = numeric(),
    perc_q_gain = numeric(),
    perc_pq_gain = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (sample in unique(seg_df$sample)){
    #bins of this cell with a segment value
    sample_df <- seg_df[seg_df$sample == sample & !is.na(seg_df[, value_col]), ]
    
    for (chr in intersect(chr_levels, unique(sample_df$chr))){
      chr_df <- sample_df[sample_df$chr == chr, ]
      
      p_vals  <- chr_df[chr_df$arm == "p", value_col]
      q_vals  <- chr_df[chr_df$arm == "q", value_col]
      pq_vals <- chr_df[chr_df$arm %in% c("p", "q"), value_col]
      
      #fraction of bins with segment >= threshold
      perc_p_gain  <- sum(p_vals  >= threshold) / length(p_vals)
      perc_q_gain  <- sum(q_vals  >= threshold) / length(q_vals)
      perc_pq_gain <- sum(pq_vals >= threshold) / length(pq_vals)
      
      segment_call_df <- rbind(segment_call_df, data.frame(sample = sample, chr = chr, perc_p_gain = perc_p_gain, perc_q_gain = perc_q_gain, perc_pq_gain = perc_pq_gain))
    }
  }
  
  return(segment_call_df)
}


classify_arm_events <- function(arm_df, arm_thresh = 0.5, acrocentric_whole = FALSE,
                                acrocentric = c("chr13", "chr14", "chr15", "chr21", "chr22")){
  
  arm_df <- as.data.frame(arm_df)
  p  <- arm_df$perc_p_gain
  q  <- arm_df$perc_q_gain
  pq <- arm_df$perc_pq_gain
  
  p_hit <- !is.na(p) & p > arm_thresh
  q_hit <- !is.na(q) & q > arm_thresh
  if (acrocentric_whole){
    is_acro <- as.character(arm_df$chr) %in% acrocentric
    p_hit[is_acro] <- q_hit[is_acro]      #q arm stands for the whole chromosome
  }
  
  arm_df$event <- ifelse(p_hit & q_hit, "pq",
                         ifelse(p_hit, "p",
                                ifelse(q_hit, "q",
                                       ifelse(!is.na(pq) & pq > 0, "focal", "none"))))
  arm_df$event <- factor(arm_df$event, levels = c("pq", "p", "q", "focal", "none"))
  
  return(arm_df)
}


plot_arm_event_types_stacked <- function(classified_df, split_arms = FALSE,
                                         bar_label = "MN", out_file = NULL, title = NULL,
                                         amp_label = "Amplification"){
  
  event_df <- classified_df[classified_df$event %in% c("pq", "q", "p", "amp"), ]
  if (split_arms){
    type_levels <- c(amp_label, "Whole chromosome", "q arm", "p arm")
    type_colors <- setNames(c("#eda100", "#1baf7a", "#eb6834", "#2a78d6"), type_levels)
    event_df$event_type <- setNames(c(amp_label, "Whole chromosome", "q arm", "p arm"),
                                    c("amp", "pq", "q", "p"))[as.character(event_df$event)]
  } else {
    type_levels <- c(amp_label, "Whole chromosome", "Arm level")
    type_colors <- setNames(c("#1baf7a", "#eb6834", "#2a78d6"), type_levels)
    event_df$event_type <- setNames(c(amp_label, "Whole chromosome", "Arm level", "Arm level"),
                                    c("amp", "pq", "q", "p"))[as.character(event_df$event)]
  }
  event_df$event_type <- factor(event_df$event_type, levels = type_levels)
  
  #count and percentage per event type
  event_summary <- as.data.frame(table(event_type = event_df$event_type))
  event_summary <- event_summary[event_summary$Freq > 0, ]
  event_summary$perc <- 100 * event_summary$Freq / sum(event_summary$Freq)
  #percentage inside the segment (skipped if the segment is too small), counts in the legend
  event_summary$label <- ifelse(event_summary$perc >= 5, paste0(round(event_summary$perc, 1), "%"), "")
  #dark text on the yellow segment, white on the others
  event_summary$text_col <- ifelse(type_colors[as.character(event_summary$event_type)] == "#eda100",
                                   "#0b0b0b", "white")
  legend_labels <- setNames(paste0(event_summary$event_type, " (n = ", event_summary$Freq, ")"),
                            event_summary$event_type)
  event_summary$bar <- bar_label
  
  p <- ggplot(event_summary, aes(x = bar, y = perc, fill = event_type)) +
    geom_col(width = 0.6, colour = "white", linewidth = 0.6) +   #white gap between segments
    geom_text(aes(label = label, colour = text_col), position = position_stack(vjust = 0.5),
              size = 3.5) +
    scale_colour_identity() +
    scale_fill_manual(values = type_colors, breaks = names(legend_labels),
                      labels = legend_labels, name = NULL) +
    scale_y_continuous(limits = c(0, 100.01), breaks = seq(0, 100, 25),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "% of events",
         title = title,
         subtitle = paste0("n = ", sum(event_summary$Freq), " events in ",
                           length(unique(event_df$sample)), " cells")) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "#e1e0d9", linewidth = 0.3),
          axis.line.x = element_line(colour = "#c3c2b7", linewidth = 0.4),
          axis.text = element_text(colour = "#3d3d3a"),
          plot.subtitle = element_text(colour = "#6b6b66"),
          legend.position = "right",
          plot.background = element_rect(fill = "white", colour = NA))
  
  if (!is.null(out_file)){
    ggsave(out_file, p, width = 4.5, height = 4, bg = "white")
  }
  return(p)
}


lipo_mn_calls <- call_segment_presence_MN(lipo_mn_cn_df)
lipo_classified_arms <- classify_arm_events(lipo_mn_calls)
lipo_classified_arms$event <- as.character(lipo_classified_arms$event)
# MDM2 amplification in G3_S33 (called "focal" by the arm rule; relabel by hand)
amp_row <- lipo_classified_arms$sample == "sorted_A6275_G3_S33_dedup.500000.cn" &
  lipo_classified_arms$chr == "chr12"
stopifnot(sum(amp_row) == 1)   # stops if the sample name or chr doesn't match exactly one row
lipo_classified_arms$event[amp_row] <- "amp"

plot_arm_event_types_stacked(lipo_classified_arms,
                             amp_label = "MDM2 amplification", out_file = "./data/out/raw_plots/liposarcoma/test.pdf")
