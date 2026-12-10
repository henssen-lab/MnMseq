##other plotting functions

#plot as barplot with haplotype annotation
##other plotting functions

#plot as barplot with haplotype annotation
plot_bar_plot_hap_anno_aneuploidy <- function(df,exlude_vec = NULL,out_dir_plot = "",file_name_plot="",MN = FALSE){
  
  n_samples <- length(unique(df$sample))
  
  exp_line <- if (MN) {
    geom_hline(yintercept = 1/23, linetype = "dashed", color = "grey30") #exp mis freq
  } else {
    NULL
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
  
  n_events <- sum(abs(plot_df$value))
  
  pdf(paste0(out_dir_plot,"/",file_name_plot,"_aneuploidy.pdf"), width = 10, height = 10)
  
  plot_df_hap_bar <- ggplot() +
    # ARM-colored bar (main)
    geom_col(
      data = plot_df,
      aes(x = x_arm, y = value / n_events, fill = arm,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_arm
    ) +
    
    geom_col(
      data = plot_df,
      aes(x = x_hap, y = value / n_events, fill = hap,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_hap
    ) +
    
    # Positive summed n label
    geom_text(
      data = label_df,
      aes(
        x = x_arm,
        y = total_pos / n_events,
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
        y = total_neg / n_events,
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
        floor(min(plot_df$value / n_events)),
        ceiling(max(plot_df$value / n_events)),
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
      y = "Fraction of all events",
      fill = "Category"
    ) +
    exp_line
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
  n_events <- sum(abs(plot_df$value))
  
  pdf(paste0(out_dir_plot,"/",file_name_plot,"_filtered_aneuploidy.pdf"), width = 10, height = 10)
  
  plot_df_hap_bar <- ggplot() +
    # ARM-colored bar (main)
    geom_col(
      data = plot_df,
      aes(x = x_arm, y = value / n_events, fill = arm,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_arm
    ) +
    
    geom_col(
      data = plot_df,
      aes(x = x_hap, y = value / n_events, fill = hap,
          group = interaction(chr, hap, arm)),
      position = "stack",
      width = width_hap
    ) +
    
    # Positive summed n label
    geom_text(
      data = label_df,
      aes(
        x = x_arm,
        y = total_pos / n_events,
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
        y = total_neg / n_events,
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
        floor(min(plot_df$value / n_events)),
        ceiling(max(plot_df$value / n_events)),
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
      y = "Fraction of all events",
      fill = "Category"
    )+
    exp_line
  print(plot_df_hap_bar)
  dev.off()
  return(plot_df) #return filtered
  
}


#function to plot all events as aneuploidy instead of gains and losses seperate
plot_aneuploidy_bar <- function(df,exlude_vec = NULL, out_dir_plot = "", file_name_plot = ""){
  
  n_samples <- length(unique(df$sample))
  width_arm  <- 0.7
  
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
    count(chr, gain,loss)
  
  
  segments_plot_df <- segments_gains_loss_class_counts %>%
    pivot_longer(
      cols = c(gain, loss),
      names_to = "type",
      values_to = "arm"
    ) %>%
    filter(!is.na(arm)) %>%
    mutate(
      value = n,                                   # no sign flip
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
      x_arm = x_num
    )
  label_df <- plot_df %>%
    group_by(x_num) %>%
    summarise(total = sum(value, na.rm = TRUE), .groups = "drop")
  n_events <- sum(abs(plot_df$value))
  
  
  pdf(paste0(out_dir_plot,"/",file_name_plot,".pdf"), width = 10, height = 10)
  
  plot_df_hap_bar <- ggplot() +
    # ARM-colored bar (main)
    geom_col(
      data = plot_df,
      aes(x = x_arm, y = value / n_events, fill = arm,
          group = interaction(chr, arm)),
      position = "stack",
      width = width_arm
    ) +
    
    # Positive summed n label
    geom_text(
      data = label_df,
      aes(x = x_num, y = total / n_events, label = total),
      vjust = -0.3, size = 3
    ) +
    
    geom_hline(yintercept = 0, color = "black") +
    
    scale_x_continuous(
      breaks = 1:length(levels(plot_df$chr_f)),
      labels = levels(plot_df$chr_f)
    ) +
    scale_y_continuous(
      breaks = seq(
        floor(min(plot_df$value / n_events)),
        ceiling(max(plot_df$value / n_events)),
        by = 0.05
      )
    )+
    
    scale_fill_manual(
      values = c(
        p    = "#66c2a5",
        q    = "#fc8d62",
        pq   = "#8da0cb"
      )
    ) +
    
    theme_classic() +
    
    labs(
      x = "Chromosome",
      y = "Fraction of all events",
      fill = "Category"
    ) +
    geom_hline(yintercept = 1/23, linetype = "dashed", color = "grey30") #exp mis freq
  print(plot_df_hap_bar)
  dev.off()
  return(plot_df) #return filtered
  
  
}


plot_perc_hap1 <- function(df){
  hap_fraction_df <- df %>%
    count(chr, hap) %>%
    tidyr::pivot_wider(names_from = hap, values_from = n, values_fill = 0) %>%
    mutate(
      total     = hap1 + hap2,
      perc_hap1 = hap1 / total,
      perc_hap2 = hap2 / total,
      chr_f     = factor(chr, levels = c(paste0("chr", 1:22), "chrX", "chrX_10"))
    ) %>%
    arrange(chr_f)
  
  hap_long_df <- hap_fraction_df %>%
    tidyr::pivot_longer(
      cols = c(perc_hap1, perc_hap2),
      names_to = "haplotype",
      values_to = "fraction"
    ) %>%
    mutate(haplotype = factor(sub("perc_", "", haplotype), levels = c("hap2", "hap1")))
  
  p_hap <- ggplot(hap_long_df, aes(x = chr_f, y = fraction, fill = haplotype)) +
    geom_col(width = 0.7, position = "stack") +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey30") +
    geom_text(
      data = hap_fraction_df,
      aes(x = chr_f, y = 1, label = total),
      inherit.aes = FALSE,
      vjust = -0.3, size = 3
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    scale_fill_manual(values = c(hap1 = "grey50", hap2 = "grey80")) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Chromosome", y = "Fraction of events", fill = "Haplotype")
  print(p_hap)
}

plot_perc_hap1 <- function(df, exlude_vec = NULL){
  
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
  
  hap_fraction_df <- df %>%
    count(chr, hap) %>%
    tidyr::pivot_wider(names_from = hap, values_from = n, values_fill = 0) %>%
    mutate(
      total     = hap1 + hap2,
      perc_hap1 = hap1 / total,
      perc_hap2 = hap2 / total,
      chr_f     = factor(chr, levels = c(paste0("chr", 1:22), "chrX", "chrX_10"))
    ) %>%
    arrange(chr_f)
  
  hap_long_df <- hap_fraction_df %>%
    tidyr::pivot_longer(
      cols = c(perc_hap1, perc_hap2),
      names_to = "haplotype",
      values_to = "fraction"
    ) %>%
    mutate(haplotype = factor(sub("perc_", "", haplotype), levels = c("hap2", "hap1")))
  
  p_hap <- ggplot(hap_long_df, aes(x = chr_f, y = fraction, fill = haplotype)) +
    geom_col(width = 0.7, position = "stack") +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey30") +
    geom_text(
      data = hap_fraction_df,
      aes(x = chr_f, y = 1, label = total),
      inherit.aes = FALSE,
      vjust = -0.3, size = 3
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0, 0.08))) +
    scale_fill_manual(values = c(hap1 = "grey50", hap2 = "grey80")) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Chromosome", y = "Fraction of events", fill = "Haplotype")
  print(p_hap)
}


