##functions to plot concordance tables



library(dplyr)
library(tidyr)
library(ggplot2)


make_concordance_table <- function(meta_pn_pair,meta_mn_pair,segment_df_PN,segment_df_MN, exclude_vec){
  segment_df_MN_sub <- segment_df_MN[segment_df_MN$sample %in% meta_mn_pair$Experiment_sample_id & segment_df_MN$focal == "n", ] %>%
    left_join(
      meta_mn_pair %>% select(Experiment_sample_id, Unique_pair_ID),
      by = c("sample" = "Experiment_sample_id")
    )
  segment_df_MN_sub$PNMN <- "MN"
  
  segment_df_PN_sub <- segment_df_PN[segment_df_PN$sample %in% meta_pn_pair$Experiment_sample_id & segment_df_PN$focal == "n", ] %>%
    left_join(
      meta_pn_pair %>% select(Experiment_sample_id, Unique_pair_ID),
      by = c("sample" = "Experiment_sample_id")
    )
  segment_df_PN_sub$PNMN <- "PN"
  
  ##filter clonal chr12 in PN
  if (!is.null(exclude_vec)) {
    
    stopifnot(length(exclude_vec) %% 4 == 0)
    
    exclude_keys <- apply(
      matrix(exclude_vec, ncol = 4, byrow = TRUE),
      1,
      paste,
      collapse = "_"
    )
    
    segment_df_PN_sub <- segment_df_PN_sub[
      !paste0(segment_df_PN_sub$chr, "_", segment_df_PN_sub$arm, "_", segment_df_PN_sub$status, "_", segment_df_PN_sub$hap) %in% exclude_keys,
    ]
  }
  
  exlude_vec <- c(c("chr10","q","gain","hap2"),c("chr12","pq","gain","hap2"))
  segment_df_paired <- rbind(segment_df_MN_sub,segment_df_PN_sub)
  
  
  #build concordance table
  
  chrs <- c(paste0("chr", c(1:22, "X")), "chrX_10")
  
  # ---------------------------------------------------------------
  # 1. Split PN and MN, exact segment representation (no arm expansion)
  # ---------------------------------------------------------------
  pn <- segment_df_paired %>%
    filter(PNMN == "PN") %>%
    group_by(pair = Unique_pair_ID, chr) %>%
    summarise(
      pn_call  = if (any(status=="loss")) "loss"
      else if (any(status=="gain")) "gain" else "neutral",
      pn_arm   = paste(sort(unique(arm)), collapse=","),
      hap_pn   = paste(sort(unique(hap[status!="neutral"])), collapse=","),
      n_pn_hap = n_distinct(hap[status!="neutral"]),   # 2 = both homologs
      .groups  = "drop"
    )
  
  mn <- segment_df_paired %>%
    filter(PNMN == "MN") %>%
    group_by(pair = Unique_pair_ID, chr) %>%
    summarise(
      mn_arm   = paste(sort(unique(arm)), collapse=","),
      hap_mn   = paste(sort(unique(hap)), collapse=","),
      n_mn_hap = n_distinct(hap),                       # 2 = both homologs
      .groups  = "drop"
    )
  
  # ---------------------------------------------------------------
  # 2. Summerise every pair x chromosome, incl. neutral/absent rows
  # ---------------------------------------------------------------
  paired_chr <- expand_grid(
    pair = unique(segment_df_paired$Unique_pair_ID),
    chr  = chrs
  ) %>%
    left_join(pn, by = c("pair", "chr")) %>%
    left_join(mn, by = c("pair", "chr")) %>%
    mutate(
      pn_call    = replace_na(pn_call, "neutral"),
      mn_present = !is.na(mn_arm),
      
      # membership test: every lost PN arm present in the MN
      arm_match  = mapply(function(pn, mn) {
        if (is.na(pn) || is.na(mn) || pn == "") return(FALSE)
        all(strsplit(pn, ",")[[1]] %in% strsplit(mn, ",")[[1]])
      }, pn_arm, mn_arm),
      
      # membership test: every lost PN haplotype present in the MN
      hap_match  = mapply(function(pn, mn) {
        if (is.na(pn) || is.na(mn) || pn == "") return(FALSE)
        all(strsplit(pn, ",")[[1]] %in% strsplit(mn, ",")[[1]])
      }, hap_pn, hap_mn),
      
      reciprocal = pn_call == "loss" & mn_present & arm_match & hap_match,
      
      # second underscore-delimited field: Noco_GAM1_8 -> GAM1, Cas9_E1_5 -> E1
      experiment = sapply(strsplit(pair, "_"), `[`, 2)
    )
  return(paired_chr)
  
}




plot_event_concordance <- function(paired_chr, out_dir, seed = 42){
  chrs <- c(paste0("chr", c(1:22, "X")), "chrX_10")
  
  # ---------------------------------------------------------------
  # Plot subsets - PN to MN
  # ---------------------------------------------------------------
  cascade <- function(d, set = "all") {
    s1 <- sum(d$pn_call == "loss")
    s2 <- sum(d$pn_call == "loss" & d$mn_present)
    s3 <- sum(d$pn_call == "loss" & d$mn_present & d$arm_match)
    s4 <- sum(d$pn_call == "loss" & d$mn_present & d$arm_match & d$hap_match)
    data.frame(set = set,
               pn_loss = s1, plus_mn = s2,
               plus_arm_match = s3, plus_hap_match = s4)
  }
  casc <- rbind(
    cascade(paired_chr, "all")) %>%
    pivot_longer(-set, names_to = "step", values_to = "n") %>%
    mutate(step = factor(step,
                         levels = c("pn_loss", "plus_mn", "plus_arm_match", "plus_hap_match"),
                         labels = c("PN loss", "+ MN present", "+ arm match", "+ hap match")))
  pdf(paste0(out_dir ,"/PNtoMN_subsets.pdf"),width = 10, height = 5)
  PNtoMN_subsets <- ggplot(casc, aes(step, n, group = set, colour = set)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2.5) +
    geom_text(aes(label = n), vjust = -1, size = 3, show.legend = FALSE) +
    expand_limits(y = 0) +
    labs(x = NULL, y = "Chromosomes", colour = NULL) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  print(PNtoMN_subsets)
  dev.off()
  # ---------------------------------------------------------------
  # Plot subsets - MN to PN
  # ---------------------------------------------------------------
  cascade_rev <- function(d) {
    s1 <- sum(d$mn_present)
    s2 <- sum(d$mn_present & d$pn_call == "loss")
    s3 <- sum(d$mn_present & d$pn_call == "loss" & d$arm_match)
    s4 <- sum(d$mn_present & d$pn_call == "loss" & d$arm_match & d$hap_match)
    data.frame(mn_present = s1, plus_pn_loss = s2,
               plus_arm_match = s3, plus_hap_match = s4)
  }
  prop_ci <- function(k, n, label) {
    ci <- binom.test(k, n)$conf.int
    data.frame(level = label, k = k, n = n, p = k / n,
               lo = ci[1], hi = ci[2])
  }
  casc <- cascade_rev(paired_chr) %>%
    pivot_longer(everything(), names_to = "step", values_to = "n") %>%
    mutate(step = factor(step,
                         levels = c("mn_present", "plus_pn_loss", "plus_arm_match", "plus_hap_match"),
                         labels = c("MN present", "+ PN loss", "+ arm match", "+ hap match")))
  pdf(paste0(out_dir ,"/MNtoPN_subsets.pdf"),width = 10, height = 5)
  MNtoPN_subsets <- ggplot(casc, aes(step, n, group = 1)) +
    geom_line(linewidth = 0.7, colour = "#3B6FB6") +
    geom_point(size = 2.5, colour = "#3B6FB6") +
    geom_text(aes(label = n), vjust = -1, size = 3) +
    expand_limits(y = 0) +
    labs(x = NULL, y = "Chromosomes") +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  print(MNtoPN_subsets)
  dev.off()
  
  
  # ---------------------------------------------------------------
  # Haplotype concordance of MN/PN reciprocal pairs
  
  ###
  conc_df <- lapply(list(all = paired_chr),
                    function(d) {
                      m <- d %>% filter(pn_call == "loss", mn_present, arm_match)
                      k <- sum(m$hap_match); n <- nrow(m)
                      bt <- binom.test(k, n, p = 0.5)      # two-sided default
                      data.frame(k = k, n = n, p = k / n,
                                 lo = bt$conf.int[1], hi = bt$conf.int[2],
                                 pval = bt$p.value)
                    }) %>% bind_rows(.id = "set")
  
  conc_df$plabel <- ifelse(conc_df$pval < 1e-3,
                           formatC(conc_df$pval, format = "e", digits = 1),
                           formatC(conc_df$pval, format = "f", digits = 3))
  
  pdf(paste0(out_dir ,"/haplotype_concordance.pdf"),width = 5, height = 10)
  
  haplotype_concordance <- ggplot(conc_df, aes(set, p)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12) +
    geom_point(size = 3) +
    geom_text(aes(label = paste0(k, "/", n)), vjust = -1.4, size = 3) +
    geom_text(aes(label = paste0("P = ", plabel), y = .3),
              size = 3, colour = "grey30") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = "Haplotype concordance") +
    theme_classic(base_size = 10)
  print(haplotype_concordance)
  dev.off()
  
  
  
  ########
  
  # ---------------------------------------------------------------
  # Reverse conditional: given MN present, was it lost from the PN?
  # denominator = chromosomes found in a micronucleus
  # ---------------------------------------------------------------
  rev_df <- paired_chr %>%
    filter(mn_present) %>%
    mutate(
      pn_lost       = pn_call == "loss",
      lost_armmatch = pn_lost & arm_match,
      lost_hapmatch = pn_lost & arm_match & hap_match,
      set           = ifelse(chr == "chr5", "chr5", "other")
    )
  
  # raw counts
  with(rev_df, table(set, pn_lost))
  
  # proportions at three levels of stringency, all on the same denominator
  rev_est <- rbind(
    prop_ci(sum(rev_df$pn_lost),       nrow(rev_df), "PN lost\n(any arm/hap)"),
    prop_ci(sum(rev_df$lost_armmatch), nrow(rev_df), "PN lost\n+ arm match"),
    prop_ci(sum(rev_df$lost_hapmatch), nrow(rev_df), "PN lost\n+ arm + hap")
  )
  rev_est$level <- factor(rev_est$level, levels = rev_est$level)
  
  pdf(paste0(out_dir ,"/P_MN_PN_loss.pdf"),width = 10, height = 10)
  P_MN_PN_loss <- ggplot(rev_est, aes(level, p)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12) +
    geom_point(size = 3) +
    geom_text(aes(label = paste0(k, "/", n)), vjust = -1.4, size = 3) +
    scale_y_continuous(limits = c(0, 1.05)) +
    labs(x = NULL, y = "P(PN loss | MN present)",
         title = "Origin of micronuclear content") +
    theme_classic(base_size = 10)
  print(P_MN_PN_loss)
  dev.off()
  
  # ---------------------------------------------------------------
  # Forward conditional: given a PN loss, did it end up in the MN?
  # denominator = chromosomes lost from the primary nucleus
  # ---------------------------------------------------------------
  fwd_df <- paired_chr %>%
    filter(pn_call == "loss") %>%
    mutate(
      in_mn         = mn_present,
      mn_armmatch   = mn_present & arm_match,
      mn_hapmatch   = mn_present & arm_match & hap_match
    )
  
  # raw counts
  table(fwd_df$in_mn)
  
  # three levels of stringency, all on the same denominator (all PN losses)
  fwd_est <- rbind(
    prop_ci(sum(fwd_df$in_mn),       nrow(fwd_df), "in MN\n(any arm/hap)"),
    prop_ci(sum(fwd_df$mn_armmatch), nrow(fwd_df), "in MN\n+ arm match"),
    prop_ci(sum(fwd_df$mn_hapmatch), nrow(fwd_df), "in MN\n+ arm + hap")
  )
  fwd_est$level <- factor(fwd_est$level, levels = fwd_est$level)
  
  pdf(paste0(out_dir ,"/P_PN_MN_gain.pdf"),width = 10, height = 10)
  P_PN_MN_gain <- ggplot(fwd_est, aes(level, p)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12) +
    geom_point(size = 3) +
    geom_text(aes(label = paste0(k, "/", n)), vjust = -1.4, size = 3) +
    scale_y_continuous(limits = c(0, 1.05)) +
    labs(x = NULL, y = "P(MN present | PN loss)",
         title = "Fate of lost chromosomes") +
    theme_classic(base_size = 10)
  print(P_PN_MN_gain)
  dev.off()
  
  
  ############
  ######## permutation test, given a chromosome is in the micronucleus, is it lost from the PN more than chance?
  ############
  
  
  
  #plot HM for MN only, PN only and reciprocal
  #filter out all PN neutral + MN neutral pairs
  mat <- paired_chr %>%
    filter(pn_call == "loss" | mn_present) %>%
    mutate(state = case_when(
      pn_call == "loss" & mn_present ~ "both",
      pn_call == "loss"              ~ "PN loss only",
      mn_present                     ~ "MN only"
    )) %>%
    mutate(chr = factor(chr, levels = chrs))
  
  
  pdf(paste0(out_dir ,"/concordance_heatmap.pdf"),width = 10, height = 10)
  concordance_hm <- ggplot(mat, aes(chr, pair, fill = state)) +
    geom_tile(colour = "grey90") +
    geom_vline(xintercept = seq_len(length(chrs) - 1) + 0.5,
               colour = "grey70", linewidth = 0.3) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_manual(values = c("both" = "#B03030",
                                 "PN loss only" = "#3B6FB6",
                                 "MN only" = "#E0A030")) +
    labs(x = NULL, y = "Pair event", fill = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5),
          axis.text.y = element_blank(),
          panel.grid = element_blank())
  print(concordance_hm)
  dev.off()
  
  ##make the permutation test; permute
  set.seed(seed)  
  observed <- sum(paired_chr$mn_present & paired_chr$pn_call == "loss")
  
  
  #permute the loss event in the pair and check how often the mn and pn co occur
  perm <- replicate(10000, {
    shuffled <- paired_chr %>%
      group_by(pair) %>%
      mutate(loss_perm = sample(pn_call == "loss")) %>%
      ungroup()
    sum(shuffled$mn_present & shuffled$loss_perm)
  })
  
  perm_p <- (1 + sum(perm >= observed)) / (1 + length(perm))
  
  
  perm_df <- data.frame(count = perm)
  
  pdf(paste0(out_dir ,"/permutation_test_pn_loss.pdf"),width = 10, height = 10)
  permutation_test_pn_loss <- ggplot(perm_df, aes(count)) +
    geom_histogram(binwidth = 1, fill = "grey80", colour = "white") +
    geom_vline(xintercept = observed, colour = "red", linewidth = 1) +
    annotate("text", x = observed, y = Inf, label = "observed",
             colour = "red", vjust = 1.5, hjust = -0.1, size = 3) +
    labs(x = "Loss / MN co-occurrences (per shuffle)",
         y = "Permutations",
         subtitle = sprintf("observed = %d,  P = %s", observed,
                            ifelse(perm_p < 1e-4, "< 1e-4",
                                   formatC(perm_p, format = "g", digits = 3)))) +
    theme_classic(base_size = 10)
  print(permutation_test_pn_loss)
  dev.off()
  
  
  return(list(
    perm_p       = perm_p,
    observed     = observed,
    concordance  = conc_df,
    reverse      = rev_est,
    forward      = fwd_est
  ))
}


