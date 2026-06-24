source('robust test of methods (separate train and test).R')
library(tidyverse)

#
counter <- 0
# Minimal scenario runner (this runs one simulation alone, but you could have for instance one that runs 100, it's up to you!)
run_one_scenario <- function(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen = Tlen,
                             sim_num=100) {
  
  # Define a helper to run one algorithm (this is not needed, but could be useful if you have many methods that run similarly!)
  run_algo_multiple <- function(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name) {
    #
    if (method_name=='focus arp'){
      res <- sim_unknown_ar_pre_foucsarp_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,p_assume=p_assume_list,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=TRUE, seed_train_start=1, seed_test_start=200)
    } else if (method_name=='focus arp unknown pre'){
      res <- sim_unknown_ar_pre_foucsarp_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,p_assume=p_assume_list,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=FALSE, seed_train_start=1, seed_test_start=200)
    } else if (method_name=='focus IID'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,p_assume=p_assume_list,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=TRUE, prewhitting=FALSE, seed_train_start=1, seed_test_start=200)
      
    } else if (method_name=='focus IID prewhiten'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,p_assume=p_assume_list,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=TRUE, prewhitting=TRUE, seed_train_start=1, seed_test_start=200)
    } else if (method_name=='focus IID unknown pre'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,p_assume=p_assume_list,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=FALSE, prewhitting=FALSE, seed_train_start=1, seed_test_start=200)
      
    } else if (method_name=='focus IID unknown pre prewhiten'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,p_assume=p_assume_list,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=FALSE, prewhitting=TRUE, seed_train_start=1, seed_test_start=200)
      
    } else if (method_name=='focus arp oracle'){
      res <- sim_test_arp_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=TRUE)
      
    } else if (method_name=='focus arp unknown pre oracle'){
      res <- sim_test_arp_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE)
      
    }
    
    # else if (method_name=='focus arp unknown pre oracle'){
    #   res <- sim_test_arp(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
    #                       p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
    #                       sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE)
    # }
    
    #
    tibble(
      ar_list = list(ar_list),
      p_assume_list=p_assume_list,
      pre_change_list=pre_change_list,
      magnitude = magnitude,
      cpt_true = cpt_pos,
      train_size = train_size,
      Tlen = Tlen,
      algo = method_name,
      stop_list = list(res$stop_list),
      sim_num_seed = list(res$sim_num_seed)
    )
  }
  
  # Run both methods
  res_arp <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp')
  res_arp_unknownpre <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp unknown pre')
  res_iid <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID')
  res_iid_prewhiten <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID prewhiten')
  res_iid_unknownpre <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID unknown pre')
  res_iid_unknownpre_prewhiten <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID unknown pre prewhiten')
  res_arp_oracle <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp oracle')
  res_arp_unknownpre_oracle <- run_algo_multiple(ar_list, p_assume_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp unknown pre oracle')
  
  #
  counter <<- counter + 1
  message("Finished scenario ", counter)
  
  #
  bind_cols(bind_rows(res_arp, res_arp_unknownpre, res_iid, res_iid_prewhiten, res_iid_unknownpre,
                      res_iid_unknownpre_prewhiten, res_arp_oracle, res_arp_unknownpre_oracle))
}








################### plot ############################
#
library(tidyverse)
library(ggh4x)
library(patchwork)
#
plot_function <- function(res_data, ar_list_val, p_assume_list_val, magnitude_val, cpt_true_val, train_size_val, Tlen_val, pre_change_list_val, selected_algos, row_var, col_var, x_l_upper){
  #
  name_list <- NULL
  #
  desired_order <- c(
    'focus arp oracle',
    'focus arp unknown pre oracle',
    'focus arp',
    'focus arp unknown pre',
    'focus IID',
    'focus IID prewhiten',
    'focus IID unknown pre',
    'focus IID unknown pre prewhiten'
  )
  
  #
  desired_ar_order <- c(
    "0.2",
    "0.5",
    "0.8",
    "0.95",
    "0.7, 0.2",
    "0.7, 0.3, -0.1"
  )
  
  #
  algo_colors <- c(
    "focus arp"                      = "#E41A1C",  # strong red
    "focus arp unknown pre"          = "#FF7F00",  # orange
    "focus arp oracle"               = "#984EA3",  # purple
    "focus arp unknown pre oracle"   = "#377EB8",  # blue
    "focus IID"                      = "#4DAF4A",  # green
    "focus IID prewhiten"            = "#A6D854",  # light green
    "focus IID unknown pre"          = "#999999",  # gray
    "focus IID unknown pre prewhiten"= "#CCCCCC"   # light gray
  )
  
  # fix ar, prechange, train size #
  cdf_data <- res_data %>%
    mutate(ar_list = factor(sapply(ar_list, paste, collapse = ", ")),
           ar_list = factor(ar_list, levels = desired_ar_order)) %>%
    unnest_longer(stop_list) %>%   # converts list column into long format
    rename(value = stop_list) %>%
    mutate(delay = value - cpt_true) %>%
    mutate(algo = factor(algo, levels = desired_order)) %>%
    filter(algo %in% selected_algos)
  
  # single steps for filter #
  if ( (pre_change_list_val != 'row_var') && (pre_change_list_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(pre_change_list == pre_change_list_val)
  }
  #
  if ( (ar_list_val != 'row_var') && (ar_list_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(ar_list %in% ar_list_val)
    name_list <- c(name_list, paste('ar =', ar_list_val))
  }
  #
  if ( (p_assume_list_val != 'row_var') && (p_assume_list_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(p_assume_list == p_assume_list_val)
    name_list <- c(name_list, paste('p assumed =', p_assume_list_val))
  }
  #
  if ( (magnitude_val != 'row_var') && (magnitude_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(magnitude == magnitude_val)
    name_list <- c(name_list, paste('magnitude =', magnitude_val))
  }
  #
  if ( (cpt_true_val != 'row_var') && (cpt_true_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(cpt_true == cpt_true_val)
    name_list <- c(name_list, paste('true change =', cpt_true_val))
  }
  #
  if ( (train_size_val != 'row_var') && (train_size_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(train_size == train_size_val)
    name_list <- c(name_list, paste('training size =', train_size_val))
  }
  #
  if ( (Tlen_val != 'row_var') && (Tlen_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(Tlen == Tlen_val)
    name_list <- c(name_list, paste('Tlen =', Tlen_val))
  }
  
  #
  facet_formula <- as.formula(paste(row_var, "~", col_var))
  
  #
  if ( (cpt_true_val != 'col_var') && (cpt_true_val != 'row_var') ){
    p <- ggplot(cdf_data, aes(x = delay, color = algo)) +
      stat_ecdf(size = 1) +
      facet_grid2(facet_formula, scales = "free_x", space='fixed', axes = "all") +
      theme_minimal() +
      theme(
        legend.position = "none"
      ) +
      labs(
        x = "detection delay",
        y = "prop. of detections",
        color = "Algorithm"
      ) +
      scale_color_manual(values = algo_colors) +
      coord_cartesian(xlim = c(-50, x_l_upper), ylim = c(0, 1))
  } else {
    p_list <- lapply(split(cdf_data, cdf_data$cpt_true),
                     function(cdf_data){
                       ggplot(cdf_data, aes(x = delay, color = algo)) +
                         stat_ecdf(size = 1) +
                         facet_grid2(facet_formula, scales = "free_x", space='fixed', axes = "all") +
                         theme_minimal() +
                         theme(
                           legend.position = "none"
                         ) +
                         labs(
                           x = "detection delay",
                           y = "prop. of detections",
                           color = "Algorithm"
                         ) +
                         scale_color_manual(values = algo_colors) +
                         coord_cartesian(xlim = c(-50, x_l_upper), ylim = c(0, 1))
                     })
    #
    p <- wrap_plots(p_list, ncol = 3, nrow = 1)
  }
  print(p + scale_color_manual(values = algo_colors))
}
