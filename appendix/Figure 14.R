# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.7,0.3,-0.1), c(0.8,0.4,-0.2,-0.1)),
  p_max_list = c(2,10),
  pre_change_list = c(0),
  magnitude = c(5),
  cpt_pos   = c(5000),
  train_size = c(4000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) # we add this for the seed reproducibility

# run sim #
sim_add_robust_pmax_compare <- pmap_dfr(sims_table, run_one_scenario)

# save #
save(sim_add_robust_pmax_compare, file='sim_add_robust_pmax_compare.Rdata')



##########################
selected_algos <- c('focus arp oracle',
                    'focus arp unknown pre oracle',
                    'focus arp',
                    'focus arp unknown pre',
                    'focus IID',
                    'focus IID prewhiten',
                    'focus IID unknown pre',
                    'focus IID unknown pre prewhiten')
#
selected_algos_inpaper <- c(
  'focus arp unknown pre oracle',
  'focus arp unknown pre',
  'focus IID unknown pre',
  'focus IID unknown pre prewhiten'
)


# plot in appendix #
load('sim_add_robust_pmax_compare.Rdata')
#
robust_pmax_compare <- plot_function(res_data=sim_add_robust_pmax_compare, ar_list_val='row_var', p_max_list_val='col_var', magnitude_val=5, 
                                     cpt_true_val=5000, train_size_val=4000, Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='p_max_list',
                                     x_l_upper=500)
#
ggsave('robust_pmax_compare.pdf',plot=robust_pmax_compare, scale=1,width = 10,height=5)


# in paper #
robust_pmax_compare_inpaper <- plot_function(res_data=sim_add_robust_pmax_compare, ar_list_val='row_var', p_max_list_val='col_var', magnitude_val=5, 
                                     cpt_true_val=5000, train_size_val=4000, Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='p_max_list',
                                     x_l_upper=500)
#
ggsave('robust_pmax_compare_inpaper.pdf',plot=robust_pmax_compare_inpaper, scale=1,width = 10,height=5)


















######################### multiepl sim function ##########################

# # set cores #
# # Load required packages
# library(future)
# library(furrr)
# 
# # Detect all available cores
# total_cores <- parallel::detectCores(logical = TRUE)
# cat("Using", total_cores, "cores for parallel processing.\n")
# 
# # Set up the parallel plan
# # multisession works on all platforms
# plan(multisession, workers = total_cores)

#
source('unknown p method (separate train and test).R')
source('update arfocus R code 2.0 (use y_pre for known).R')
library(tidyverse)
library(ggh4x)


# sims_table <- expand.grid(
#   ar_list = list(c(0.3), c(0.5), c(0.7), c(0.9), c(0.7,0.2), c(0.7,0.3,-0.1)),
#   #ar_list = list(c(0.3)),
#   pre_change_list = c(50),
#   magnitude = c(7),
#   cpt_pos   = c(900),
#   train_size = c(100),
#   Tlen      = 1e3
# ) #|> mutate(seed = sim_id + 1000) # we add this for the seed reproducibility


counter <- 0
# Minimal scenario runner (this runs one simulation alone, but you could have for instance one that runs 100, it's up to you!)
run_one_scenario <- function(ar_list, pre_change_list, magnitude, cpt_pos, train_size, p_max_list, Tlen = Tlen, 
                             sim_num=100, aic=TRUE) {
  
  # Define a helper to run one algorithm (this is not needed, but could be useful if you have many methods that run similarly!)
  run_algo_multiple <- function(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name, p_max_list) {
    #
    if (method_name=='focus arp'){
      res <- sim_unknown_ar_pre_foucsarp_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1, p.max=p_max_list, aic = aic,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=TRUE, seed_train_start=1, seed_test_start=200)
    } else if (method_name=='focus arp unknown pre'){
      res <- sim_unknown_ar_pre_foucsarp_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1, p.max=p_max_list, aic = aic,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=FALSE, seed_train_start=1, seed_test_start=200)
    } else if (method_name=='focus IID'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1, p.max=p_max_list, aic = aic,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=TRUE, prewhitting=FALSE, seed_train_start=1, seed_test_start=200)
      
    } else if (method_name=='focus IID prewhiten'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1, p.max=p_max_list, aic = aic,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=TRUE, prewhitting=TRUE, seed_train_start=1, seed_test_start=200)
      
    } else if (method_name=='focus IID unknown pre'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1, p.max=p_max_list, aic = aic,
                                         sim_num=sim_num, quantile_val=0.95, pre_known=FALSE, prewhitting=FALSE, seed_train_start=1, seed_test_start=200)
      
    } else if (method_name=='focus IID unknown pre prewhiten'){
      res <- sim_unknown_ar_pre_foucsiid_parale(n=Tlen,n_train=train_size,real_changes=cpt_pos,pre_change=pre_change_list,
                                         post_change=pre_change_list+magnitude,
                                         p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1, p.max=p_max_list, aic = aic,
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
    
    #
    tibble(
      ar_list = list(ar_list),
      pre_change_list=pre_change_list,
      p_max_list=p_max_list,
      magnitude = magnitude,
      cpt_true = cpt_pos,
      train_size = train_size,
      Tlen = Tlen,
      algo = method_name,
      stop_list = list(res$stop_list)
    )
    #print(counter)
  }
  
  # Run both methods
  res_arp <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp', p_max_list)
  res_arp_unknownpre <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp unknown pre', p_max_list)
  res_iid <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID', p_max_list)
  res_iid_prewhiten <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID prewhiten', p_max_list)
  res_iid_unknownpre <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID unknown pre', p_max_list)
  res_iid_unknownpre_prewhiten <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus IID unknown pre prewhiten', p_max_list)
  res_arp_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp oracle', p_max_list)
  res_arp_unknownpre_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, train_size, Tlen, method_name='focus arp unknown pre oracle', p_max_list)
  
  #
  counter <<- counter + 1
  message("Finished scenario ", counter)
  
  #
  bind_cols(bind_rows(res_arp, res_arp_unknownpre, res_iid, res_iid_prewhiten, 
                      res_iid_unknownpre, res_iid_unknownpre_prewhiten, res_arp_oracle, res_arp_unknownpre_oracle))
}










################### plot function ############################
#
library(tidyverse)
library(ggh4x)
library(patchwork)
#
plot_function <- function(res_data, ar_list_val, p_max_list_val, magnitude_val, cpt_true_val, train_size_val, Tlen_val, pre_change_list_val, selected_algos, row_var, col_var, x_l_upper){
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
    "0.7, 0.3, -0.1",
    "0.8, 0.4, -0.2, -0.1"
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
  if ( (p_max_list_val != 'row_var') && (p_max_list_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(p_max_list == p_max_list_val)
    name_list <- c(name_list, paste('p max =', p_max_list_val))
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







