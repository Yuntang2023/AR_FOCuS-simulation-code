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
source('FoCuS AR(p) and IID sim functions.R')
library(tidyverse)
library(ggh4x)

####
counter <- 0
# Minimal scenario runner (this runs one simulation alone, but you could have for instance one that runs 100, it's up to you!)
run_one_scenario <- function(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, 
                             sim_num=100) {
  
  # Define a helper to run one algorithm (this is not needed, but could be useful if you have many methods that run similarly!)
  run_algo_multiple <- function(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name) {
    
    #
    if (method_name=='focus IID oracle'){
      res <- sim_test_iid_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=TRUE, prewhitting=FALSE)
      
    } else if (method_name=='focus IID unknown pre oracle'){
      res <- sim_test_iid_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE, prewhitting=FALSE)
      
    } else if (method_name=='focus IID prewhiten oracle'){
      res <- sim_test_iid_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=TRUE, prewhitting=TRUE)
      
    } else if (method_name=='focus IID unknown pre prewhiten oracle'){
      res <- sim_test_iid_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=length(ar_list),q_order=0,p_para=ar_list,q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE, prewhitting=TRUE)
      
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
      magnitude = magnitude,
      cpt_true = cpt_pos,
      Tlen = Tlen,
      algo = method_name,
      stop_list = list(res$stop_list),
      sim_num_seed = list(res$sim_num_seed)
    )
    #print(counter)
  }
  
  # Run both methods
  res_iid_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus IID oracle')
  res_iid_unknownpre_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus IID unknown pre oracle')
  res_iid_prewhiten_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus IID prewhiten oracle')
  res_iid_unknownpre_prewhiten_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus IID unknown pre prewhiten oracle')
  res_arp_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp oracle')
  res_arp_unknownpre_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp unknown pre oracle')
  
  #
  counter <<- counter + 1
  message("Finished scenario ", counter)
  
  #
  # bind_cols(bind_rows(res_arp_unknownpre, res_iid_unknownpre_prewhiten))
  
  #
  bind_cols(bind_rows(res_iid_oracle, res_iid_unknownpre_oracle, res_iid_prewhiten_oracle, res_iid_unknownpre_prewhiten_oracle, 
                      res_arp_oracle, res_arp_unknownpre_oracle))
}












####################################
library(tidyverse)
library(ggh4x)
library(patchwork)
#




#
plot_function <- function(res_data, ar_list_val, magnitude_val, cpt_true_val, Tlen_val, pre_change_list_val, selected_algos, row_var, col_var, x_max){
  #
  name_list <- NULL
  #
  desired_order <- c(
    'focus arp oracle',
    'focus arp unknown pre oracle',
    'focus IID oracle',
    'focus IID prewhiten oracle',
    'focus IID unknown pre oracle',
    'focus IID unknown pre prewhiten oracle'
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
    "focus arp oracle"                      = "#984EA3",  # purple
    "focus arp unknown pre oracle"          = "#377EB8",  # blue
    "focus IID oracle"                      = "#4DAF4A",  # green
    "focus IID prewhiten oracle"            = "#A6D854",  # light green
    "focus IID unknown pre oracle"          = "#999999",  # gray
    "focus IID unknown pre prewhiten oracle"= "#CCCCCC"   # light gray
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
      coord_cartesian(xlim = c(-25, x_max), ylim = c(0, 1))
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
                         coord_cartesian(xlim = c(-25, x_max), ylim = c(0, 1))
                       #coord_cartesian(xlim = c(-50, Tlen-unique(cdf_data$cpt_true) + 1), ylim = c(0, 1))
                     })
    #
    p <- wrap_plots(p_list, ncol = 3, nrow = 1)
  }
  #
  print(p + scale_color_manual(values = algo_colors))
}
















# #
# plot_function <- function(res_data, ar_list_val, magnitude_val, cpt_true_val, Tlen_val, pre_change_list_val, selected_algos, row_var, col_var, x_max){
#   #
#   name_list <- NULL
#   #
#   desired_order <- c(
#     'focus arp oracle',
#     'focus arp unknown pre oracle',
#     'focus IID oracle',
#     'focus IID prewhiten oracle',
#     'focus IID unknown pre oracle',
#     'focus IID unknown pre prewhiten oracle'
#   )
#   
#   #
#   desired_ar_order <- c(
#     "0.2",
#     "0.5",
#     "0.8",
#     "0.95",
#     "0.7, 0.2",
#     "0.7, 0.3, -0.1"
#   )
#   
#   #
#   algo_colors <- c(
#     "focus arp oracle"                      = "#984EA3",  # purple
#     "focus arp unknown pre oracle"          = "#377EB8",  # blue
#     "focus IID oracle"                      = "#4DAF4A",  # green
#     "focus IID prewhiten oracle"            = "#A6D854",  # light green
#     "focus IID unknown pre oracle"          = "#999999",  # gray
#     "focus IID unknown pre prewhiten oracle"= "#CCCCCC"   # light gray
#   )
#   
#   # fix ar, prechange, train size #
#   cdf_data <- res_data %>%
#     mutate(ar_list = factor(sapply(ar_list, paste, collapse = ", ")),
#            ar_list = factor(ar_list, levels = desired_ar_order)) %>%
#     unnest_longer(stop_list) %>%   # converts list column into long format
#     rename(value = stop_list) %>%
#     mutate(delay = value - cpt_true) %>%
#     mutate(algo = factor(algo, levels = desired_order)) %>%
#     filter(algo %in% selected_algos)
#   
#   # single steps for filter #
#   if ( (pre_change_list_val != 'row_var') && (pre_change_list_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(pre_change_list == pre_change_list_val)
#   }
#   #
#   if ( (ar_list_val != 'row_var') && (ar_list_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(ar_list %in% ar_list_val)
#     name_list <- c(name_list, paste('ar =', ar_list_val))
#   }
#   #
#   if ( (magnitude_val != 'row_var') && (magnitude_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(magnitude == magnitude_val)
#     name_list <- c(name_list, paste('magnitude =', magnitude_val))
#   }
#   #
#   if ( (cpt_true_val != 'row_var') && (cpt_true_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(cpt_true == cpt_true_val)
#     name_list <- c(name_list, paste('true change =', cpt_true_val))
#   }
#   #
#   if ( (Tlen_val != 'row_var') && (Tlen_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(Tlen == Tlen_val)
#     name_list <- c(name_list, paste('Tlen =', Tlen_val))
#   }
#   
#   #
#   facet_formula <- as.formula(paste(row_var, "~", col_var))
#   
#   #
#   if ( (cpt_true_val != 'col_var') && (cpt_true_val != 'row_var') ){
#     p <- ggplot(cdf_data, aes(x = delay, color = algo)) +
#       stat_ecdf(size = 1) +               
#       facet_grid2(facet_formula, scales = "free_x", space='fixed', axes = "all") +
#       theme_minimal() +
#       theme(
#         panel.spacing = unit(1, "cm")
#       ) +
#       labs(
#         title = paste(name_list[1], ',', name_list[2]),
#         x = "detection delay",
#         y = "prop. of detections",
#         color = "Algorithm"
#       ) +
#       coord_cartesian(xlim = c(-50, x_max), ylim = c(0, 1))
#   } else {
#     p_list <- lapply(split(cdf_data, cdf_data$cpt_true), 
#                      function(cdf_data){
#                        ggplot(cdf_data, aes(x = delay, color = algo)) +
#                          stat_ecdf(size = 1) +
#                          facet_grid2(facet_formula, scales = "free_x", space='fixed', axes = "all") +
#                          theme_minimal() +
#                          theme(
#                            panel.spacing = unit(1, "cm"),
#                          ) +
#                          labs(
#                            title = paste(name_list[1], ', ', name_list[2]),
#                            x = "detection delay",
#                            y = "prop. of detections",
#                            color = "Algorithm"
#                          ) +
#                          scale_color_manual(values = algo_colors) +
#                          coord_cartesian(xlim = c(-50, x_max), ylim = c(0, 1))
#                        #coord_cartesian(xlim = c(-50, Tlen-unique(cdf_data$cpt_true) + 1), ylim = c(0, 1))
#                      })
#     #
#     p <- wrap_plots(p_list, ncol = 3, nrow = 1)
#   }
#   #
#   print(p + scale_color_manual(values = algo_colors))
# }



# plot_function <- function(res_data, ar_list_val, magnitude_val, cpt_true_val, Tlen_val, pre_change_list_val, selected_algos, row_var, col_var, x_max){
#   #
#   name_list <- NULL
#   #
#   desired_order <- c(
#     'focus arp oracle',
#     'focus arp unknown pre oracle',
#     'focus IID oracle',
#     'focus IID prewhiten oracle',
#     'focus IID unknown pre oracle',
#     'focus IID unknown pre prewhiten oracle'
#   )
#   
#   #
#   algo_colors <- c(
#     "focus arp oracle"                      = "#984EA3",  # purple
#     "focus arp unknown pre oracle"          = "#377EB8",  # blue
#     "focus IID oracle"                      = "#4DAF4A",  # green
#     "focus IID prewhiten oracle"            = "#A6D854",  # light green
#     "focus IID unknown pre oracle"          = "#999999",  # gray
#     "focus IID unknown pre prewhiten oracle"= "#CCCCCC"   # light gray
#   )
#   
#   # fix ar, prechange, train size #
#   cdf_data <- res_data %>%
#     mutate(ar_list = factor(sapply(ar_list, paste, collapse = ", "))) %>%
#     unnest_longer(stop_list) %>%   # converts list column into long format
#     rename(value = stop_list) %>%
#     mutate(delay = value - cpt_true) %>%
#     mutate(algo = factor(algo, levels = desired_order)) %>%
#     filter(algo %in% selected_algos)
#   
#   # single steps for filter #
#   if ( (pre_change_list_val != 'row_var') && (pre_change_list_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(pre_change_list == pre_change_list_val)
#   }
#   #
#   if ( (ar_list_val != 'row_var') && (ar_list_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(ar_list %in% ar_list_val)
#     name_list <- c(name_list, paste('ar =', ar_list_val))
#   }
#   #
#   if ( (magnitude_val != 'row_var') && (magnitude_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(magnitude == magnitude_val)
#     name_list <- c(name_list, paste('magnitude =', magnitude_val))
#   }
#   #
#   if ( (cpt_true_val != 'row_var') && (cpt_true_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(cpt_true == cpt_true_val)
#     name_list <- c(name_list, paste('true change =', cpt_true_val))
#   }
#   #
#   if ( (Tlen_val != 'row_var') && (Tlen_val != 'col_var') ) {
#     cdf_data <- cdf_data %>% filter(Tlen == Tlen_val)
#     name_list <- c(name_list, paste('Tlen =', Tlen_val))
#   }
#   
#   #
#   facet_formula <- as.formula(paste(row_var, "~", col_var))
#   
#   #
#   if ( (cpt_true_val != 'col_var') && (cpt_true_val != 'row_var') ){
#     p <- ggplot(cdf_data, aes(x = delay, color = algo)) +
#       stat_ecdf(size = 1) +               
#       facet_grid2(facet_formula, scales = "free_x", space='fixed', axes = "all") +
#       theme_minimal() +
#       theme(
#         panel.spacing = unit(1, "cm")
#       ) +
#       labs(
#         title = paste(name_list[1], ',', name_list[2]),
#         x = "detection delay",
#         y = "prop. of detections",
#         color = "Algorithm"
#       ) +
#       coord_cartesian(xlim = c(-50, x_max), ylim = c(0, 1))
#   } else {
#     p_list <- lapply(split(cdf_data, cdf_data$cpt_true), 
#                      function(cdf_data){
#                        ggplot(cdf_data, aes(x = delay, color = algo)) +
#                          stat_ecdf(size = 1) +
#                          facet_grid2(facet_formula, scales = "free_x", space='fixed', axes = "all") +
#                          theme_minimal() +
#                          theme(
#                            panel.spacing = unit(1, "cm"),
#                          ) +
#                          labs(
#                            title = paste(name_list[1], ', ', name_list[2]),
#                            x = "detection delay",
#                            y = "prop. of detections",
#                            color = "Algorithm"
#                          ) +
#                          scale_color_manual(values = algo_colors) +
#                          coord_cartesian(xlim = c(-50, x_max), ylim = c(0, 1))
#                        #coord_cartesian(xlim = c(-50, Tlen-unique(cdf_data$cpt_true) + 1), ylim = c(0, 1))
#                      })
#     #
#     p <- wrap_plots(p_list, ncol = 3, nrow = 1)
#   }
#   #
#   print(p + scale_color_manual(values = algo_colors))
# }




