###############
##################
load('multiple_para_sim_2_2.Rdata')
load('multiple_para_sim_2_2_add8e3.Rdata')

# delete 2000 and add 8000 #


multiple_para_sim_2_2 <- multiple_para_sim_2_2 %>% filter(train_size != 2000)
multiple_para_sim_2_2 <- bind_rows(multiple_para_sim_2_2, multiple_para_sim_2_2_add8e3)
view(multiple_para_sim_2_2)



##################
mag <- 5
load('multiple_para_sim_3_2.Rdata')
load('multiple_para_sim_3_2_add8e3.Rdata')

# delete 2000 and add 8000 #
multiple_para_sim_3_2 <- multiple_para_sim_3_2 %>% filter(train_size != 2000)
multiple_para_sim_3_2 <- bind_rows(multiple_para_sim_3_2, multiple_para_sim_3_2_add8e3)
view(multiple_para_sim_3_2)




##########
p_known_results <- multiple_para_sim_2_2 %>% filter(algo%in% c('focus arp', 'focus arp unknown pre')) %>% select(-sim_num_seed) %>%
  mutate(algo = paste(algo, "(p known)"))
p_unknown_results <- multiple_para_sim_3_2 %>% filter(!(algo%in% c('focus arp oracle', 'focus arp unknown pre oracle')))


# combine to new #
p_unknown_add_known <- bind_rows(
  p_known_results,
  p_unknown_results
)

#
view(p_unknown_add_known)




#
selected_algos <- c( 'focus arp (p known)',
                     'focus arp unknown pre (p known)',
                     'focus arp',
                     'focus arp unknown pre',
                     'focus IID',
                     'focus IID prewhiten',
                     'focus IID unknown pre',
                     'focus IID unknown pre prewhiten')

#
selected_algos_inpaper <- c('focus IID unknown pre',
                            'focus IID unknown pre prewhiten',
                            'focus arp unknown pre',
                            'focus arp unknown pre (p known)')


##################
mag <- 5

#
sim_p_3_2_add_p_known <- plot_function(res_data=p_unknown_add_known, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)
#
#
sim_p_3_2_add_p_known_inpaper <- plot_function(res_data=p_unknown_add_known, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='train_size',x_max = 500)
#

# #
ggsave('sim_p_3_2_add_p_known.pdf',plot=sim_p_3_2_add_p_known, scale=1,width = 10,height=5)
ggsave('sim_p_3_2_add_p_known_inpaper.pdf',plot=sim_p_3_2_add_p_known_inpaper, scale=1,width = 10,height=5)








plot_function <- function(res_data, ar_list_val, train_size_val, magnitude_val,
                          cpt_true_val, Tlen_val, pre_change_list_val,
                          selected_algos, row_var, col_var, x_max){
  
  name_list <- NULL
  
  desired_order <- c(
    'focus arp (p known)',
    'focus arp unknown pre (p known)',
    'focus arp',
    'focus arp unknown pre',
    'focus IID',
    'focus IID prewhiten',
    'focus IID unknown pre',
    'focus IID unknown pre prewhiten'
  )
  
  desired_ar_order <- c(
    "0.2", "0.5", "0.8", "0.95",
    "0.7, 0.2",
    "0.7, 0.3, -0.1"
  )
  
  algo_colors <- c(
    "focus arp"                         = "#E41A1C",
    "focus arp unknown pre"             = "#FF7F00",
    "focus arp (p known)"               = "#E41A1C",
    "focus arp unknown pre (p known)"   = "#FF7F00",
    "focus IID"                         = "#4DAF4A",
    "focus IID prewhiten"               = "#A6D854",
    "focus IID unknown pre"             = "#999999",
    "focus IID unknown pre prewhiten"   = "#CCCCCC"
  )
  
  algo_linetypes <- c(
    "focus arp"                         = "solid",
    "focus arp unknown pre"             = "solid",
    "focus arp (p known)"               = "dashed",
    "focus arp unknown pre (p known)"   = "dashed",
    "focus IID"                         = "solid",
    "focus IID prewhiten"               = "solid",
    "focus IID unknown pre"             = "solid",
    "focus IID unknown pre prewhiten"   = "solid"
  )
  
  cdf_data <- res_data %>%
    mutate(
      ar_list = factor(sapply(ar_list, paste, collapse = ", ")),
      ar_list = factor(ar_list, levels = desired_ar_order)
    ) %>%
    unnest_longer(stop_list) %>%
    rename(value = stop_list) %>%
    mutate(delay = value - cpt_true) %>%
    mutate(algo = factor(algo, levels = desired_order)) %>%
    filter(algo %in% selected_algos)
  
  if ((pre_change_list_val != 'row_var') && (pre_change_list_val != 'col_var')) {
    cdf_data <- cdf_data %>% filter(pre_change_list == pre_change_list_val)
  }
  
  if ((ar_list_val != 'row_var') && (ar_list_val != 'col_var')) {
    cdf_data <- cdf_data %>% filter(ar_list %in% ar_list_val)
    name_list <- c(name_list, paste('ar =', ar_list_val))
  }
  
  if ((magnitude_val != 'row_var') && (magnitude_val != 'col_var')) {
    cdf_data <- cdf_data %>% filter(magnitude == magnitude_val)
    name_list <- c(name_list, paste('magnitude =', magnitude_val))
  }
  
  if ((cpt_true_val != 'row_var') && (cpt_true_val != 'col_var')) {
    cdf_data <- cdf_data %>% filter(cpt_true == cpt_true_val)
    name_list <- c(name_list, paste('true change =', cpt_true_val))
  }
  
  if ((train_size_val != 'row_var') && (train_size_val != 'col_var')) {
    cdf_data <- cdf_data %>% filter(train_size == train_size_val)
    name_list <- c(name_list, paste('training size =', train_size_val))
  }
  
  if ((Tlen_val != 'row_var') && (Tlen_val != 'col_var')) {
    cdf_data <- cdf_data %>% filter(Tlen == Tlen_val)
    name_list <- c(name_list, paste('Tlen =', Tlen_val))
  }
  
  facet_formula <- as.formula(paste(row_var, "~", col_var))
  
  if ((cpt_true_val != 'col_var') && (cpt_true_val != 'row_var')) {
    
    p <- ggplot(cdf_data, aes(x = delay, color = algo, linetype = algo)) +
      stat_ecdf(size = 1) +
      facet_grid2(facet_formula, scales = "free_x", space = 'fixed', axes = "all") +
      theme_minimal() +
      theme(
        legend.position = "none"
      ) +
      labs(
        x = "detection delay",
        y = "prop. of detections",
        color = "Algorithm",
        linetype = "Algorithm"
      ) +
      scale_color_manual(values = algo_colors) +
      scale_linetype_manual(values = algo_linetypes) +
      coord_cartesian(xlim = c(-50, x_max), ylim = c(0, 1))
    
  } else {
    
    p_list <- lapply(split(cdf_data, cdf_data$cpt_true), function(cdf_data) {
      ggplot(cdf_data, aes(x = delay, color = algo, linetype = algo)) +
        stat_ecdf(size = 1) +
        facet_grid2(facet_formula, scales = "free_x", space = 'fixed', axes = "all") +
        theme_minimal() +
        theme(
          legend.position = "none"
        ) +
        labs(
          x = "detection delay",
          y = "prop. of detections",
          color = "Algorithm",
          linetype = "Algorithm"
        ) +
        scale_color_manual(values = algo_colors) +
        scale_linetype_manual(values = algo_linetypes) +
        coord_cartesian(xlim = c(-50, x_max), ylim = c(0, 1))
    })
    
    p <- wrap_plots(p_list, ncol = 3, nrow = 1)
  }
  
  print(p)
}









