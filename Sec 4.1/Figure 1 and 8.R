source('scneario grid sim function (oracle compare).R')

# AR(1) #
# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.2,0.0), c(0.5,0.0), c(0.8,0.0), c(0.95,0.0)),
  pre_change_list = c(0),
  magnitude = c(5),
  cpt_pos   = c(5000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
counter <- 0
oracle_para_sim_1_1 <- pmap_dfr(sims_table, run_one_scenario)
save(oracle_para_sim_1_1, file='oracle_para_sim_1_1.Rdata')

#
mag <- 5
#
selected_algos <- c('focus arp oracle',
                    'focus arp unknown pre oracle',
                    'focus IID oracle',
                    'focus IID prewhiten oracle',
                    'focus IID unknown pre oracle',
                    'focus IID unknown pre prewhiten oracle')


selected_algos_inpaper <- c('focus arp unknown pre oracle',
                            'focus IID unknown pre oracle',
                            'focus IID unknown pre prewhiten oracle')



##################
load("oracle_para_sim_1_1.Rdata")
sim_p_1_1 <- plot_function(res_data=oracle_para_sim_1_1, ar_list_val='col_var', magnitude_val='row_var', cpt_true_val=5000, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='magnitude', 
                           col_var='ar_list',x_max = 100) + theme(aspect.ratio = 1)

sim_p_1_1
ggsave('sim_p_1_1.pdf',plot=sim_p_1_1, scale=1,width = 20,height=5)


#
load('oracle_para_sim_1_1.Rdata')
sim_p_1_1_inpaper <- plot_function(res_data=oracle_para_sim_1_1, ar_list_val='col_var', magnitude_val='row_var', cpt_true_val=5e3, 
                                   Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, 
                                   row_var='magnitude', col_var='ar_list',x_max = 100) + theme(aspect.ratio = 1)
sim_p_1_1_inpaper
ggsave('sim_p_1_1_inpaper.pdf',plot=sim_p_1_1_inpaper, scale=1,width = 20,height=5)










################### AR(2) and AR(3) #######################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.7,0.2), c(0.7,0.3,-0.1)),
  pre_change_list = c(0),
  magnitude = c(5),
  cpt_pos   = c(5000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
oracle_para_sim_1_2 <- pmap_dfr(sims_table, run_one_scenario)
save(oracle_para_sim_1_2, file='oracle_para_sim_1_2.Rdata')


#
mag <- 5
#
selected_algos <- c('focus arp oracle',
                    'focus arp unknown pre oracle',
                    'focus IID oracle',
                    'focus IID prewhiten oracle',
                    'focus IID unknown pre oracle',
                    'focus IID unknown pre prewhiten oracle')

selected_algos_inpaper <- c('focus arp unknown pre oracle',
                            'focus IID unknown pre oracle',
                            'focus IID unknown pre prewhiten oracle')
                            


##################
# in appendix #
load('oracle_para_sim_1_2.Rdata')
sim_p_1_2 <- plot_function(res_data=oracle_para_sim_1_2, ar_list_val='col_var', magnitude_val='row_var', cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, 
                           row_var='magnitude', col_var='ar_list',x_max = 200) + theme(aspect.ratio = 1)
sim_p_1_2
ggsave('sim_p_1_2.pdf',plot=sim_p_1_2, scale=1,width = 10,height=5)


# in paper #
load('oracle_para_sim_1_2.Rdata')
sim_p_1_2_inpaper <- plot_function(res_data=oracle_para_sim_1_2, ar_list_val='col_var', magnitude_val='row_var', cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, 
                           row_var='magnitude', col_var='ar_list',x_max = 200) + theme(aspect.ratio = 1)
ggsave('sim_p_1_2_inpaper.pdf',plot=sim_p_1_2_inpaper, scale=1,width = 10 ,height=5)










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
  p + scale_color_manual(values = algo_colors)
}



















