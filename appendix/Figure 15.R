##########################################################
source('FoCuS AR(p) and IID sim functions.R')
source('train and test for FoCuS (separate train and test).R')
source('update arfocus R code 2.0 (use y_pre for known).R')

#
# # test parameters table #
# sims_table <- expand.grid(
#   ar_assume_list = list(c(0.0,0.0), c(0.1,0.0), c(0.3,0.0), c(0.5,0.0), c(0.7,0.0), c(0.9,0.0)),
#   pre_change_list = c(25),
#   magnitude = c(0.5, 1, 3, 5),
#   cpt_pos   = c(250, 500, 900),
#   Tlen=1000
# ) #|> mutate(seed = sim_id + 1000) # we add this for the seed reproducibility


# test parameters table #
sims_table <- expand.grid(
  ar_assume_list = list(c(0.0), c(0.1), c(0.3), c(0.5), c(0.7), c(0.9)),
  pre_change_list = c(0),
  magnitude = c(0.5, 1, 3, 5),
  cpt_pos   = c(5000),
  Tlen=1e4
) #|> mutate(seed = sim_id + 1000) # we add this for the seed reproducibility


#
counter <- 0
# Minimal scenario runner (this runs one simulation alone, but you could have for instance one that runs 100, it's up to you!)
run_one_scenario <- function(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen,
                             sim_num=100) {

  # Define a helper to run one algorithm (this is not needed, but could be useful if you have many methods that run similarly!)
  run_algo_multiple <- function(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name, sim_num=sim_num) {
    #
    if (method_name=='focus arp'){
      res <- sim_test_arp_arassume_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=1,q_order=0,p_para=c(0.0),q_para=NULL,sd=1, ar_assume = ar_assume_list,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=TRUE)
      
    } else if (method_name=='focus arp unknown pre') {
      res <- sim_test_arp_arassume_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=1,q_order=0,p_para=c(0.0),q_para=NULL,sd=1, ar_assume = ar_assume_list,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE)
      
    } else if (method_name=='focus iid'){
      res <- sim_test_iid_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=1,q_order=0,p_para=c(0.0),q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=TRUE, prewhitting = FALSE)

    } else if (method_name=='focus iid unknown pre'){
      res <- sim_test_iid_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                          p_order=1,q_order=0,p_para=c(0.0),q_para=NULL,sd=1,
                          sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE, prewhitting = FALSE)
      
    } else if (method_name=='focus arp oracle'){
      res <- sim_test_arp_arassume_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                                   p_order=1,q_order=0,p_para=c(0.0),q_para=NULL,sd=1, ar_assume = c(0.0),
                                   sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=TRUE)
      
    } else if (method_name=='focus arp unknown pre oracle'){
      res <- sim_test_arp_arassume_parale(n=Tlen,real_changes=cpt_pos,pre_change=pre_change_list,post_change=pre_change_list+magnitude,
                                   p_order=1,q_order=0,p_para=c(0.0),q_para=NULL,sd=1, ar_assume = c(0.0),
                                   sim_num=sim_num, quantile_val=0.95, seed_train_start=1, seed_test_start=200, known_prechange=FALSE)
    }


    #
    tibble(
      ar_assume_list = list(ar_assume_list),
      pre_change_list = pre_change_list,
      magnitude = magnitude,
      cpt_true = cpt_pos,
      Tlen = Tlen,
      algo = method_name,
      stop_list = list(res$stop_list),
    )
  }

  # Run both methods
  res_arp_known <- run_algo_multiple(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp', sim_num=sim_num)
  #
  res_arp_unknown <- run_algo_multiple(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp unknown pre', sim_num=sim_num)
  #
  res_iid_known <- run_algo_multiple(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus iid', sim_num=sim_num)
  #
  res_iid_unknown <- run_algo_multiple(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus iid unknown pre', sim_num=sim_num)
  #
  res_arp_oracle <- run_algo_multiple(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp oracle', sim_num=sim_num)
  #
  res_arp_unknownpre_oracle <- run_algo_multiple(ar_assume_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp unknown pre oracle', sim_num=sim_num)
  
  #
  counter <<- counter + 1
  message("Finished scenario ", counter)

  #
  bind_cols(bind_rows(res_arp_known, res_arp_unknown, res_iid_known, res_iid_unknown, res_arp_oracle, res_arp_unknownpre_oracle))
}
# run sim #
tot_res_powerloss <- pmap_dfr(sims_table, run_one_scenario)
# save #
save(tot_res_powerloss, file='tot_res_powerloss.Rdata')








########## all methods ##############
#
selected_algos <- c(
  'focus arp oracle',
  'focus arp unknown pre oracle',
  'focus arp',
  'focus arp unknown pre',
  'focus iid',
  'focus iid unknown pre',
)


#
selected_algos_inpaper <- c('focus arp unknown pre',
                            'focus iid unknown pre')





# appendix #
p1 <- plot_function(res_data=tot_res_powerloss, ar_assume_list_val='row_var', magnitude_val='col_var', cpt_true_val=5e3, pre_change_list_val=0, 
                    selected_algos=selected_algos, row_var='ar_assume_list', col_var='magnitude', x_l_upper=1000)

#
ggsave('ar_assum_iid_mag.pdf',plot=p1, scale=1,width = 15,height=7.5)





# vary ar and magnitude #
p1_inpaper <- plot_function(res_data=tot_res_powerloss, ar_assume_list_val='row_var', magnitude_val='col_var', cpt_true_val=5e3, pre_change_list_val=0, 
                            selected_algos=selected_algos_inpaper, row_var='ar_assume_list', col_var='magnitude', x_l_upper=1000)

#
ggsave('ar_assum_iid_mag_inpaper.pdf',plot=p1_inpaper, scale=1,width = 15,height=7.5)




















######################## plot #############################
library(tidyverse)
library(ggh4x)
library(patchwork)
# load #
load('tot_res_powerloss.Rdata')
tot_res_powerloss_new <- tot_res_powerloss |>
  dplyr::mutate(
    ar_assume_list = purrr::map(ar_assume_list, function(x) {
      # If both entries are zero → return a single numeric 0.0
      if (all(x == 0)) {
        return(0.0)
      }
      # Otherwise return the first element
      x[1]
    })
  )

tot_res_powerloss_new2 <- tot_res_powerloss_new |>
  dplyr::mutate(
    algo = dplyr::case_when(
      algo == "focus iid" ~ "focus IID",
      algo == "focus iid unknown pre" ~ "focus IID unknown pre",
      TRUE ~ algo
    )
  )

#
plot_function <- function(res_data, ar_assume_list_val, magnitude_val, cpt_true_val, pre_change_list_val, selected_algos, row_var, col_var, x_l_upper){
  #
  desired_order <- c(
    'focus arp oracle',
    'focus arp unknown pre oracle',
    'focus arp',
    'focus arp unknown pre',
    'focus iid',
    'focus iid unknown pre'
  )
  
  #
  algo_colors <- c(
    "focus arp oracle"               = "#984EA3",  # purple
    "focus arp unknown pre oracle"                  = "#377EB8",  # blue
    "focus arp"                      = "#E41A1C",  # strong red
    "focus arp unknown pre"          = "#FF7F00",  # orange
    "focus iid"                      = "#4DAF4A",  # green
    "focus iid unknown pre"          = "#999999"   # gray
  )
  
  # fix ar, prechange, train size #
  cdf_data <- res_data %>%
    mutate(ar_assume_list = factor(sapply(ar_assume_list, paste, collapse = ", "))) %>%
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
  if ( (ar_assume_list_val != 'row_var') && (ar_assume_list_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(ar_assume_list %in% ar_assume_list_val)
  }
  #
  if ( (magnitude_val != 'row_var') && (magnitude_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(magnitude == magnitude_val)
  }
  #
  if ( (cpt_true_val != 'row_var') && (cpt_true_val != 'col_var') ) {
    cdf_data <- cdf_data %>% filter(cpt_true == cpt_true_val)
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




















