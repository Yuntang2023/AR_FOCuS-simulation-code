source('scneario grid sim function (robust p test).R')
source('update arfocus R code 2.0 (use y_pre for known).R')
library(tidyverse)

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95), c(0.7,0.2), c(0.7,0.3,-0.1)),
  p_assume_list = c(1,2,3,5),
  pre_change_list = c(0),
  magnitude = c(5),
  cpt_pos   = c(5000),
  train_size = c(4000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) # we add this for the seed reproducibility

# run sim #
sim_add_robust <- pmap_dfr(sims_table, run_one_scenario)

# save #
save(sim_add_robust, file='sim_add_robust.Rdata')

# plot #
load('sim_add_robust.Rdata')
#
selected_algos <- c(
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
selected_algos_inpaper <- c(
  'focus arp unknown pre oracle',
  'focus arp unknown pre',
  'focus IID unknown pre',
  'focus IID unknown pre prewhiten'
)

#
sim_add_p <- plot_function(res_data=sim_add_robust, ar_list_val='row_var', p_assume_list_val='col_var', magnitude_val=5, 
                           cpt_true_val=5000, train_size_val=4000, Tlen_val=1e4, pre_change_list_val=0, selected_algos, row_var='ar_list', col_var='p_assume_list',
                           x_l_upper=500)
#
ggsave('sim_add_p.pdf',plot=sim_add_p, scale=1,width = 10,height=5)

#
sim_add_p_inpaper <- plot_function(res_data=sim_add_robust, ar_list_val='row_var', p_assume_list_val='col_var', magnitude_val=5, 
                                   cpt_true_val=5000, train_size_val=4000, Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='p_assume_list',
                                   x_l_upper=500)
#
ggsave('sim_add_p_inpaper.pdf',plot=sim_add_p_inpaper, scale=1,width = 10,height=5)
























































