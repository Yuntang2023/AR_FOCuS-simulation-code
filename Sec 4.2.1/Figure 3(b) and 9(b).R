source('scneario grid sim function (p known).R')
source('update arfocus R code 2.0 (use y_pre for known).R')

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95), c(0.7,0.2), c(0.7,0.3,-0.1)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(1000,2000,4000),
  cpt_pos   = c(5000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_2_2 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_2_2, file='multiple_para_sim_2_2.Rdata')



########## add 8000 training size #############
# test parameters table #
sims_table_add8e3 <- expand.grid(
  ar_list = list(c(0.95), c(0.7,0.2), c(0.7,0.3,-0.1)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(8000),
  cpt_pos   = c(5000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_2_2_add8e3 <- pmap_dfr(sims_table_add8e3, run_one_scenario)
save(multiple_para_sim_2_2_add8e3, file='multiple_para_sim_2_2_add8e3.Rdata')


#
mag <- 5
#
selected_algos <- c('focus IID',
                    'focus IID prewhiten',
                    'focus IID unknown pre',
                    'focus IID unknown pre prewhiten',
                    'focus arp',
                    'focus arp unknown pre',
                    'focus arp oracle',
                    'focus arp unknown pre oracle')

#
selected_algos_inpaper <- c('focus IID unknown pre',
                            'focus IID unknown pre prewhiten',
                            'focus arp unknown pre',
                            'focus arp unknown pre oracle')


##################
load('multiple_para_sim_2_2.Rdata')
load('multiple_para_sim_2_2_add8e3.Rdata')

# delete 2000 and add 8000 #


multiple_para_sim_2_2 <- multiple_para_sim_2_2 %>% filter(train_size != 2000)
multiple_para_sim_2_2 <- bind_rows(multiple_para_sim_2_2, multiple_para_sim_2_2_add8e3)
view(multiple_para_sim_2_2)

#
sim_p_2_2 <- plot_function(res_data=multiple_para_sim_2_2, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)
#
ggsave('sim_p_2_2.pdf',plot=sim_p_2_2, scale=1,width = 10,height=5)


#
sim_p_2_2_inpaper <- plot_function(res_data=multiple_para_sim_2_2, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='train_size',x_max = 500)
#
ggsave('sim_p_2_2_inpaper.pdf',plot=sim_p_2_2_inpaper, scale=1,width = 10,height=5)








