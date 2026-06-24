source('scneario grid sim function (p known).R')

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.2),c(0.5),c(0.8)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(50,100,150),
  cpt_pos   = c(5000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_2_1 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_2_1, file='multiple_para_sim_2_1.Rdata')






#
mag <- 5
#
selected_algos <- c('focus arp oracle',
                    'focus arp unknown pre oracle',
                    'focus arp',
                    'focus arp unknown pre',
                    'focus IID',
                    'focus IID prewhiten',
                    'focus IID unknown pre',
                    'focus IID unknown pre prewhiten')


selected_algos_inpaper <- c('focus IID unknown pre',
                            'focus IID unknown pre prewhiten',
                            'focus arp unknown pre',
                            'focus arp unknown pre oracle')

                            
##################
load('multiple_para_sim_2_1.Rdata')
sim_p_2_1 <- plot_function(res_data=multiple_para_sim_2_1, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max =1e3)
#
ggsave('sim_p_2_1.pdf',plot=sim_p_2_1, scale=1,width = 10,height=5)




##################
load('multiple_para_sim_2_1.Rdata')
sim_p_2_1_inpaper <- plot_function(res_data=multiple_para_sim_2_1, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                                   Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='train_size',x_max = 100)
#
ggsave('sim_p_2_1_inpaper.pdf',plot=sim_p_2_1_inpaper, scale=1,width = 10,height=5)




















