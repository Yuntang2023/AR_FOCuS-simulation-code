source('scneario grid sim function (p unknown).R')
source('update arfocus R code 2.0 (use y_pre for known).R')

# # test parameters table #
# sims_table <- expand.grid(
#   ar_list = list(c(0.2),c(0.5),c(0.8)),
#   pre_change_list = c(50),
#   magnitude = c(5),
#   train_size = c(50,100,150),
#   cpt_pos   = c(5000),
#   Tlen      = 1e4
# ) #|> mutate(seed = sim_id + 1000) #
# 
# # run sim #
# multiple_para_sim_3_1 <- pmap_dfr(sims_table, run_one_scenario)
# save(multiple_para_sim_3_1, file='multiple_para_sim_3_1.Rdata')
# 
# 
# 
# #
# selected_algos <- c( 'focus arp oracle',
#                      'focus arp unknown pre oracle',
#                      'focus arp',
#                      'focus arp unknown pre',
#                      'focus IID',
#                      'focus IID prewhiten',
#                      'focus IID unknown pre',
#                      'focus IID unknown pre prewhiten')
# 
# #
# selected_algos_inpaper <- c('focus IID unknown pre',
#                             'focus IID unknown pre prewhiten',
#                             'focus arp unknown pre',
#                             'focus arp unknown pre oracle')
#                     
#                     
# 
# ##################
# mag <- 5
# load('multiple_para_sim_3_1.Rdata')
# sim_p_3_1 <- plot_function(res_data=multiple_para_sim_3_1, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
#                            Tlen_val=1e4, pre_change_list_val=50, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)
# #
# ggsave('sim_p_3_1.pdf',plot=sim_p_3_1, scale=1,width = 10,height=5)
# 
# 
# 
# ##### in paper ####
# load('multiple_para_sim_3_1.Rdata')
# sim_p_3_1_inpaper <- plot_function(res_data=multiple_para_sim_3_1, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
#                            Tlen_val=1e4, pre_change_list_val=50, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='train_size',x_max = 500)
# #
# ggsave('sim_p_3_1_inpaper.pdf',plot=sim_p_3_1_inpaper, scale=1,width = 10,height=5)














############## heavy auto-correlated ##################
############## heavy auto-correlated ##################
############## heavy auto-correlated ##################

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
multiple_para_sim_3_2 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_3_2, file='multiple_para_sim_3_2.Rdata')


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
multiple_para_sim_3_2_add8e3 <- pmap_dfr(sims_table_add8e3, run_one_scenario)
save(multiple_para_sim_3_2_add8e3, file='multiple_para_sim_3_2_add8e3.Rdata')


#
selected_algos <- c( 'focus arp oracle',
                     'focus arp unknown pre oracle',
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
                            'focus arp unknown pre oracle')


##################
mag <- 5
load('multiple_para_sim_3_2.Rdata')
load('multiple_para_sim_3_2_add8e3.Rdata')

# delete 2000 and add 8000 #
multiple_para_sim_3_2 <- multiple_para_sim_3_2 %>% filter(train_size != 2000)
multiple_para_sim_3_2 <- bind_rows(multiple_para_sim_3_2, multiple_para_sim_3_2_add8e3)
view(multiple_para_sim_3_2)

#
sim_p_3_2 <- plot_function(res_data=multiple_para_sim_3_2, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)
#
ggsave('sim_p_3_2.pdf',plot=sim_p_3_2, scale=1,width = 10,height=5)



##### in paper ####
load('multiple_para_sim_3_2.Rdata')
sim_p_3_2_inpaper <- plot_function(res_data=multiple_para_sim_3_2, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                                   Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos_inpaper, row_var='ar_list', col_var='train_size',x_max = 500)
#
ggsave('sim_p_3_2_inpaper.pdf',plot=sim_p_3_2_inpaper, scale=1,width = 10,height=5)





mag <- 5
sim_p_3_2 <- plot_function(res_data=multiple_para_sim_3_2_add8e3, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3, 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)
#

























#################### unknown and known compare ########################
#################### unknown and known compare ########################
#################### unknown and known compare ########################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(50),
  magnitude = c(5),
  train_size = c(1800,2000,2200),
  cpt_pos   = c(1800,2000,2200),
  Tlen      = 4400
) #|> mutate(seed = sim_id + 1000) #


# # test parameters table #
# sims_table <- expand.grid(
#   ar_list = list(c(0.95)),
#   pre_change_list = c(50),
#   magnitude = c(5),
#   train_size = c(2200),
#   cpt_pos   = 2200,
#   Tlen      = 2200 + seq(1100,9900,2200)
# ) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_3_3 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_3_3, file='multiple_para_sim_3_3.Rdata')

#
mag <- 5
#
selected_algos <- c('focus IID',
                    'focus IID prewhiten',
                    'focus IID unknown pre',
                    'focus IID unknown pre prewhiten',
                    'focus arp',
                    'focus arp unknown pre',
                    'focus arp oracle')
                    


##################
load('multiple_para_sim_3_3.Rdata')
sim_p_3_3 <- plot_function(res_data=multiple_para_sim_3_3, ar_list_val=c(0.95), train_size_val='row_var', magnitude_val=mag, cpt_true_val='col_var', 
                           Tlen_val='col_var', pre_change_list_val=50, selected_algos=selected_algos, row_var='train_size', col_var='cpt_true',x_max = 500)
#
png('sim_p_3_3.png',width=1600, height=900)
sim_p_3_3
dev.off()








# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(50),
  magnitude = c(5),
  train_size = c(180,200,220),
  cpt_pos   = c(180,200,220),
  Tlen      = 4400
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_3_3_1 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_3_3_1, file='multiple_para_sim_3_3_1.Rdata')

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


##################
load('multiple_para_sim_3_3_1.Rdata')
sim_p_3_3_1 <- plot_function(res_data=multiple_para_sim_3_3_1, ar_list_val=c('0.95'), train_size_val='row_var', magnitude_val=mag, cpt_true_val='col_var', 
                             Tlen_val=4400, pre_change_list_val=50, selected_algos=selected_algos, row_var='train_size', col_var='cpt_true',x_max = 500)

#
png('sim_p_3_3_1.png',width=1600, height=900)
sim_p_3_3_1
dev.off()















# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(50),
  magnitude = c(5),
  train_size = c(2200),
  cpt_pos   = c(2200),
  Tlen      = c(4400,8800,13200)
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_3_3_2 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_3_3_2, file='multiple_para_sim_3_3_2.Rdata')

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


##################
load('multiple_para_sim_3_3_2.Rdata')
sim_p_3_3_2 <- plot_function(res_data=multiple_para_sim_3_3_2, ar_list_val='row_var', train_size_val=2200, magnitude_val=mag, cpt_true_val=2200, 
                             Tlen_val='col_var', pre_change_list_val=50, selected_algos=selected_algos, row_var='ar_list', col_var='Tlen',x_max = 500)



#
png('sim_p_3_3_2.png',width=1600, height=900)
sim_p_3_3_2
dev.off()









################################################
# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(50),
  magnitude = c(5),
  train_size = c(220),
  cpt_pos   = c(220),
  Tlen      = c(4400,8800,13200)
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_3_3_3 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_3_3_3, file='multiple_para_sim_3_3_3.Rdata')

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


##################
load('multiple_para_sim_3_3_3.Rdata')
sim_p_3_3_3 <- plot_function(res_data=multiple_para_sim_3_3_3, ar_list_val='row_var', train_size_val=220, magnitude_val=mag, cpt_true_val=220, 
                             Tlen_val='col_var', pre_change_list_val=50, selected_algos=selected_algos, row_var='ar_list', col_var='Tlen',x_max = 500)

#
png('sim_p_3_3_3.png',width=1600, height=900)
sim_p_3_3_3
dev.off()



