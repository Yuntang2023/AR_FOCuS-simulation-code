source('unknown vs known.R')


################# long train list ####################
################# long train list ####################
################# long train list ####################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(2000, 4000,6000, 8000, 1e4),
  cpt_pos   = c(5e3),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_4_1 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_4_1, file='multiple_para_sim_4_1.Rdata')

#
mag <- 5
#
selected_algos <- c('focus arp', 'focus arp unknown pre')
                    
                    
##################
load('multiple_para_sim_4_1.Rdata')

#
sim_p_4_1 <- plot_function(res_data=multiple_para_sim_4_1, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3,
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)

#
ggsave('sim_p_4_1.pdf',plot=sim_p_4_1, scale=1,width = 10,height=5)



#
ggsave('sim_p_2_4_new.pdf',plot=sim_p_4_1, scale=1,width = 10,height=5)

ggsave('sim_p_2_4_new.pdf',plot=sim_p_4_1, scale=1,width = 15,height=10)




load('oracle_para_sim_1_1.Rdata')
oracle <- oracle_para_sim_1_1 %>% 
  filter(algo %in% c('focus arp oracle', 'focus arp unknown pre oracle')) %>%
  filter(ar_list==c(0.95))
multiple_para_sim_4_1
oracle



train_sizes <- unique(multiple_para_sim_4_1$train_size)

oracle_expand <- oracle %>%
  crossing(train_size = train_sizes) %>%
  select(
    ar_list,
    pre_change_list,
    magnitude,
    cpt_true,
    train_size,
    Tlen,
    algo,
    stop_list,
    sim_num_seed
  )

oracle_expand


sim_p_4_1_add_oracle <- bind_rows(multiple_para_sim_4_1, oracle_expand)

oracle_expand <- oracle %>%
  mutate(
    ar_list = lapply(as.numeric(as.character(ar_list)), c),
    sim_num_seed = vector("list", n())
  ) %>%
  crossing(train_size = unique(multiple_para_sim_4_1$train_size)) %>%
  select(names(multiple_para_sim_4_1))

sim_p_4_1_add_oracle <- bind_rows(
  multiple_para_sim_4_1,
  oracle_expand
)

selected_algos <- c('focus arp', 'focus arp unknown pre','focus arp oracle', 'focus arp unknown pre oracle')
#
sim_p_4_1 <- plot_function(res_data=sim_p_4_1_add_oracle, ar_list_val='row_var', train_size_val='col_var', magnitude_val=mag, cpt_true_val=5e3,
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='ar_list', col_var='train_size',x_max = 500)



####################### fix data size ########################
####################### fix data size ########################
####################### fix data size ########################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(1800,2000,2200),
  cpt_pos   = c(1800,2000,2200),
  Tlen      = 4400
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_4_2_1 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_4_2_1, file='multiple_para_sim_4_2_1.Rdata')

#####################################################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(180,200,220),
  cpt_pos   = c(180,200,220),
  Tlen      = 4400
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_4_2_2 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_4_2_2, file='multiple_para_sim_4_2_2.Rdata')

















########################## change data size ###############################
########################## change data size ###############################
########################## change data size ###############################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(2200),
  cpt_pos   = 2200,
  Tlen      = c(4400,8800,13200)
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_4_3_1 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_4_3_1, file='multiple_para_sim_4_3_1.Rdata')

################################################

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(220),
  cpt_pos   = c(220),
  Tlen      = c(4400,8800,13200)
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_4_3_2 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_4_3_2, file='multiple_para_sim_4_3_2.Rdata')










