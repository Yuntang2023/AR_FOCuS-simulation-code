source('unknown vs known.R')

# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95)),
  pre_change_list = c(0),
  magnitude = c(5),
  train_size = c(1000, 4000, 8000),
  cpt_pos   = c(1000, 4000, 8000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
multiple_para_sim_4_2_1 <- pmap_dfr(sims_table, run_one_scenario)
save(multiple_para_sim_4_2_1, file='multiple_para_sim_4_2_1.Rdata')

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
load('multiple_para_sim_4_2_1.Rdata')

sim_res_4_2_1 <- multiple_para_sim_4_2_1 %>%
  filter(train_size==cpt_true)


sim_p_4_2_1 <- plot_function(res_data=sim_res_4_2_1, ar_list_val=c('0.95'), train_size_val='row_var', magnitude_val=mag, cpt_true_val='col_var', 
                           Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='train_size', col_var='cpt_true',x_max = 500)

#############
ggsave('sim_p_4_2_1.pdf',plot=sim_p_4_2_1, scale=1,width = 10,height=5)







##### add oracle #####
load('sim_res_4_2_1_new.Rdata')
sim_res_4_2_1_new
sim_p_4_2_1 <- plot_function(res_data=sim_res_4_2_1_new, ar_list_val=c('0.95'), train_size_val='row_var', magnitude_val=mag, cpt_true_val='col_var', 
                             Tlen_val=1e4, pre_change_list_val=0, selected_algos=selected_algos, row_var='train_size', col_var='cpt_true',x_max = 500)
#############
ggsave('sim_known_unknown_compare.pdf',plot=sim_p_4_2_1, scale=1,width = 10,height=5)









####### add oracle data ##########

# AR(1) #
# test parameters table #
sims_table <- expand.grid(
  ar_list = list(c(0.95,0.0)),
  pre_change_list = c(0),
  magnitude = c(5),
  cpt_pos   = c(1000, 4000, 8000),
  Tlen      = 1e4
) #|> mutate(seed = sim_id + 1000) #

# run sim #
counter <- 0
oracle_para_sim_95 <- pmap_dfr(sims_table, run_one_scenario)
save(oracle_para_sim_95, file='oracle_para_sim_95.Rdata')


### add oracle ###
load('oracle_para_sim_95.Rdata')
#
oracle_add <- oracle_para_sim_95 %>%
  mutate(
    train_size = cpt_true,
    ar_list = lapply(ar_list, function(x) x[1])
  ) %>%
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
#
sim_res_4_2_1_new <- bind_rows(
  sim_res_4_2_1,
  oracle_add
)
#
save(sim_res_4_2_1_new, file='sim_res_4_2_1_new.Rdata')




#############
source('scneario grid sim function (oracle compare).R')
source('update arfocus R code 2.0 (use y_pre for known).R')

####
counter <- 0
# Minimal scenario runner (this runs one simulation alone, but you could have for instance one that runs 100, it's up to you!)
run_one_scenario <- function(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, 
                             sim_num=100) {
  
  # Define a helper to run one algorithm (this is not needed, but could be useful if you have many methods that run similarly!)
  run_algo_multiple <- function(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name) {
    
    if (method_name=='focus arp oracle'){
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
  res_arp_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp oracle')
  res_arp_unknownpre_oracle <- run_algo_multiple(ar_list, pre_change_list, magnitude, cpt_pos, Tlen, method_name='focus arp unknown pre oracle')
  
  #
  counter <<- counter + 1
  message("Finished scenario ", counter)
  
  #
  # bind_cols(bind_rows(res_arp_unknownpre, res_iid_unknownpre_prewhiten))
  
  #
  bind_cols(bind_rows(res_arp_oracle, res_arp_unknownpre_oracle))
}




