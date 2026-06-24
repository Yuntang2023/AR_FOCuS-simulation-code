###### combine test data set ##########
load('df_norm.Rdata')
load('df_norm1.Rdata')
load('df_norm2.Rdata')
#
train_size <- 1000
test_size <- 1e6
#
df <- df_norm[1:(test_size+train_size)]
df1 <- df_norm1[1:(test_size+train_size)]
df2 <- df_norm2[1:(test_size+train_size)]
#
df_collect <- rbind(df, df1, df2)

# test parameters table #
sims_table_1e3_1e4 <- expand.grid(
  test_size = c(1e3, 1e4)
)

sims_table_1e5 <- expand.grid(
  test_size = c(1e5)
)

sims_table_1e6 <- expand.grid(
  test_size = c(1e6)
)

# 1e3 and 1e4
counter <- 0
multiple_thre_sim_sim_1e3_1e4 <- pmap_dfr(sims_table_1e3_1e4, run_one_scenario)
save(multiple_thre_sim_sim_1e3_1e4, file='multiple multiple features thre_1e3_1e4.Rdata')

# 1e5
counter <- 0
multiple_thre_sim_sim_1e5 <- pmap_dfr(sims_table_1e5, run_one_scenario)
save(multiple_thre_sim_sim_1e5, file='multiple multiple features thre_1e5.Rdata')

# 1e6
counter <- 0
multiple_thre_sim_sim_1e6 <- pmap_dfr(sims_table_1e6, run_one_scenario)
save(multiple_thre_sim_sim_1e6, file='multiple multiple features thre_1e6.Rdata')



load('multiple multiple features thre_1e5.Rdata')


load('multiple multiple features thre_1e3_1e4.Rdata')
load('multiple multiple features thre_1e6.Rdata')



view(multiple_thre_sim_sim_1e6)



#################################
source('case study function sets.R')
library(tidyverse)
library(ggh4x)
library(future.apply)
# Minimal scenario runner (this runs one simulation alone, but you could have for instance one that runs 100, it's up to you!)
run_one_scenario <- function(test_size) {
  
  # Define a helper to run one algorithm (this is not needed, but could be useful if you have many methods that run similarly!)
  run_algo_multiple <- function(index_dataset, test_size, sim_num, sim_num_num) {
    #
    if (index_dataset == '1'){
      thre_info <- threshold_selection_list_parallel(prewhitting=FALSE, pre_known=FALSE, df_norm2=df_collect[1,], train_size=1e3, test_size=test_size,
                                            win_size=100, thre_quan_val=0.99, sim_num_thre=sim_num, sim_num_num_thre=sim_num_num)
    } else if (index_dataset == '2'){
      thre_info <- threshold_selection_list_parallel(prewhitting=FALSE, pre_known=FALSE, df_norm2=df_collect[2,], train_size=1e3, test_size=test_size,
                                            win_size=100, thre_quan_val=0.99, sim_num_thre=sim_num, sim_num_num_thre=sim_num_num)
    } else if (index_dataset == '3'){
      thre_info <- threshold_selection_list_parallel(prewhitting=FALSE, pre_known=FALSE, df_norm2=df_collect[3,], train_size=1e3, test_size=test_size,
                                            win_size=100, thre_quan_val=0.99, sim_num_thre=sim_num, sim_num_num_thre=sim_num_num)
    }
    
    #
    tibble(
      index_dataset = index_dataset,
      test_size=test_size,
      thre_iid_list=list(thre_info$thre_iid_list),
      thre_arp_list=list(thre_info$thre_arp_list)
    )
  }
  
  # Run both methods
  message("dataset ", 1)
  res1 <- run_algo_multiple(index_dataset='1', test_size=test_size, sim_num=100, sim_num_num=100)
  message("dataset ", 2)
  res2 <- run_algo_multiple(index_dataset='2', test_size=test_size, sim_num=100, sim_num_num=100)
  message("dataset ", 3)
  res3 <- run_algo_multiple(index_dataset='3', test_size=test_size, sim_num=100, sim_num_num=100)
  
  #
  counter <<- counter + 1
  message("Finished scenario ", counter)
  
  #
  bind_cols(bind_rows(res1, res2, res3))
}




#
threshold_selection_list_parallel <- function(prewhitting, pre_known, df_norm2,
                                              train_size, test_size, win_size,
                                              thre_quan_val, sim_num_thre, sim_num_num_thre){

  plan(multisession, workers = 10)  # set cores

  data_train_original <- df_norm2[1:train_size]
  data_test_original  <- df_norm2[(train_size+1):(train_size+test_size)]

  data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size,
                               quan_lower=0.1, quan_upper=0.9)
  data_test  <- filter_anomaly(data_point=data_test_original, win_size=win_size,
                               quan_lower=0.1, quan_upper=0.9)

  ar_est_info <- ar.yw(data_train, order.max = 5, aic = TRUE)
  ar_est <- ar_est_info$ar
  pre_est <- ar_est_info$x.mean
  sd_est <- sqrt(ar_est_info$var.pred)

  data_size_none <- test_size * 0.8

  # parallel
  results <- future_lapply(1:sim_num_num_thre, function(j){

    opt_test_list <- NULL
    test_sta_iid_list <- NULL

    seed_train <- (j-1)*100

    for (i in 1:sim_num_thre){
      seed_train <- seed_train + 1
      set.seed(seed_train)

      data_none_thre <- data_with_noise_paper_ar(
        data_size_none,
        real_changes=data_size_none,
        segment_level=c(pre_est,pre_est),
        p_order=length(ar_est),
        q_order=0,
        p_para=ar_est,
        q_para=NULL,
        sd=sd_est
      )$data.none

      # ARP
      if (pre_known){
        res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=pre_est)
      } else {
        res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=NULL)
      }
      opt_test_list <- c(opt_test_list, max(res_arp$stat))

      # IID
      if (prewhitting){
        data_pre_witten <- pre_witten(data.point=data_none_thre, rho=ar_est)
        theta0 <- if (pre_known) (1-sum(ar_est))*pre_est else NULL
      } else {
        data_pre_witten <- data_none_thre
        theta0 <- if (pre_known) pre_est else NULL
      }

      test_sta_iid <- focus_offline(
        data_pre_witten,
        threshold = Inf,
        type = "univariate",
        family = "gaussian",
        theta0 = theta0
      )

      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    }

    # return threshold for each j
    list(
      thre_deter = quantile(opt_test_list, thre_quan_val),
      thre_iid   = quantile(test_sta_iid_list, thre_quan_val)
    )
  })

  # summary results
  thre_deter_list <- sapply(results, function(x) x$thre_deter)
  thre_iid_list   <- sapply(results, function(x) x$thre_iid)

  list(
    thre_iid_list = thre_iid_list,
    thre_arp_list = thre_deter_list
  )
}











