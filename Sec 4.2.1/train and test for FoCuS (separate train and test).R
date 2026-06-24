source('FoCuS AR(p) and IID sim functions.R')
#
#
sim_unknown_ar_pre_foucsarp_parale <- function(n,n_train,real_changes,pre_change,post_change,
                                               p_order,q_order,p_para,q_para,sd,
                                               sim_num, quantile_val, pre_known, seed_train_start=1, seed_test_start=200){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  #
  cpt_list <- stop_list <- opt_test_list <- sim_num_seed <- NULL
  #
  sim_cores <- 10
  sim_num_thre <- ceiling(sim_num / sim_cores)
  
  # threshold paralell #
  results_thre <- future_lapply(seq_len(sim_cores),function(j) {
    #
    opt_test_list_j <- numeric(0)
    
    seed_train_j <- seed_train_start + (j - 1) * sim_num_thre
    
    for (i in seq_len(sim_num_thre)) {
      
      global_i <- (j - 1) * sim_num_thre + i
      if (global_i > sim_num) break
      
      set.seed(seed_train_j + i)
      
      data_none <- data_with_noise_paper_ar(
        n + n_train,
        real_changes = n + n_train,
        segment_level = c(pre_change, post_change),
        p_order,
        q_order,
        p_para,
        q_para,
        sd
      )$data.none
      
      data_none_train <- data_none[seq_len(n_train)]
      data_none_thre <- data_none[(n_train + 1):(n_train + n)]
      
      if (p_order == 1) {
        ar_est_info <- ar.yw(data_none_train, order.max = 1, aic = FALSE)
        ar_est <- c(ar_est_info$ar, 0.0)
      } else {
        ar_est_info <- ar.yw(data_none_train, order.max = p_order, aic = FALSE)
        ar_est <- ar_est_info$ar
      }
      
      pre_est <- ar_est_info$x.mean
      
      if (pre_known) {
        res_arp <- Focus_arp(
          data.point = data_none_thre,
          rho = c(ar_est),
          lambda = Inf,
          pre_change_mean = pre_est,
          prune = TRUE
        )
      } else {
        res_arp <- Focus_arp(
          data.point = data_none_thre,
          rho = c(ar_est),
          lambda = Inf,
          pre_change_mean = NULL,
          prune = TRUE
        )
      }
      
      opt_test_list_j <- c(
        opt_test_list_j,
        max(res_arp$stat_history)
      )
    }
    
    opt_test_list_j
  },
  future.seed = NULL
  )
  
  opt_test_list <- unlist(results_thre)
  thre_deter <- as.numeric(quantile(opt_test_list, quantile_val))
  
  
  #########
  results_test <- future_lapply(seq_len(sim_cores), function(j) {
    
    cpt_list_j <- numeric(0)
    stop_list_j <- numeric(0)
    sim_num_seed_j <- NULL
    
    seed_test_j <- seed_test_start + (j - 1) * sim_num_thre
    
    for (i in seq_len(sim_num_thre)) {
      
      global_i <- (j - 1) * sim_num_thre + i
      if (global_i > sim_num) break
      
      seed_now <- seed_test_j + i
      set.seed(seed_now)
      
      data_change <- data_with_noise_paper_ar(
        n + n_train,
        real_changes = n_train + real_changes,
        segment_level = c(pre_change, post_change),
        p_order,
        q_order,
        p_para,
        q_para,
        sd
      )$data.vec
      
      data_change_train <- data_change[seq_len(n_train)]
      data_change_test <- data_change[(n_train + 1):(n_train + n)]
      
      if (p_order == 1) {
        ar_est_info <- ar.yw(data_change_train, order.max = 1, aic = FALSE)
        ar_est <- c(ar_est_info$ar, 0.0)
      } else {
        ar_est_info <- ar.yw(data_change_train, order.max = p_order, aic = FALSE)
        ar_est <- ar_est_info$ar
      }
      
      pre_est <- ar_est_info$x.mean
      
      if (pre_known) {
        res_arp <- Focus_arp(
          data.point = data_change_test,
          rho = c(ar_est),
          lambda = thre_deter,
          pre_change_mean = pre_est,
          prune = TRUE
        )
      } else {
        res_arp <- Focus_arp(
          data.point = data_change_test,
          rho = c(ar_est),
          lambda = thre_deter,
          pre_change_mean = NULL,
          prune = TRUE
        )
      }
      
      cpt_list_j <- c(cpt_list_j, res_arp$cpt+length(ar_est))
      stop_list_j <- c(stop_list_j, res_arp$stop_point+length(ar_est))
      sim_num_seed_j <- rbind(sim_num_seed_j, c(global_i, seed_now))
    }
    
    list(
      cpt_list = cpt_list_j,
      stop_list = stop_list_j,
      sim_num_seed = sim_num_seed_j
    )
  },
  future.seed = NULL
  )
  
  cpt_list <- unlist(lapply(results_test, `[[`, "cpt_list"))
  stop_list <- unlist(lapply(results_test, `[[`, "stop_list"))
  sim_num_seed <- do.call(rbind, lapply(results_test, `[[`, "sim_num_seed"))
  
  colnames(sim_num_seed) <- c("sim_num", "seed_test")
  
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_deter, sim_num_seed=sim_num_seed)
}


#
sim_unknown_ar_pre_foucsarp <- function(n,n_train,real_changes,pre_change,post_change,
                                        p_order,q_order,p_para,q_para,sd,
                                        sim_num, quantile_val, pre_known, seed_train_start=1, seed_test_start=200){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  #
  cpt_list <- stop_list <- opt_test_list <- sim_num_seed <- NULL
  for (i in 1:sim_num){
    seed_train <- seed_train + 1
    set.seed(seed_train)
    # data none #
    data_none <- data_with_noise_paper_ar(n+n_train,real_changes=n+n_train,segment_level=c(pre_change,post_change),
                                          p_order,q_order,p_para,q_para,sd)$data.none
    #
    data_none_train <- data_none[1:n_train]
    #
    data_none_thre <- data_none[(n_train+1):(n_train+n)]
    
    # estimate ar para and pre mean #
    if (p_order==1){
      ar_est_info <- ar.yw(data_none_train, order.max = 1, aic = FALSE)
      ar_est <- c(ar_est_info$ar, 0.0)
    } else {
      ar_est_info <- ar.yw(data_none_train, order.max = p_order, aic = FALSE)
      ar_est <- ar_est_info$ar
    }
    
    # estimate pre #
    pre_est <- ar_est_info$x.mean
    
    #
    if (pre_known){
      res_arp <- Focus_arp(
        data.point = data_none_thre,
        rho = c(ar_est),
        lambda = Inf,
        pre_change_mean = pre_est,
        prune = TRUE
      )
    } else {
      res_arp <- Focus_arp(
        data.point = data_none_thre,
        rho = c(ar_est),
        lambda = Inf,
        pre_change_mean = NULL,
        prune = TRUE
      )
    }
    opt_test_list <- c(opt_test_list, max(res_arp$stat_history))
    #
    #print(c(i,'training'))
  }
  
  # get threshold #
  thre_deter <- quantile(opt_test_list, quantile_val)
  
  ### begine detect for test data set ###
  for (i in 1:sim_num){
    seed_test <- seed_test + 1
    set.seed(seed_test)
    # test data #
    data_change <- data_with_noise_paper_ar(n+n_train,real_changes=n_train+real_changes,segment_level=c(pre_change,post_change),
                                            p_order,q_order,p_para,q_para,sd)$data.vec
    #
    data_change_train <- data_change[1:n_train]
    #
    data_change_test <- data_change[(n_train+1):(n_train+n)]
    
    # estimate ar para and pre mean #
    if (p_order==1){
      ar_est_info <- ar.yw(data_change_train, order.max = 1, aic = FALSE)
      ar_est <- c(ar_est_info$ar, 0.0)
    } else {
      ar_est_info <- ar.yw(data_change_train, order.max = p_order, aic = FALSE)
      ar_est <- ar_est_info$ar
    }
    
    # estimate pre #
    pre_est <- ar_est_info$x.mean
    
    #
    if (pre_known){
      res_arp <- Focus_arp(
        data.point = data_change_test,
        rho = c(ar_est),
        lambda = thre_deter,
        pre_change_mean = pre_est,
        prune = TRUE
      )
    } else {
      res_arp <- Focus_arp(
        data.point = data_change_test,
        rho = c(ar_est),
        lambda = thre_deter,
        pre_change_mean = NULL,
        prune = TRUE
      )
    }
    
    #
    cpt_list <- c(cpt_list, res_arp$cpt+length(ar_est))
    stop_list <- c(stop_list, res_arp$stop_point+length(ar_est))
    sim_num_seed <- rbind(sim_num_seed, c(i, seed_test))
    #print(c(i,'detect'))
  }
  
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_deter, sim_num_seed=sim_num_seed)
}













########################################
sim_unknown_ar_pre_foucsiid_parale <- function(n,n_train,real_changes,pre_change,post_change,
                                               p_order,q_order,p_para,q_para,sd,
                                               sim_num, quantile_val, pre_known, prewhitting, seed_train_start=1, seed_test_start=200){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  #
  cpt_list <- stop_list <- test_sta_iid_list <- sim_num_seed <- NULL
  
  #
  sim_cores <- 10
  sim_num_thre <- ceiling(sim_num / sim_cores)
  
  #
  results_thre_iid <- future_lapply(seq_len(sim_cores), function(j) {
      
      test_sta_iid_list_j <- numeric(0)
      
      seed_train_j <- seed_train_start + (j - 1) * sim_num_thre
      
      for (i in seq_len(sim_num_thre)) {
        
        global_i <- (j - 1) * sim_num_thre + i
        if (global_i > sim_num) break
        
        seed_now <- seed_train_j + i
        set.seed(seed_now)
        
        data_none <- data_with_noise_paper_ar(
          n + n_train,
          real_changes = n + n_train,
          segment_level = c(pre_change, post_change),
          p_order,
          q_order,
          p_para,
          q_para,
          sd
        )$data.none
        
        data_none_train <- data_none[seq_len(n_train)]
        data_none_thre <- data_none[(n_train + 1):(n_train + n)]
        
        ar_est_info <- ar.yw(data_none_train, order.max = p_order, aic = FALSE)
        pre_est <- ar_est_info$x.mean
        
        if (prewhitting) {
          
          if (p_order == 1) {
            ar_est <- c(ar_est_info$ar, 0.0)
          } else {
            ar_est <- ar_est_info$ar
          }
          
          data_pre_witten <- pre_witten(
            data.point = data_none_thre,
            rho = ar_est
          )
          
          theta0 <- if (pre_known) {
            (1 - sum(ar_est)) * pre_est
          } else {
            NA
          }
          
        } else {
          
          ar_est <- ar_est_info$ar
          
          data_pre_witten <- data_none_thre
          
          theta0 <- if (pre_known) {
            pre_est
          } else {
            NA
          }
        }
        
        test_sta_iid <- focus_offline(
          data_pre_witten,
          Inf,
          family = "gaussian",
          theta0 = theta0
        )
        
        test_sta_iid_list_j <- c(
          test_sta_iid_list_j,
          max(test_sta_iid$stat)
        )
      }
      
      test_sta_iid_list_j
    },
    future.seed = NULL
  )
  
  test_sta_iid_list <- unlist(results_thre_iid)
  thre_iid <- as.numeric(quantile(test_sta_iid_list, quantile_val))
  
  
  ###
  results_test_iid <- future_lapply(seq_len(sim_cores), function(j) {
      #
      stop_list_j <- numeric(0)
      sim_num_seed_j <- NULL
      
      seed_test_j <- seed_test_start + (j - 1) * sim_num_thre
      
      for (i in seq_len(sim_num_thre)) {
        
        global_i <- (j - 1) * sim_num_thre + i
        if (global_i > sim_num) break
        
        seed_now <- seed_test_j + i
        set.seed(seed_now)
        
        data_change <- data_with_noise_paper_ar(
          n + n_train,
          real_changes = n_train + real_changes,
          segment_level = c(pre_change, post_change),
          p_order,
          q_order,
          p_para,
          q_para,
          sd
        )$data.vec
        
        data_change_train <- data_change[seq_len(n_train)]
        data_change_test <- data_change[(n_train + 1):(n_train + n)]
        
        ar_est_info <- ar.yw(
          data_change_train,
          order.max = p_order,
          aic = FALSE
        )
        
        pre_est <- ar_est_info$x.mean
        
        if (prewhitting) {
          
          if (p_order == 1) {
            ar_est <- c(ar_est_info$ar, 0.0)
          } else {
            ar_est <- ar_est_info$ar
          }
          
          data_pre_witten <- pre_witten(
            data.point = data_change_test,
            rho = ar_est
          )
          
          theta0 <- if (pre_known) {
            (1 - sum(ar_est)) * pre_est
          } else {
            NA
          }
          
          res_arp <- focus_offline(
            data_pre_witten,
            thre_iid,
            family = "gaussian",
            theta0 = theta0
          )
          
          stop_list_j <- c(
            stop_list_j,
            res_arp$detection_time + length(ar_est)
          )
          
        } else {
          
          data_pre_witten <- data_change_test
          
          theta0 <- if (pre_known) {
            pre_est
          } else {
            NA
          }
          
          res_arp <- focus_offline(
            data_pre_witten,
            thre_iid,
            family = "gaussian",
            theta0 = theta0
          )
          
          stop_list_j <- c(
            stop_list_j,
            res_arp$detection_time
          )
        }
        
        sim_num_seed_j <- rbind(
          sim_num_seed_j,
          c(global_i, seed_now)
        )
      }
      
      list(
        stop_list = stop_list_j,
        sim_num_seed = sim_num_seed_j
      )
    },
    future.seed = NULL
  )
  
  stop_list <- unlist(lapply(results_test_iid, `[[`, "stop_list"))
  
  sim_num_seed <- do.call(
    rbind,
    lapply(results_test_iid, `[[`, "sim_num_seed")
  )
  
  colnames(sim_num_seed) <- c("sim_num", "seed_test")
  
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_iid, sim_num_seed=sim_num_seed)
}















sim_unknown_ar_pre_foucsiid <- function(n,n_train,real_changes,pre_change,post_change,
                                        p_order,q_order,p_para,q_para,sd,
                                        sim_num, quantile_val, pre_known, prewhitting, seed_train_start=1, seed_test_start=200){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  #
  cpt_list <- stop_list <- test_sta_iid_list <- sim_num_seed <- NULL
  for (i in 1:sim_num){
    #
    seed_train <- seed_train + 1
    set.seed(seed_train)
    # data none #
    data_none <- data_with_noise_paper_ar(n+n_train,real_changes=n+n_train,segment_level=c(pre_change,post_change),
                                          p_order,q_order,p_para,q_para,sd)$data.none
    #
    data_none_train <- data_none[1:n_train]
    #
    data_none_thre <- data_none[(n_train+1):(n_train+n)]
    
    # estimate ar para and pre mean #
    ar_est_info <- ar.yw(data_none_train, order.max = p_order, aic = FALSE)
    ar_est <- ar_est_info$ar
    # estimate pre #
    pre_est <- ar_est_info$x.mean
    
    # get threshold #
    if (prewhitting){
      data_pre_witten <- pre_witten(data.point=data_none_thre,rho=ar_est)
      # detect #
      if (pre_known){
        theta0 <- (1-sum(ar_est))*pre_est
      } else {
        theta0 <- NA
      }
      #test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
      test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = theta0)
      
      # store test sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    } else {
      set.seed(seed_train)
      # data none #
      data_none_ <- data_with_noise_paper_ar(n+n_train,real_changes=n+n_train,segment_level=c(pre_change,post_change),
                                            p_order=length(ar_est),q_order=0,p_para=ar_est,q_para=NULL,sd)$data.none
      #
      data_none_thre <- data_none[(n_train+1):(n_train+n)]
      
      #
      data_pre_witten <- data_none_thre
      # none change case #
      if (pre_known){
        theta0 <- pre_est
      } else {
        theta0 <- NA
      }
      #test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
      test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = theta0)
      # store sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    }
    #
    #print(c(i,'training'))
  }
  
  # get threshold #
  thre_iid <- quantile(test_sta_iid_list, quantile_val)
  
  
  
  ### begine detect for test data set ###
  for (i in 1:sim_num){
    #
    seed_test <- seed_test + 1
    set.seed(seed_test)
    # test data #
    data_change <- data_with_noise_paper_ar(n+n_train,real_changes=n_train+real_changes,segment_level=c(pre_change,post_change),
                                            p_order,q_order,p_para,q_para,sd)$data.vec
    #
    data_change_train <- data_change[1:n_train]
    #
    data_change_test <- data_change[(n_train+1):(n_train+n)]
    
    # estimate ar para and pre mean #
    ar_est_info <- ar.yw(data_change_train, order.max = p_order, aic = FALSE)
    ar_est <- ar_est_info$ar
    # estimate pre #
    pre_est <- ar_est_info$x.mean
    
    # prewittn or not #
    if (prewhitting){
      data_pre_witten <- pre_witten(data.point=data_change_test,rho=ar_est)
      # detect #
      if (pre_known){
        theta0 <- (1-sum(ar_est))*pre_est
      } else {
        theta0 <- NA
      }
      #res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
      res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = theta0)
      # store stop point #
      stop_list <- c(stop_list, res_arp$detection_time+length(ar_est))
    } else {
      data_pre_witten <- data_change_test
      # detect #
      if (pre_known){
        theta0 <- pre_est
      } else {
        theta0 <- NA
      }
      #res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
      res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = theta0)
      # store stop point #
      stop_list <- c(stop_list, res_arp$detection_time)
    }
    #print(c(i,'detect'))
    sim_num_seed <- rbind(sim_num_seed, c(i, seed_test))
  }
  
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_iid, sim_num_seed=sim_num_seed)
}










# sim_unknown_ar_pre_foucsarp <- function(n,n_train,real_changes,pre_change,post_change,
#                                         p_order,q_order,p_para,q_para,sd,
#                                         sim_num, quantile_val, pre_known, seed_train_start=1, seed_test_start=200){
#   #
#   seed_train <- seed_train_start
#   seed_test <- seed_test_start
#   #
#   cpt_list <- stop_list <- opt_test_list <- sim_num_seed <- NULL
#   for (i in 1:sim_num){
#     seed_train <- seed_train + 1
#     set.seed(seed_train)
#     # data none #
#     data_none_train <- data_with_noise_paper_ar(n_train,real_changes=n_train,segment_level=c(pre_change,post_change),
#                                                 p_order,q_order,p_para,q_para,sd)$data.none
#     #
#     data_none_thre <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                                p_order,q_order,p_para,q_para,sd)$data.none
#     
#     # estimate ar para and pre mean #
#     if (p_order==1){
#       ar_est_info <- ar.yw(data_none_train, order.max = 1, aic = FALSE)
#       ar_est <- c(ar_est_info$ar, 0.0)
#     } else {
#       ar_est_info <- ar.yw(data_none_train, order.max = p_order, aic = FALSE)
#       ar_est <- ar_est_info$ar
#     }
#     
#     # estimate pre #
#     pre_est <- ar_est_info$x.mean
#     
#     #
#     if (pre_known){
#       res_arp <- Focus_arp_rcpp(data_none_thre, rho_rcpp=c(ar_est), lambda=Inf, pre_change_mean=pre_est)
#     } else {
#       res_arp <- Focus_arp_rcpp(data_none_thre, rho_rcpp=c(ar_est), lambda=Inf, pre_change_mean=NULL)
#     }
#     opt_test_list <- c(opt_test_list, max(res_arp$stat_history))
#     #
#     #print(c(i,'training'))
#   }
#   
#   # get threshold #
#   thre_deter <- quantile(opt_test_list, quantile_val)
#   
#   ### begine detect for test data set ###
#   for (i in 1:sim_num){
#     seed_test <- seed_test + 1
#     set.seed(seed_test)
#     # test data #
#     data_change_train <- data_with_noise_paper_ar(n_train,real_changes=n_train,segment_level=c(pre_change,post_change),
#                                                   p_order,q_order,p_para,q_para,sd)$data.vec
#     #
#     data_change_test <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                                  p_order,q_order,p_para,q_para,sd)$data.vec
#     
#     # estimate ar para and pre mean #
#     if (p_order==1){
#       ar_est_info <- ar.yw(data_change_train, order.max = 1, aic = FALSE)
#       ar_est <- c(ar_est_info$ar, 0.0)
#     } else {
#       ar_est_info <- ar.yw(data_change_train, order.max = p_order, aic = FALSE)
#       ar_est <- ar_est_info$ar
#     }
#     
#     # estimate pre #
#     pre_est <- ar_est_info$x.mean
#     
#     #
#     if (pre_known){
#       res_arp <- Focus_arp_rcpp(data_change_test, rho_rcpp=c(ar_est), lambda=thre_deter, pre_change_mean=pre_est)
#     } else {
#       res_arp <- Focus_arp_rcpp(data_change_test, rho_rcpp=c(ar_est), lambda=thre_deter, pre_change_mean=NULL)
#     }
#     
#     #
#     cpt_list <- c(cpt_list, res_arp$cpt)
#     stop_list <- c(stop_list, res_arp$stop_point)
#     sim_num_seed <- rbind(sim_num_seed, c(i, seed_test))
#     #print(c(i,'detect'))
#   }
#   
#   ###
#   list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_deter, sim_num_seed=sim_num_seed)
# }
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# ########################################
# 
# sim_unknown_ar_pre_foucsiid <- function(n,n_train,real_changes,pre_change,post_change,
#                                         p_order,q_order,p_para,q_para,sd,
#                                         sim_num, quantile_val, pre_known, prewhitting, seed_train_start=1, seed_test_start=200){
#   #
#   seed_train <- seed_train_start
#   seed_test <- seed_test_start
#   #
#   cpt_list <- stop_list <- test_sta_iid_list <- sim_num_seed <- NULL
#   for (i in 1:sim_num){
#     #
#     seed_train <- seed_train + 1
#     set.seed(seed_train)
#     # data none #
#     data_none_train <- data_with_noise_paper_ar(n_train,real_changes=n_train,segment_level=c(pre_change,post_change),
#                                                 p_order,q_order,p_para,q_para,sd)$data.none
#     #
#     data_none_thre <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                                p_order,q_order,p_para,q_para,sd)$data.none
#     
#     # estimate ar para and pre mean #
#     ar_est_info <- ar.yw(data_none_train, order.max = p_order, aic = FALSE)
#     ar_est <- ar_est_info$ar
#     # estimate pre #
#     pre_est <- ar_est_info$x.mean
#     
#     # get threshold #
#     if (prewhitting){
#       data_pre_witten <- pre_witten(data.point=data_none_thre,rho=ar_est)
#       # detect #
#       if (pre_known){
#         theta0 <- (1-sum(ar_est))*pre_est
#       } else {
#         theta0 <- NA
#       }
#       test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
#       # store test sta #
#       test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
#     } else {
#       data_pre_witten <- data_none_thre
#       # none change case #
#       if (pre_known){
#         theta0 <- pre_est
#       } else {
#         theta0 <- NA
#       }
#       test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
#       # store sta #
#       test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
#     }
#     #
#     #print(c(i,'training'))
#   }
#   
#   # get threshold #
#   thre_iid <- quantile(test_sta_iid_list, quantile_val)
#   
#   
#   
#   ### begine detect for test data set ###
#   for (i in 1:sim_num){
#     #
#     seed_test <- seed_test + 1
#     set.seed(seed_test)
#     # test data #
#     data_change_train <- data_with_noise_paper_ar(n_train,real_changes=n_train,segment_level=c(pre_change,post_change),
#                                                   p_order,q_order,p_para,q_para,sd)$data.vec
#     #
#     data_change_test <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                                  p_order,q_order,p_para,q_para,sd)$data.vec
#     
#     # estimate ar para and pre mean #
#     ar_est_info <- ar.yw(data_change_train, order.max = p_order, aic = FALSE)
#     ar_est <- ar_est_info$ar
#     # estimate pre #
#     pre_est <- ar_est_info$x.mean
#     
#     # prewittn or not #
#     if (prewhitting){
#       data_pre_witten <- pre_witten(data.point=data_change_test,rho=ar_est)
#       # detect #
#       if (pre_known){
#         theta0 <- (1-sum(ar_est))*pre_est
#       } else {
#         theta0 <- NA
#       }
#       res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
#       # store stop point #
#       stop_list <- c(stop_list, res_arp$n)
#     } else {
#       data_pre_witten <- data_change_test
#       # detect #
#       if (pre_known){
#         theta0 <- pre_est
#       } else {
#         theta0 <- NA
#       }
#       res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = theta0, args = list(), adp_max_check = F)
#       # store stop point #
#       stop_list <- c(stop_list, res_arp$n)
#     }
#     #print(c(i,'detect'))
#     sim_num_seed <- rbind(sim_num_seed, c(i, seed_test))
#   }
#   
#   ###
#   list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_iid, sim_num_seed=sim_num_seed)
# }




















