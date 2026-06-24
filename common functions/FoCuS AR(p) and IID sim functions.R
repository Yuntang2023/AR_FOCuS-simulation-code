library(Rcpp)
source('update arfocus R code.R')
library(focus)
library(future)
library(future.apply)
plan(multisession, workers = 10)

##
sim_test_arp_parale <- function(n,real_changes,pre_change,post_change,
                                  p_order,q_order,p_para,q_para,sd,
                                  sim_num, quantile_val, seed_train_start=1, seed_test_start=200, known_prechange){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  
  #
  if (known_prechange){
    pre_change_mean <- pre_change
  } else {
    pre_change_mean <- NULL
  }
  
  ####
  sim_cores <- 10
  sim_num_thre <- ceiling(sim_num / sim_cores)
  
  ### threshold paralell ###
  results_thre <- future_lapply(seq_len(sim_cores), function(j) {
    
    opt_test_list_j <- numeric(0)
    
    seed_train_j <- seed_train_start + (j - 1) * sim_num_thre
    
    for (i in seq_len(sim_num_thre)) {
      
      global_i <- (j - 1) * sim_num_thre + i
      if (global_i > sim_num) break
      
      set.seed(seed_train_j + i)
      
      data1 <- data_with_noise_paper_ar(
        n,
        real_changes,
        segment_level = c(pre_change, post_change),
        p_order,
        q_order,
        p_para,
        q_para,
        sd
      )
      
      if (p_order==1){
        p_para_plug <- c(p_para, 0.0)
      }else {
        p_para_plug <- p_para
      }
      
      
      res_arp <- Focus_arp(
        data.point = data1$data.none,
        rho = p_para_plug,
        lambda = Inf,
        pre_change_mean = pre_change_mean,
        prune = TRUE
      )
      
      opt_test_list_j <- c(opt_test_list_j, max(res_arp$stat_history))
    }
    
    opt_test_list_j
  },
  future.seed = NULL)
  
  opt_test_list <- unlist(results_thre)
  thre_deter <- quantile(opt_test_list, quantile_val)
  
  
  
  ### detection parallel ###
  results_test <- future_lapply(seq_len(sim_cores), function(j){
    #
    cpt_list_j <- numeric(0)
    stop_list_j <- numeric(0)
    
    #
    seed_test_j <- seed_test_start + (j - 1) * sim_num_thre
    
    #
    for(i in seq_len(sim_num_thre)){
      
      global_i <- (j - 1) * sim_num_thre + i
      if(global_i > sim_num) break
      
      set.seed(seed_test_j + i)
      
      data1 <- data_with_noise_paper_ar(
        n,
        real_changes,
        segment_level = c(pre_change, post_change),
        p_order,
        q_order,
        p_para,
        q_para,
        sd
      )
      
      if (p_order==1){
        p_para_plug <- c(p_para, 0.0)
      } else {
        p_para_plug <- p_para
      }
      
      res_arp <- Focus_arp(
        data.point = data1$data.vec,
        rho = p_para_plug,
        lambda = thre_deter,
        pre_change_mean = pre_change_mean,
        prune = TRUE
      )
      
      cpt_list_j <- c(cpt_list_j, res_arp$cpt+length(p_para_plug))
      stop_list_j <- c(stop_list_j, res_arp$stop_point+length(p_para_plug))
    }
    
    list(
      cpt_list = cpt_list_j,
      stop_list = stop_list_j
    )
  },
  future.seed = NULL
  )
  
  # combine
  cpt_list <- unlist(lapply(results_test, `[[`, "cpt_list"))
  stop_list <- unlist(lapply(results_test, `[[`, "stop_list"))
  
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_deter)
}





##
sim_test_arp_arassume_parale <- function(n,real_changes,pre_change,post_change,
                                p_order,q_order,p_para,q_para,sd, ar_assume,
                                sim_num, quantile_val, seed_train_start=1, seed_test_start=200, known_prechange){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  
  #
  if (known_prechange){
    pre_change_mean <- pre_change
  } else {
    pre_change_mean <- NULL
  }
  
  ####
  sim_cores <- 10
  sim_num_thre <- ceiling(sim_num / sim_cores)
  
  ### threshold paralell ###
  results_thre <- future_lapply(seq_len(sim_cores), function(j) {
    
    opt_test_list_j <- numeric(0)
    
    seed_train_j <- seed_train_start + (j - 1) * sim_num_thre
    
    for (i in seq_len(sim_num_thre)) {
      
      global_i <- (j - 1) * sim_num_thre + i
      if (global_i > sim_num) break
      
      set.seed(seed_train_j + i)
      
      data1 <- data_with_noise_paper_ar(
        n,
        real_changes,
        segment_level = c(pre_change, post_change),
        p_order,
        q_order,
        p_para,
        q_para,
        sd
      )
      
      if (length(ar_assume)==1){
        p_para_plug <- c(ar_assume, 0.0)
      }else {
        p_para_plug <- ar_assume
      }
      
      
      res_arp <- Focus_arp(
        data.point = data1$data.none,
        rho = p_para_plug,
        lambda = Inf,
        pre_change_mean = pre_change_mean,
        prune = TRUE
      )
      
      opt_test_list_j <- c(opt_test_list_j, max(res_arp$stat_history))
    }
    
    opt_test_list_j
  },
  future.seed = NULL)
  
  opt_test_list <- unlist(results_thre)
  thre_deter <- quantile(opt_test_list, quantile_val)
  
  
  
  ### detection parallel ###
  results_test <- future_lapply(seq_len(sim_cores), function(j){
    #
    cpt_list_j <- numeric(0)
    stop_list_j <- numeric(0)
    
    #
    seed_test_j <- seed_test_start + (j - 1) * sim_num_thre
    
    #
    for(i in seq_len(sim_num_thre)){
      
      global_i <- (j - 1) * sim_num_thre + i
      if(global_i > sim_num) break
      
      set.seed(seed_test_j + i)
      
      data1 <- data_with_noise_paper_ar(
        n,
        real_changes,
        segment_level = c(pre_change, post_change),
        p_order,
        q_order,
        p_para,
        q_para,
        sd
      )
      
      if (length(ar_assume)==1){
        p_para_plug <- c(ar_assume, 0.0)
      }else {
        p_para_plug <- ar_assume
      }
      
      res_arp <- Focus_arp(
        data.point = data1$data.vec,
        rho = p_para_plug,
        lambda = thre_deter,
        pre_change_mean = pre_change_mean,
        prune = TRUE
      )
      
      cpt_list_j <- c(cpt_list_j, res_arp$cpt+length(p_para_plug))
      stop_list_j <- c(stop_list_j, res_arp$stop_point+length(p_para_plug))
    }
    
    list(
      cpt_list = cpt_list_j,
      stop_list = stop_list_j
    )
  },
  future.seed = NULL
  )
  
  # combine
  cpt_list <- unlist(lapply(results_test, `[[`, "cpt_list"))
  stop_list <- unlist(lapply(results_test, `[[`, "stop_list"))
  
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_deter)
}




# ##
# sim_test_arp <- function(n,real_changes,pre_change,post_change,
#                          p_order,q_order,p_para,q_para,sd,
#                          sim_num, quantile_val, seed_train_start=1, seed_test_start=200, known_prechange){
#   #
#   seed_train <- seed_train_start
#   seed_test <- seed_test_start
# 
#   #
#   if (known_prechange){
#     pre_change_mean <- pre_change
#   } else {
#     pre_change_mean <- NULL
#   }
# 
#   ##### threshold selection and delay test for negative method ######
#   opt_test_list <- NULL
#   for (i in 1:sim_num){
#     #
#     seed_train <- seed_train + 1
#     set.seed(seed_train)
#     #
#     data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                       p_order,q_order,p_para,q_para,sd)
#     #print(head(data1$data.none))
#     #res_arp <- Focus_arp_rcpp(data1$data.none, p_para, lambda=Inf, pre_change_mean=pre_change_mean)
#     res_arp <- Focus_arp(data.point=data1$data.none, rho=p_para, lambda=Inf, pre_change_mean = pre_change_mean, prune=TRUE)
#     
#     #
#     opt_test_list <- c(opt_test_list, max(res_arp$stat_history))
#     print(c(i,'training'))
#   }
#   #
#   thre_deter <- quantile(opt_test_list, quantile_val)
# 
# 
# 
#   #
#   cpt_list <- stop_list <- NULL
#   for (i in 1:sim_num){
#     #
#     seed_test <- seed_test + 1
#     set.seed(seed_test)
#     #
#     data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                       p_order,q_order,p_para,q_para,sd)
#     #res_arp <- Focus_arp_rcpp(data1$data.vec, p_para, lambda=thre_deter, pre_change_mean=pre_change_mean)
#     res_arp <- Focus_arp(data.point=data1$data.vec, rho=p_para, lambda=thre_deter, pre_change_mean = pre_change_mean, prune=TRUE)
#     
#     #
#     cpt_list <- c(cpt_list, res_arp$cpt)
#     stop_list <- c(stop_list, res_arp$stop_point)
#     print(i)
#   }
#   ###
#   list(cpt_list=cpt_list+p_order, stop_list=stop_list+p_order, thre_deter=thre_deter)
# }




##############
sim_test_arp_arassume <- function(n,real_changes,pre_change,post_change,
                                  p_order,q_order,p_para,q_para,sd, ar_assume,
                                  sim_num, quantile_val, seed_train_start=1, seed_test_start=200, known_prechange){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start

  #
  if (known_prechange){
    pre_change_mean <- pre_change
  } else {
    pre_change_mean <- NULL
  }

  ##### threshold selection and delay test for negative method ######
  opt_test_list <- NULL
  for (i in 1:sim_num){
    #
    seed_train <- seed_train + 1
    set.seed(seed_train)
    #
    data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
                                      p_order,q_order,p_para,q_para,sd)
    #print(head(data1$data.none))
    res_arp <- Focus_arp_rcpp(data1$data.none, ar_assume, lambda=Inf, pre_change_mean=pre_change_mean)
    #
    opt_test_list <- c(opt_test_list, max(res_arp$stat_history))
    #print(c(i,'training'))
  }
  #
  thre_deter <- quantile(opt_test_list, quantile_val)



  #
  cpt_list <- stop_list <- NULL
  for (i in 1:sim_num){
    #
    seed_test <- seed_test + 1
    set.seed(seed_test)
    #
    data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
                                      p_order,q_order,p_para,q_para,sd)
    res_arp <- Focus_arp_rcpp(data1$data.vec, ar_assume, lambda=thre_deter, pre_change_mean=pre_change_mean)
    #
    cpt_list <- c(cpt_list, res_arp$cpt)
    stop_list <- c(stop_list, res_arp$stop_point)
    #print(i)
  }
  ###
  list(cpt_list=cpt_list, stop_list=stop_list, thre_deter=thre_deter)
}







### data set generator ###
data_with_noise_paper_ar <- function(n,real_changes,segment_level,
                                     p_order,q_order,p_para,q_para,sd){
  # generate the trend #
  real <- real_changes
  tau <- c(0, real, n)
  seg_rep <- c(real,n) - c(0,real)
  f <- rep(segment_level, seg_rep)
  # generate the noise #
  noise <- arima.sim(list(order=c(p_order,0,q_order), ar=p_para, ma=q_para), n=length(f), sd=sd)
  # trend + noise #
  data.vec <- f + noise
  data.none <- rep(segment_level[1],n) + noise
  # show the results #
  list(real=real,data.vec=data.vec,data.none=data.none,f=f)
}






# # prewitten function #
# pre_witten <- function(data.point,rho){
#   Y <- data.point
#   n <- length(Y)
#   p <- length(rho)
#   #
#   Y_prewhit <- Y[(p+1):n]
#   #
#   for (i in 1:length(rho)){
#     Y_prewhit <- Y_prewhit - rho[i]*Y[(p+1-i):(n-i)]
#   }
#   #
#   Y_before <- c(Y[1])
#   #
#   if (p==1){
#     out <- c(Y_before, Y_prewhit)
#   } else {
#     for (i in 2:p){
#       Y_before <- c(Y_before, Y[i]-rho[1:(i-1)]%*%Y[(i-1):1])
#     }
#     out <- c(Y_before, Y_prewhit)
#   }
#   #
#   out
# }



# prewitten function #
pre_witten <- function(data.point,rho){
  Y <- data.point
  n <- length(Y)
  p <- length(rho)
  Y_prewhit <- Y[(p+1):n]
  #
  for (i in 1:length(rho)){
    Y_prewhit <- Y_prewhit - rho[i]*Y[(p+1-i):(n-i)]
  }
  #
  Y_prewhit
}



sim_test_iid_parale <- function(n, real_changes, pre_change, post_change,
                                  p_order, q_order, p_para, q_para, sd,
                                  sim_num, quantile_val,
                                  seed_train_start = 1,
                                  seed_test_start = 200,
                                  known_prechange,
                                  prewhitting) {
  ##
  if (known_prechange) {
    pre_change_mean <- pre_change
  } else {
    pre_change_mean <- NA
  }
  
  ####
  sim_cores <- 10
  sim_num_thre <- ceiling(sim_num / sim_cores)
  
  ### threshold selection ###
  results_thre <- future_lapply(
    seq_len(sim_cores),
    function(j) {
      
      test_sta_iid_list_j <- numeric(0)
      
      seed_train_j <- seed_train_start + (j - 1) * sim_num_thre
      
      for (i in seq_len(sim_num_thre)) {
        
        global_i <- (j - 1) * sim_num_thre + i
        if (global_i > sim_num) break
        
        set.seed(seed_train_j + i)
        
        data <- data_with_noise_paper_ar(
          n,
          real_changes,
          segment_level = c(pre_change, pre_change),
          p_order,
          q_order,
          p_para,
          q_para,
          sd
        )
        
        if (prewhitting) {
          #
          if (p_order==1){
            p_para_plug <- c(p_para, 0.0)
          }else {
            p_para_plug <- p_para
          }
          
          #
          data_pre_witten <- pre_witten(
            data.point = data$data.none,
            rho = p_para_plug
          )
          
          theta0 <- if (known_prechange) {
            (1 - sum(p_para_plug)) * pre_change_mean
          } else {
            NA
          }
          
          test_sta_iid <- focus_offline(
            data_pre_witten,
            Inf,
            family = "gaussian",
            theta0 = theta0
          )
          
        } else {
          data_pre_witten <- data$data.none
          
          theta0 <- if (known_prechange) {
            pre_change_mean
          } else {
            NA
          }
          
          test_sta_iid <- focus_offline(
            data_pre_witten,
            Inf,
            family = "gaussian",
            theta0 = theta0
          )
        }
        
        test_sta_iid_list_j <- c(
          test_sta_iid_list_j,
          max(test_sta_iid$stat)
        )
      }
      
      test_sta_iid_list_j
    },
    future.seed = NULL
  )
  
  test_sta_iid_list <- unlist(results_thre)
  thre_iid <- as.numeric(quantile(test_sta_iid_list, quantile_val))
  
  ### detection simulation ###
  results_test <- future_lapply(
    seq_len(sim_cores),
    function(j) {
      
      stop_list_j <- numeric(0)
      
      seed_test_j <- seed_test_start + (j - 1) * sim_num_thre
      
      for (i in seq_len(sim_num_thre)) {
        
        global_i <- (j - 1) * sim_num_thre + i
        if (global_i > sim_num) break
        
        set.seed(seed_test_j + i)
        
        data1 <- data_with_noise_paper_ar(
          n,
          real_changes,
          segment_level = c(pre_change, post_change),
          p_order,
          q_order,
          p_para,
          q_para,
          sd
        )
        
        if (prewhitting) {
          #
          if (p_order==1){
            p_para_plug <- c(p_para, 0.0)
          }else {
            p_para_plug <- p_para
          }
          
          #
          data_pre_witten <- pre_witten(
            data.point = data1$data.vec,
            rho = p_para_plug
          )
          
          theta0 <- if (known_prechange) {
            (1 - sum(p_para_plug)) * pre_change_mean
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
            res_arp$detection_time + length(p_para_plug)
          )
          
        } else {
          data_pre_witten <- data1$data.vec
          
          theta0 <- if (known_prechange) {
            pre_change_mean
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
      }
      
      stop_list_j
    },
    future.seed = NULL
  )
  
  #
  stop_list <- unlist(results_test)
  
  #
  if (prewhitting){
    stop_list <- stop_list + p_order
  }
  
  #
  list(
    stop_list = stop_list,
    thre_iid = thre_iid,
    test_sta_iid_list = test_sta_iid_list
  )
}







sim_test_iid_arassume_parale <- function(n, real_changes, pre_change, post_change,
                                p_order, q_order, p_para, q_para, sd, ar_assume,
                                sim_num, quantile_val,
                                seed_train_start = 1,
                                seed_test_start = 200,
                                known_prechange,
                                prewhitting) {
  ##
  if (known_prechange) {
    pre_change_mean <- pre_change
  } else {
    pre_change_mean <- NA
  }
  
  ####
  sim_cores <- 10
  sim_num_thre <- ceiling(sim_num / sim_cores)
  
  ### threshold selection ###
  results_thre <- future_lapply(
    seq_len(sim_cores),
    function(j) {
      
      test_sta_iid_list_j <- numeric(0)
      
      seed_train_j <- seed_train_start + (j - 1) * sim_num_thre
      
      for (i in seq_len(sim_num_thre)) {
        
        global_i <- (j - 1) * sim_num_thre + i
        if (global_i > sim_num) break
        
        set.seed(seed_train_j + i)
        
        data <- data_with_noise_paper_ar(
          n,
          real_changes,
          segment_level = c(pre_change, pre_change),
          p_order,
          q_order,
          p_para,
          q_para,
          sd
        )
        
        if (prewhitting) {
          #
          if (length(ar_assume)==1){
            p_para_plug <- c(ar_assume, 0.0)
          }else {
            p_para_plug <- ar_assume
          }
          
          #
          data_pre_witten <- pre_witten(
            data.point = data$data.none,
            rho = p_para_plug
          )
          
          theta0 <- if (known_prechange) {
            (1 - sum(p_para_plug)) * pre_change_mean
          } else {
            NA
          }
          
          test_sta_iid <- focus_offline(
            data_pre_witten,
            Inf,
            family = "gaussian",
            theta0 = theta0
          )
          
        } else {
          data_pre_witten <- data$data.none
          
          theta0 <- if (known_prechange) {
            pre_change_mean
          } else {
            NA
          }
          
          test_sta_iid <- focus_offline(
            data_pre_witten,
            Inf,
            family = "gaussian",
            theta0 = theta0
          )
        }
        
        test_sta_iid_list_j <- c(
          test_sta_iid_list_j,
          max(test_sta_iid$stat)
        )
      }
      
      test_sta_iid_list_j
    },
    future.seed = NULL
  )
  
  test_sta_iid_list <- unlist(results_thre)
  thre_iid <- as.numeric(quantile(test_sta_iid_list, quantile_val))
  
  ### detection simulation ###
  results_test <- future_lapply(
    seq_len(sim_cores),
    function(j) {
      
      stop_list_j <- numeric(0)
      
      seed_test_j <- seed_test_start + (j - 1) * sim_num_thre
      
      for (i in seq_len(sim_num_thre)) {
        
        global_i <- (j - 1) * sim_num_thre + i
        if (global_i > sim_num) break
        
        set.seed(seed_test_j + i)
        
        data1 <- data_with_noise_paper_ar(
          n,
          real_changes,
          segment_level = c(pre_change, post_change),
          p_order,
          q_order,
          p_para,
          q_para,
          sd
        )
        
        if (prewhitting) {
          #
          if (length(ar_assume)==1){
            p_para_plug <- c(ar_assume, 0.0)
          }else {
            p_para_plug <- ar_assume
          }
          
          #
          data_pre_witten <- pre_witten(
            data.point = data1$data.vec,
            rho = p_para_plug
          )
          
          theta0 <- if (known_prechange) {
            (1 - sum(p_para_plug)) * pre_change_mean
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
            res_arp$detection_time + length(p_para_plug)
          )
          
        } else {
          data_pre_witten <- data1$data.vec
          
          theta0 <- if (known_prechange) {
            pre_change_mean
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
      }
      
      stop_list_j
    },
    future.seed = NULL
  )
  
  #
  stop_list <- unlist(results_test)
  
  #
  if (prewhitting){
    stop_list <- stop_list + p_order
  }
  
  #
  list(
    stop_list = stop_list,
    thre_iid = thre_iid,
    test_sta_iid_list = test_sta_iid_list
  )
}






# 
# ###
# sim_test_iid <- function(n,real_changes,pre_change,post_change,
#                          p_order,q_order,p_para,q_para,sd,
#                          sim_num, quantile_val, seed_train_start=1, seed_test_start=200, known_prechange, prewhitting){
#   #
#   #
#   seed_train <- seed_train_start
#   seed_test <- seed_test_start
#   #
#   if (known_prechange){
#     pre_change_mean <- pre_change
#   } else {
#     pre_change_mean <- NA
#   }
#   
#   ### threshold selection ###
#   set.seed(1)
#   test_sta_iid_list <- NULL
#   #
#   for (i in 1:sim_num){
#     #
#     seed_train <- seed_train + 1
#     set.seed(seed_train)
#     #
#     data <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change=pre_change),
#                                      p_order,q_order,p_para,q_para,sd)
#     #print(head(data$data.none))
#     # prewittn or not #
#     if (prewhitting){
#       data_pre_witten <- pre_witten(data.point=data$data.none,rho=p_para)
#       # detect #
#       test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = (1-sum(p_para))*pre_change_mean)
#       # store test sta #
#       test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
#     } else {
#       data_pre_witten <- data$data.none
#       # none change case #
#       test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = pre_change_mean)
#       # store sta #
#       test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
#     }
#     #print(c(i,'training'))
#   }
#   # sorted_iid <- sort(test_sta_iid_list)
#   # thre_iid <- sorted_iid[floor(length(sorted_iid)*quantile)]
#   thre_iid <- quantile(test_sta_iid_list, quantile_val)
#   
#   
#   
#   ### begine simulation #####
#   stop_list_list <- NULL
#   ###
#   cpt_list <- stop_list <- NULL
#   for (i in 1:sim_num){
#     #
#     seed_test <- seed_test + 1
#     set.seed(seed_test)
#     #
#     data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                       p_order,q_order,p_para,q_para,sd)
#     # prewittn or not #
#     if (prewhitting){
#       data_pre_witten <- pre_witten(data.point=data1$data.vec,rho=p_para)
#       # detect #
#       res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = (1-sum(p_para))*pre_change_mean)
#       # store stop point #
#       stop_list <- c(stop_list, res_arp$detection_time+p_order)
#     } else {
#       data_pre_witten <- data1$data.vec
#       # detect #
#       res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = pre_change_mean)
#       # store stop point #
#       stop_list <- c(stop_list, res_arp$detection_time)
#     }
#     #
#     #print(c(i,'detection'))
#   }
#   
#   ###
#   list(stop_list=stop_list, thre_iid=thre_iid)
# }



sim_test_iid_arassume <- function(n,real_changes,pre_change,post_change,
                                  p_order,q_order,p_para,q_para,sd, ar_assume,
                                  sim_num, quantile_val, seed_train_start=1, seed_test_start=200, known_prechange, prewhitting){
  #
  seed_train <- seed_train_start
  seed_test <- seed_test_start
  #
  if (known_prechange){
    pre_change_mean <- pre_change
  } else {
    pre_change_mean <- NA
  }

  ### threshold selection ###
  set.seed(1)
  test_sta_iid_list <- NULL
  #
  for (i in 1:sim_num){
    #
    seed_train <- seed_train + 1
    set.seed(seed_train)
    #
    data <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change=pre_change),
                                     p_order,q_order,p_para,q_para,sd)
    #print(head(data$data.none))
    # prewittn or not #
    if (prewhitting){
      data_pre_witten <- pre_witten(data.point=data$data.none,rho=ar_assume)
      # detect #
      test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = (1-sum(p_para))*pre_change_mean, args = list(), adp_max_check = F)
      # store test sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    } else {
      data_pre_witten <- data$data.none
      # none change case #
      test_sta_iid <- focus_offline(data_pre_witten, Inf, family = "gaussian", theta0 = pre_change_mean, args = list(), adp_max_check = F)
      # store sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    }
    #print(c(i,'training'))
  }
  # sorted_iid <- sort(test_sta_iid_list)
  # thre_iid <- sorted_iid[floor(length(sorted_iid)*quantile)]
  thre_iid <- quantile(test_sta_iid_list, quantile_val)



  ### begine simulation #####
  stop_list_list <- NULL
  ###
  cpt_list <- stop_list <- NULL
  for (i in 1:sim_num){
    #
    seed_test <- seed_test + 1
    set.seed(seed_test)
    #
    data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
                                      p_order,q_order,p_para,q_para,sd)
    # prewittn or not #
    if (prewhitting){
      data_pre_witten <- pre_witten(data.point=data1$data.vec,rho=ar_assume)
      # detect #
      res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = (1-sum(p_para))*pre_change_mean, args = list(), adp_max_check = F)
      # store stop point #
      stop_list <- c(stop_list, res_arp$n)
    } else {
      data_pre_witten <- data1$data.vec
      # detect #
      res_arp <- focus_offline(data_pre_witten, thre_iid, family = "gaussian", theta0 = pre_change_mean, args = list(), adp_max_check = F)
      # store stop point #
      stop_list <- c(stop_list, res_arp$n)
    }
    #
    #print(c(i,'detection'))
  }

  ###
  list(stop_list=stop_list, thre_iid=thre_iid)
}







# ########## test plot ##########
# pre_plot <- function(list_1, list_2, list_3, real_changes, xlim){
#   #
#   prop_1 <- ecdf(list_1)
#   xx_1 <- seq(xlim[1],xlim[2],1)
#   yy_1 <- prop_1(xx_1)
#   #
#   prop_2 <- ecdf(list_2)
#   xx_2 <- seq(xlim[1],xlim[2],1)
#   yy_2 <- prop_2(xx_2)
#   #
#   prop_3 <- ecdf(list_3)
#   xx_3 <- seq(xlim[1],xlim[2],1)
#   yy_3 <- prop_3(xx_3)
#   #
#   list(x=xx_1-real_changes, y_1=yy_1, y_2=yy_2, y_3=yy_3)
# }

# ########## test plot ##########
# pre_plot <- function(list_1, list_2, real_changes, xlim){
#   #
#   prop_1 <- ecdf(list_1)
#   xx_1 <- seq(xlim[1],xlim[2],1)
#   yy_1 <- prop_1(xx_1)
#   #
#   prop_2 <- ecdf(list_2)
#   xx_2 <- seq(xlim[1],xlim[2],1)
#   yy_2 <- prop_2(xx_2)
#   #
#   list(x=xx_1-real_changes, y_1=yy_1, y_2=yy_2)
# }

# ##
# sim_test_arp_diffsize <- function(n,real_changes,pre_change,post_change_list,
#                                   p_order,q_order,p_para,q_para,sd,
#                                   sim_num, quantile_val, seed1, seed2, known_prechange){
#   #
#   if (known_prechange){
#     pre_change_mean <- pre_change
#   } else {
#     pre_change_mean <- NULL
#   }
#
#   ##### threshold selection and delay test for negative method ######
#   set.seed(seed1)
#   opt_test_list <- NULL
#   for (i in 1:sim_num){
#     data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change=pre_change),
#                                       p_order,q_order,p_para,q_para,sd)
#     #print(head(data1$data.none))
#     res_arp <- Focus_arp_rcpp(data1$data.none, p_para, lambda=Inf, pre_change_mean=pre_change_mean)
#     #
#     opt_test_list <- c(opt_test_list, max(res_arp$stat_history))
#     print(c(i,'training'))
#   }
#   thre_deter <- quantile(opt_test_list, quantile_val)
#
#   ##### detect for different postchange mean ######
#   cpt_list_list <- stop_list_list <- NULL
#   for (post_change in post_change_list){
#     cpt_list <- stop_list <- NULL
#     set.seed(seed2)
#     for (i in 1:sim_num){
#       data1 <- data_with_noise_paper_ar(n,real_changes,segment_level=c(pre_change,post_change),
#                                         p_order,q_order,p_para,q_para,sd)
#       res_arp <- Focus_arp_rcpp(data1$data.vec, p_para, lambda=thre_deter, pre_change_mean=pre_change_mean)
#       #
#       cpt_list <- c(cpt_list, res_arp$cpt)
#       stop_list <- c(stop_list, res_arp$stop_point)
#       print(i)
#     }
#     #
#     cpt_list_list <- rbind(cpt_list_list, cpt_list)
#     stop_list_list <- rbind(stop_list_list, stop_list)
#     #
#     print(c('post change',post_change))
#   }
#   ###
#   list(cpt_info=cpt_list_list, stop_info=stop_list_list, thre_deter=thre_deter, opt_test_list=opt_test_list)
# }




