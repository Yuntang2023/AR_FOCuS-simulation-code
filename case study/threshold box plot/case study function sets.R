############# function sets ##################
############# function sets ##################
############# function sets ##################
###
source('FoCuS AR(p) and IID sim functions.R')
library(focus)
library(ggplot2)
library(plotly)
#library(ggplot2)
#library(plotly)
###
filter_anomaly <- function(data_point, win_size, quan_lower, quan_upper){
  #
  n <- length(data_point)

  #
  start <- 1

  #
  data_part_filtered_list <- anomaly_candidate_list <- NULL

  #
  while ( start < n ){
    #
    end <- start + win_size - 1

    #
    data_part <- data_point[start:end]

    #
    q_lower <- quantile(data_part, quan_lower)
    q_upper <- quantile(data_part, quan_upper)

    #
    anomaly_candidate <- NULL
    for ( i in 1:win_size ){
      #
      if ( (data_part[i]<q_lower) || (data_part[i]>q_upper) ){
        #
        anomaly_candidate <- c(anomaly_candidate, data_part[i])
      }
    }

    # record anomaly candidate #
    anomaly_candidate_list <- c(anomaly_candidate_list, anomaly_candidate)

    # filter out anomaly #
    data_part_filtered <- data_part[!data_part %in% anomaly_candidate]

    # collect filter data_part #
    data_part_filtered_list <- c(data_part_filtered_list, data_part_filtered)

    #
    start <- start + win_size
  }
  #
  data_part_filtered_list
}

#
detect_case <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_quan_val, sim_num_thre, max_ar_order){
  #
  data_train_original <- df_norm2[1:train_size]
  data_test_original <- df_norm2[(train_size+1):(train_size+test_size)]
  
  # filter out analomy #
  data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
  data_test <- filter_anomaly(data_point=data_test_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
  
  # estimate ar para using start 2000 data point #
  ar_est_info <- ar.yw(data_train, order.max = max_ar_order, aic = TRUE)
  ar_est <- ar_est_info$ar
  pre_est <- ar_est_info$x.mean
  sd_est <- sqrt(ar_est_info$var.pred)
  
  #
  seed_train <- 1
  p.max <- 10
  aic <- TRUE
  data_size_none <- length(data_test)
  
  #
  sim_num <- 100
  opt_test_list <- test_sta_iid_list <- NULL
  
  #
  pre_known <- FALSE
  
  #
  for (i in 1:sim_num_thre){
    seed_train <- seed_train + 1
    set.seed(seed_train)
    
    # simulate none change data set #
    data_none_thre <- data_with_noise_paper_ar(data_size_none,real_changes=data_size_none,segment_level=c(pre_est,pre_est),
                                               p_order=length(ar_est),q_order=0,p_para=ar_est,q_para=NULL,sd=sd_est)$data.none
    
    # get arp threshold #
    if (pre_known){
      res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=pre_est)
    } else {
      res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=NULL)
    }
    opt_test_list <- c(opt_test_list, max(res_arp$stat))
    
    # get IID threshold #
    if (prewhitting){
      data_pre_witten <- pre_witten(data.point=data_none_thre,rho=ar_est)
      # detect #
      if (pre_known){
        theta0 <- (1-sum(ar_est))*pre_est
      } else {
        theta0 <- NULL
      }
      #test_sta_iid <- Focus_arp_rcpp(data_pre_witten, rho_rcpp=c(0,0), lambda=Inf, pre_change_mean=theta0)
      test_sta_iid <- focus_offline(data_pre_witten, threshold = Inf, type = "univariate", family = "gaussian", theta0 = theta0)
      # store test sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    } else {
      data_pre_witten <- data_none_thre
      # none change case #
      if (pre_known){
        theta0 <- pre_est
      } else {
        theta0 <- NULL
      }
      #test_sta_iid <- Focus_arp_rcpp(data_pre_witten, rho_rcpp=c(0,0), lambda=Inf, pre_change_mean=theta0)
      test_sta_iid <- focus_offline(data_pre_witten, threshold = Inf, type = "univariate", family = "gaussian", theta0 = theta0)
      # store sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    }
    #
    print(c('training',i))
  }
  
  # get threshold #
  quantile_val <- thre_quan_val
  thre_deter <- quantile(opt_test_list, quantile_val)
  thre_iid <- quantile(test_sta_iid_list, quantile_val)
  
  
  
  ########## detect for test data set ##############
  delay_arp_list <- delay_iid_list <- NULL
  cpt_arp_list <- cpt_iid_list <- stop_arp_list <- stop_iid_list <-  delay_arp_list <- delay_iid_list <- NULL
  sta_arp <- sta_iid <- NULL
  
  #
  Y <- data_test
  #
  start <- 1
  len_y <- length(Y)
  end <- FALSE
  #
  while ( (start < len_y) & (!end) ){
    old_start <- start
    #
    Y <- data_test[start:len_y]
    if (pre_known){
      det <- detector_create("arp", rho = ar_est, mu0_arp=pre_est)
    } else {
      det <- detector_create("arp", rho = ar_est, mu0_arp=NULL)
    }
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "arp")
      sta_arp <- c(sta_arp, result$stat)
      #
      if (result$stat > thre_deter) {
        cpt_arp_list <- c(cpt_arp_list, result$changepoint + start - 1)
        stop_arp_list <- c(stop_arp_list, result$stopping_time + start - 1)
        delay_arp_list <- c(delay_arp_list, result$stopping_time - result$changepoint)
        #
        start <- start + result$stopping_time
        break
      }
      #print(c('arp',i))
    }
    #
    if (old_start == start){
      end = TRUE
    }
    #print(c('arp',start))
  }
  
  
  ### iid sequential detect ###
  if (prewhitting){
    data_pre_witten <- pre_witten(data.point=data_test,rho=ar_est)
    #
    if (pre_known){
      theta0 <- (1-sum(ar_est))*pre_est
    } else {
      theta0 <- NULL
    }
  } else {
    data_pre_witten <- data_test
    #
    if (pre_known){
      theta0 <- pre_est
    } else {
      theta0 <- NULL
    }
  }
  #
  Y <- data_pre_witten
  len_y <- length(data_pre_witten)
  #
  start <- 1
  end <- FALSE
  #
  while ( (start < len_y) && (!end) ){
    #
    old_start <- start
    Y <- data_test[start:len_y]
    #
    det <- detector_create("univariate", mu0_arp=theta0)
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "gaussian")
      sta_iid <- c(sta_iid, result$stat)
      #
      if (result$stat > thre_iid) {
        cpt_iid_list <- c(cpt_iid_list, result$changepoint + start - 1)
        stop_iid_list <- c(stop_iid_list, result$stopping_time + start - 1)
        delay_iid_list <- c(delay_iid_list, result$stopping_time - result$changepoint)
        #
        start <- start + result$stopping_time
        break
      }
    }
    #
    if (old_start == start){
      end = TRUE
    }
    #print(c('iid',start))
  }
  
  #
  list(cpt_iid_list=cpt_iid_list, stop_iid_list=stop_iid_list, delay_iid_list=delay_iid_list,
       cpt_arp_list=cpt_arp_list, stop_arp_list=stop_arp_list, delay_arp_list=delay_arp_list,
       thre_iid=thre_iid, thre_arp=thre_deter, ar_est_info=ar_est_info, sta_iid=sta_iid, sta_arp=sta_arp)
}


# summary close cpt #
res_cpt_sum <- function(result, within_win, measure){
  #
  cpt_arp_list <- result$cpt_arp_list
  cpt_iid_list <- result$cpt_iid_list
  stop_arp_list <- result$stop_arp_list
  stop_iid_list <- result$stop_iid_list

  # summary the results #
  stop_arp_close <- stop_iid_close <- cpt_arp_close <- cpt_iid_close <- delay_arp_list <- delay_iid_list <- cpt_true_list <- NULL

  # #
  # if ( length(cpt_iid_list) <= length(cpt_arp_list) ){
  #   min_list <- cpt_iid_list
  #   max_list <- cpt_arp_list
  # } else {
  #   min_list <- cpt_arp_list
  #   max_list <- cpt_iid_list
  # }

  #
  while (length(cpt_iid_list) > 0 && length(cpt_arp_list) > 0) {
    #
    cpt_iid <- cpt_iid_list[1]
    stop_iid <- stop_iid_list[1]
    #
    for (cpt_arp in cpt_arp_list) {
      if (abs(cpt_iid - cpt_arp) < within_win) {

        # #
        # cpt_min <- min(c(cpt_iid, cpt_arp))

        #
        stop_arp <- stop_arp_list[which(cpt_arp_list==cpt_arp)]

        #
        stop_arp_close <- c(stop_arp_close, stop_arp)
        stop_iid_close <- c(stop_iid_close, stop_iid)
        #
        cpt_arp_close <- c(cpt_arp_close, cpt_arp)
        cpt_iid_close <- c(cpt_iid_close, cpt_iid)

        # # delay
        # delay_arp_list <- c(delay_arp_list, stop_arp-cpt_min)
        # delay_iid_list <- c(delay_iid_list, stop_iid-cpt_min)

        #
        cpt_arp_list <- cpt_arp_list[cpt_arp_list!=cpt_arp]
        cpt_iid_list <- cpt_iid_list[cpt_iid_list!=cpt_iid]
        #
        stop_arp_list <- stop_arp_list[stop_arp_list!=stop_arp]
        stop_iid_list <- stop_iid_list[stop_iid_list!=stop_iid]
        #
        break
      }
    }
    #
    if ( length(which(cpt_arp_list==cpt_arp))!= 0 ){
      cpt_iid_list <- cpt_iid_list[cpt_iid_list!=cpt_iid]
      stop_iid_list <- stop_iid_list[stop_iid_list!=stop_iid]
    }
  }

  # creat data frame #
  data_frame <- data.frame(cpt_iid=cpt_iid_close, cpt_arp=cpt_arp_close, stop_iid=stop_iid_close, stop_arp=stop_arp_close)

  # different measure #
  for (i in 1:length(data_frame[,1])){
    #
    cpt_iid <- data_frame[i,1]
    cpt_arp <- data_frame[i,2]
    stop_iid <- data_frame[i,3]
    stop_arp <- data_frame[i,4]

    #
    if (measure=='min'){
      cpt_true <- min(cpt_iid, cpt_arp)
    } else if (measure=='max'){
      cpt_true <- max(cpt_iid, cpt_arp)
    } else if (measure=='mean'){
      cpt_true <- floor(mean(c(cpt_iid, cpt_arp)))
    }

    #
    cpt_true_list <- c(cpt_true_list, cpt_true)
    delay_iid_list <- c(delay_iid_list, stop_iid-cpt_true)
    delay_arp_list <- c(delay_arp_list, stop_arp-cpt_true)
  }

  #
  data_frame <- cbind(data_frame, cpt_true=cpt_true_list, delay_iid=delay_iid_list, delay_arp=delay_arp_list)

  # #
  # list(cpt_iid=cpt_iid_close, cpt_arp=cpt_arp_close, stop_iid=stop_iid_close, stop_arp=stop_arp_close,
  #      data_frame=data_frame, ave_delay_iid=mean(delay_iid_list), ave_delay_arp=mean(delay_arp_list))

  #
  list(data_frame=data_frame, ave_delay_iid=mean(delay_iid_list), ave_delay_arp=mean(delay_arp_list))
}


#
# # summary close cpt #
# res_cpt_sum <- function(result){
#   #
#   cpt_arp_list <- result$cpt_arp_list
#   cpt_iid_list <- result$cpt_iid_list
#   stop_arp_list <- result$stop_arp_list
#   stop_iid_list <- result$stop_iid_list
#
#   # summary the results #
#   stop_arp_close <- stop_iid_close <- cpt_arp_close <- cpt_iid_close <- delay_arp_list <- delay_iid_list <- NULL
#   #
#   for (i in 1:length(cpt_arp_list)){
#     for (j in 1:length(cpt_iid_list)){
#       if (abs(cpt_arp_list[i]-cpt_iid_list[j]) < 10){
#         ###
#         cpt_arp <- cpt_arp_list[i]
#         cpt_iid <- cpt_iid_list[j]
#         #
#         stop_arp <- stop_arp_list[i]
#         stop_iid <- stop_iid_list[j]
#
#         ###
#         stop_arp_close <- c(stop_arp_close, stop_arp)
#         stop_iid_close <- c(stop_iid_close, stop_iid)
#         #
#         cpt_arp_close <- c(cpt_arp_close, cpt_arp)
#         cpt_iid_close <- c(cpt_iid_close, cpt_iid)
#
#         # delay
#         delay_arp_list <- c(delay_arp_list, stop_arp-cpt_arp)
#         delay_iid_list <- c(delay_iid_list, stop_iid-cpt_iid)
#       }
#     }
#   }
#
#   #
#   list(cpt_iid=cpt_iid_close, cpt_arp=cpt_arp_close, stop_iid=stop_iid_close, stop_arp=stop_arp_close,
#        delay_iid=delay_iid_list, delay_arp=delay_arp_list, ave_delay_iid=mean(delay_iid_list), ave_delay_arp=mean(delay_arp_list))
# }


#
plot_change <- function(df_norm2, train_size, test_size, win_size, cpt_iid_list, cpt_arp_list){
  #
  data_train_original <- df_norm2[1:train_size]
  data_test_original <- df_norm2[(train_size+1):(train_size+test_size)]

  # filter out analomy #
  data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
  data_test <- filter_anomaly(data_point=data_test_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)

  #
  df_test_processed <- data.frame(
    t = seq_along(data_test),
    y = data_test
  )
  #
  pl_test <- ggplot(df_test_processed, aes(x = t, y = y)) +
    geom_line() +
    geom_vline(
      xintercept = cpt_arp_list,
      color = "red",
      linetype = "solid",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = cpt_iid_list,
      color = "blue",
      linetype = "dashed",
      linewidth = 0.8
    )
  #
  output <- ggplotly(pl_test)
  output
}



#
detect_case_no_thretuning <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_iid, thre_arp, sim_num_thre, max_ar_order){
  #
  data_train_original <- df_norm2[1:train_size]
  data_test_original <- df_norm2[(train_size+1):(train_size+test_size)]
  
  # filter out analomy #
  data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
  data_test <- filter_anomaly(data_point=data_test_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
  
  # estimate ar para using start 2000 data point #
  ar_est_info <- ar.yw(data_train, order.max = max_ar_order, aic = TRUE)
  ar_est <- ar_est_info$ar
  pre_est <- ar_est_info$x.mean
  sd_est <- sqrt(ar_est_info$var.pred)
  
  #
  seed_train <- 1
  aic <- TRUE
  data_size_none <- length(data_test)
  
  #
  sim_num <- 100
  opt_test_list <- test_sta_iid_list <- NULL
  
  #
  pre_known <- FALSE
  
  ########## detect for test data set ##############
  delay_arp_list <- delay_iid_list <- NULL
  cpt_arp_list <- cpt_iid_list <- stop_arp_list <- stop_iid_list <-  delay_arp_list <- delay_iid_list <- NULL
  sta_arp <- sta_iid <- NULL
  
  #
  Y <- data_test
  #
  start <- 1
  len_y <- length(Y)
  end <- FALSE
  #
  while ( (start < len_y) & (!end) ){
    old_start <- start
    #
    Y <- data_test[start:len_y]
    if (pre_known){
      det <- detector_create("arp", rho = ar_est, mu0_arp=pre_est)
    } else {
      det <- detector_create("arp", rho = ar_est, mu0_arp=NULL)
    }
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "arp")
      sta_arp <- c(sta_arp, result$stat)
      #
      if (result$stat > thre_arp) {
        cpt_arp_list <- c(cpt_arp_list, result$changepoint + start - 1)
        stop_arp_list <- c(stop_arp_list, result$stopping_time + start - 1)
        delay_arp_list <- c(delay_arp_list, result$stopping_time - result$changepoint)
        #
        start <- start + result$stopping_time
        break
      }
      #print(c('arp',i))
    }
    #
    if (old_start == start){
      end = TRUE
    }
    print(c('arp',start))
  }
  
  
  ### iid sequential detect ###
  if (prewhitting){
    data_pre_witten <- pre_witten(data.point=data_test,rho=ar_est)
    #
    if (pre_known){
      theta0 <- (1-sum(ar_est))*pre_est
    } else {
      theta0 <- NULL
    }
  } else {
    data_pre_witten <- data_test
    #
    if (pre_known){
      theta0 <- pre_est
    } else {
      theta0 <- NULL
    }
  }
  #
  Y <- data_pre_witten
  len_y <- length(data_pre_witten)
  #
  start <- 1
  end <- FALSE
  #
  while ( (start < len_y) && (!end) ){
    #
    old_start <- start
    Y <- data_test[start:len_y]
    #
    det <- detector_create("univariate", mu0_arp=theta0)
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "gaussian")
      sta_iid <- c(sta_iid, result$stat)
      #
      if (result$stat > thre_iid) {
        cpt_iid_list <- c(cpt_iid_list, result$changepoint + start - 1)
        stop_iid_list <- c(stop_iid_list, result$stopping_time + start - 1)
        delay_iid_list <- c(delay_iid_list, result$stopping_time - result$changepoint)
        #
        start <- start + result$stopping_time
        break
      }
    }
    #
    if (old_start == start){
      end = TRUE
    }
    print(c('iid',start))
  }
  
  #
  list(cpt_iid_list=cpt_iid_list, stop_iid_list=stop_iid_list, delay_iid_list=delay_iid_list,
       cpt_arp_list=cpt_arp_list, stop_arp_list=stop_arp_list, delay_arp_list=delay_arp_list,
       ar_est_info=ar_est_info, sta_iid=sta_iid, sta_arp=sta_arp)
}




#
threhold_tuning <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_quan_val, sim_num_thre, max_ar_order){
  #
  data_train_original <- df_norm2[1:train_size]
  data_test_original <- df_norm2[(train_size+1):(train_size+test_size)]
  
  # filter out analomy #
  data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
  
  # estimate ar para using start 2000 data point #
  ar_est_info <- ar.yw(data_train, order.max = max_ar_order, aic = TRUE)
  ar_est <- ar_est_info$ar
  pre_est <- ar_est_info$x.mean
  sd_est <- sqrt(ar_est_info$var.pred)
  
  #
  seed_train <- 1
  data_size_none <- test_size * 0.8
  
  #
  sim_num <- 100
  opt_test_list <- test_sta_iid_list <- NULL
  
  #
  pre_known <- FALSE
  
  #
  for (i in 1:sim_num_thre){
    seed_train <- seed_train + 1
    set.seed(seed_train)
    
    # simulate none change data set #
    data_none_thre <- data_with_noise_paper_ar(data_size_none,real_changes=data_size_none,segment_level=c(pre_est,pre_est),
                                               p_order=length(ar_est),q_order=0,p_para=ar_est,q_para=NULL,sd=sd_est)$data.none
    
    # get arp threshold #
    if (pre_known){
      res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=pre_est)
    } else {
      res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=NULL)
    }
    opt_test_list <- c(opt_test_list, max(res_arp$stat))
    
    # get IID threshold #
    if (prewhitting){
      data_pre_witten <- pre_witten(data.point=data_none_thre,rho=ar_est)
      # detect #
      if (pre_known){
        theta0 <- (1-sum(ar_est))*pre_est
      } else {
        theta0 <- NULL
      }
      #test_sta_iid <- Focus_arp_rcpp(data_pre_witten, rho_rcpp=c(0,0), lambda=Inf, pre_change_mean=theta0)
      test_sta_iid <- focus_offline(data_pre_witten, threshold = Inf, type = "univariate", family = "gaussian", theta0 = theta0)
      # store test sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    } else {
      data_pre_witten <- data_none_thre
      # none change case #
      if (pre_known){
        theta0 <- pre_est
      } else {
        theta0 <- NULL
      }
      #test_sta_iid <- Focus_arp_rcpp(data_pre_witten, rho_rcpp=c(0,0), lambda=Inf, pre_change_mean=theta0)
      test_sta_iid <- focus_offline(data_pre_witten, threshold = Inf, type = "univariate", family = "gaussian", theta0 = theta0)
      # store sta #
      test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
    }
    #
    print(c('training',i))
  }
  
  # get threshold #
  quantile_val <- thre_quan_val
  thre_deter <- quantile(opt_test_list, quantile_val)
  thre_iid <- quantile(test_sta_iid_list, quantile_val)
  
  #
  list(thre_iid=thre_iid, thre_arp=thre_deter, ar_est_info=ar_est_info)
}



plot_cut <- function(data_test, interval_left, interval_right, res, thre_iid, thre_arp){
  # initialization #
  sta_arp <- res$sta_arp
  sta_iid <- res$sta_iid
  stop_arp_point <- res$stop_arp_list
  stop_iid_point <- res$stop_iid_list
  cpt_arp_point <- res$cpt_arp_list
  cpt_iid_point <- res$cpt_iid_list
  thre_iid <- thre_iid
  thre_arp <- thre_arp
  
  # prepare for plot #
  idx <- interval_left:interval_right
  data_set <- data_test[idx]
  sta_arp_curve <- sta_arp[idx]
  sta_iid_curve <- sta_iid[idx]
  
  #
  scale_to <- function(x, height = 0.9){
    x <- x - mean(x, na.rm = TRUE)
    m <- max(abs(x), na.rm = TRUE)
    if (m == 0) return(rep(0, length(x)))
    x / m * height
  }
  
  #
  data_y <- scale_to(data_set,      height = 0.9)
  arp_y  <- scale_to(sta_arp_curve, height = 0.9)
  iid_y  <- scale_to(sta_iid_curve, height = 0.9)
  
  #
  row_gap <- 2
  row_y <- c(
    data     = 3 * row_gap,
    arp_stat = 2 * row_gap,
    iid_stat = 1 * row_gap
  )
  
  ###
  stop_arp_in <- stop_arp_point[stop_arp_point %in% idx]
  stop_iid_in <- stop_iid_point[stop_iid_point %in% idx]
  
  arp_stop_df <- data.frame(
    x = stop_arp_in,
    y = arp_y[match(stop_arp_in, idx)] + row_y["arp_stat"]
  )
  
  iid_stop_df <- data.frame(
    x = stop_iid_in,
    y = iid_y[match(stop_iid_in, idx)] + row_y["iid_stat"]
  )
  
  ###
  cpt_arp_in <- cpt_arp_point[cpt_arp_point %in% idx]
  cpt_iid_in <- cpt_iid_point[cpt_iid_point %in% idx]
  
  arp_cp_df <- data.frame(x = cpt_arp_in)
  iid_cp_df <- data.frame(x = cpt_iid_in)
  
  #
  cp_half_height <- 0.55
  iid_cp_offset <- 0.7
  
  # threshold horrizon
  # -----------------------
  arp_th_raw <- thre_arp
  iid_th_raw <- thre_iid 
  
  # threshold scale #
  arp_th_value <- tail(scale_to(c(sta_arp_curve, arp_th_raw), height = 0.8), 1)
  iid_th_value <- tail(scale_to(c(sta_iid_curve, iid_th_raw), height = 0.8), 1)
  
  
  ###################################################################
  
  # =========================
  # =========================
  line_df <- rbind(
    data.frame(x = idx, y = data_y + row_y["data"],     series = "Data"),
    data.frame(x = idx, y = arp_y  + row_y["arp_stat"], series = "AR.FOCuS stat"),
    data.frame(x = idx, y = iid_y  + row_y["iid_stat"], series = "FOCuS stat")
  )
  
  # stop
  stop_df <- rbind(
    transform(arp_stop_df, series = "AR.FOCuS stop"),
    transform(iid_stop_df, series = "FOCuS stop")
  )
  
  # cpt
  arp_cp_df2 <- data.frame(
    x = arp_cp_df$x,
    y0 = row_y["arp_stat"] - cp_half_height,
    y1 = row_y["arp_stat"] + cp_half_height,
    series = "AR.FOCuS cpt"
  )
  
  iid_cp_df2 <- data.frame(
    x = iid_cp_df$x,
    y0 = (row_y["iid_stat"] - iid_cp_offset) - cp_half_height,
    y1 = (row_y["iid_stat"] - iid_cp_offset) + cp_half_height,
    series = "FOCuS cpt"
  )
  
  cp_df <- rbind(arp_cp_df2, iid_cp_df2)
  
  # threshold
  th_df <- data.frame(
    x0 = min(idx), x1 = max(idx),
    y  = c(arp_th_value + row_y["arp_stat"], iid_th_value + row_y["iid_stat"]),
    series = c("AR.FOCuS threshold", "FOCuS threshold")
  )
  
  # =========================
  # =========================
  col_line <- c(
    "Data"         = "grey20",
    "AR.FOCuS stat"= "grey20",
    "FOCuS stat"   = "grey20"
  )
  
  col_stop <- c(
    "AR.FOCuS stop"= "#d62728",
    "FOCuS stop"   = "#d62728"
  )
  
  col_cp <- c(
    "AR.FOCuS cpt" = "#d62728",
    "FOCuS cpt"    = "#d62728"
  )
  
  col_th <- c(
    "AR.FOCuS threshold" = "#2ca02c",
    "FOCuS threshold"    = "#2ca02c"
  )
  
  # =========================
  # =========================
  p <- ggplot() +
    
    #
    geom_line(
      data = line_df,
      aes(x = x, y = y, color = series),
      linewidth = 1.05
    ) +
    
    # thresholds
    geom_segment(
      data = th_df,
      aes(x = x0, xend = x1, y = y, yend = y, color = series),
      linetype = "dashed",
      linewidth = 1.15
    ) +
    
    # stop points
    geom_point(
      data = stop_df,
      aes(x = x, y = y),
      shape = 21, fill = "white", color = "#d62728",
      size = 2.4, stroke = 1.0
    ) +
    
    # cpt
    geom_segment(
      data = cp_df,
      aes(x = x, xend = x, y = y0, yend = y1),
      linewidth = 0.9, color = "#d62728"
    ) +
    
    annotate("label", x = min(idx), y = row_y["data"] - 0.25,
             label = "data", hjust = 0, size = 3.2, alpha = 0.75) +
    annotate("label", x = min(idx), y = row_y["arp_stat"] - 0.25,
             label = "AR.FOCuS stat", hjust = 0, size = 3.2, alpha = 0.75) +
    annotate("label", x = min(idx), y = row_y["iid_stat"],
             label = "FOCuS stat", hjust = 0, size = 3.2, alpha = 0.75) +
    
    #
    scale_color_manual(
      values = c(col_line, col_th),
      breaks = c("Data", "AR.FOCuS stat", "FOCuS stat", "AR.FOCuS threshold", "FOCuS threshold"),
      name = NULL
    ) +
    
    #
    coord_cartesian(xlim = c(min(idx), max(idx))) +
    scale_x_continuous(
      breaks = sort(unique(c(pretty(idx, n = 6), interval_left, interval_right))),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      legend.direction = "horizontal",
      legend.spacing.x = unit(10, "pt"),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      plot.margin = margin(8, 12, 8, 12)
    )
  p
}




# #
# detect_case <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_quan_val, sim_num_thre, max_ar_order){
#   #
#   data_train_original <- df_norm2[1:train_size]
#   data_test_original <- df_norm2[(train_size+1):(train_size+test_size)]
#   
#   # filter out analomy #
#   data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
#   data_test <- filter_anomaly(data_point=data_test_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
#   
#   # estimate ar para using start 2000 data point #
#   ar_est_info <- ar.yw(data_train, order.max = max_ar_order, aic = TRUE)
#   ar_est <- ar_est_info$ar
#   pre_est <- ar_est_info$x.mean
#   sd_est <- sqrt(ar_est_info$var.pred)
#   
#   #
#   seed_train <- 1
#   p.max <- 10
#   aic <- TRUE
#   data_size_none <- length(data_test)
#   
#   #
#   sim_num <- 100
#   opt_test_list <- test_sta_iid_list <- NULL
#   
#   #
#   pre_known <- FALSE
#   
#   #
#   for (i in 1:sim_num_thre){
#     seed_train <- seed_train + 1
#     set.seed(seed_train)
#     
#     # simulate none change data set #
#     data_none_thre <- data_with_noise_paper_ar(data_size_none,real_changes=data_size_none,segment_level=c(pre_est,pre_est),
#                                                p_order=length(ar_est),q_order=0,p_para=ar_est,q_para=NULL,sd=sd_est)$data.none
#     
#     # get arp threshold #
#     if (pre_known){
#       res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=pre_est)
#     } else {
#       res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=NULL)
#     }
#     opt_test_list <- c(opt_test_list, max(res_arp$stat))
#     
#     # get IID threshold #
#     if (prewhitting){
#       data_pre_witten <- pre_witten(data.point=data_none_thre,rho=ar_est)
#       # detect #
#       if (pre_known){
#         theta0 <- (1-sum(ar_est))*pre_est
#       } else {
#         theta0 <- NULL
#       }
#       #test_sta_iid <- Focus_arp_rcpp(data_pre_witten, rho_rcpp=c(0,0), lambda=Inf, pre_change_mean=theta0)
#       test_sta_iid <- focus_offline(data_pre_witten, threshold = Inf, type = "univariate", family = "gaussian", theta0 = theta0)
#       # store test sta #
#       test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
#     } else {
#       data_pre_witten <- data_none_thre
#       # none change case #
#       if (pre_known){
#         theta0 <- pre_est
#       } else {
#         theta0 <- NULL
#       }
#       #test_sta_iid <- Focus_arp_rcpp(data_pre_witten, rho_rcpp=c(0,0), lambda=Inf, pre_change_mean=theta0)
#       test_sta_iid <- focus_offline(data_pre_witten, threshold = Inf, type = "univariate", family = "gaussian", theta0 = theta0)
#       # store sta #
#       test_sta_iid_list <- c(test_sta_iid_list, max(test_sta_iid$stat))
#     }
#     #
#     print(c('training',i))
#   }
#   
#   # get threshold #
#   quantile_val <- thre_quan_val
#   thre_deter <- quantile(opt_test_list, quantile_val)
#   thre_iid <- quantile(test_sta_iid_list, quantile_val)
#   
#   
#   
#   ########## detect for test data set ##############
#   delay_arp_list <- delay_iid_list <- NULL
#   cpt_arp_list <- cpt_iid_list <- stop_arp_list <- stop_iid_list <-  delay_arp_list <- delay_iid_list <- NULL
#   
#   #
#   Y <- data_test
#   #
#   start <- 1
#   len_y <- length(Y)
#   end <- FALSE
#   #
#   while ( (start < len_y) & (!end) ){
#     old_start <- start
#     #
#     Y <- data_test[start:len_y]
#     if (pre_known){
#       det <- detector_create("arp", rho = ar_est, mu0_arp=pre_est)
#     } else {
#       det <- detector_create("arp", rho = ar_est, mu0_arp=NULL)
#     }
#     #
#     for (i in seq_along(Y)) {
#       detector_update(det, Y[i])
#       result <- get_statistics(det, family = "arp")
#       #
#       if (result$stat > thre_deter) {
#         cpt_arp_list <- c(cpt_arp_list, result$changepoint + start - 1)
#         stop_arp_list <- c(stop_arp_list, result$stopping_time + start - 1)
#         delay_arp_list <- c(delay_arp_list, result$stopping_time - result$changepoint)
#         #
#         start <- start + result$stopping_time
#         break
#       }
#       #print(c('arp',i))
#     }
#     #
#     if (old_start == start){
#       end = TRUE
#     }
#     #print(c('arp',start))
#   }
#   
#   
#   ### iid sequential detect ###
#   if (prewhitting){
#     data_pre_witten <- pre_witten(data.point=data_test,rho=ar_est)
#     #
#     if (pre_known){
#       theta0 <- (1-sum(ar_est))*pre_est
#     } else {
#       theta0 <- NULL
#     }
#   } else {
#     data_pre_witten <- data_test
#     #
#     if (pre_known){
#       theta0 <- pre_est
#     } else {
#       theta0 <- NULL
#     }
#   }
#   #
#   Y <- data_pre_witten
#   len_y <- length(data_pre_witten)
#   #
#   start <- 1
#   end <- FALSE
#   #
#   while ( (start < len_y) && (!end) ){
#     #
#     old_start <- start
#     Y <- data_test[start:len_y]
#     #
#     det <- detector_create("univariate", mu0_arp=theta0)
#     #
#     for (i in seq_along(Y)) {
#       detector_update(det, Y[i])
#       result <- get_statistics(det, family = "gaussian")
#       #
#       if (result$stat > thre_iid) {
#         cpt_iid_list <- c(cpt_iid_list, result$changepoint + start - 1)
#         stop_iid_list <- c(stop_iid_list, result$stopping_time + start - 1)
#         delay_iid_list <- c(delay_iid_list, result$stopping_time - result$changepoint)
#         #
#         start <- start + result$stopping_time
#         break
#       }
#     }
#     #
#     if (old_start == start){
#       end = TRUE
#     }
#     #print(c('iid',start))
#   }
#   
#   #
#   list(cpt_iid_list=cpt_iid_list, stop_iid_list=stop_iid_list, delay_iid_list=delay_iid_list,
#        cpt_arp_list=cpt_arp_list, stop_arp_list=stop_arp_list, delay_arp_list=delay_arp_list,
#        thre_iid=thre_iid, thre_arp=thre_deter, ar_est_info=ar_est_info)
# }




