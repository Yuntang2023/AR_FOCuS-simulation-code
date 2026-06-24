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
detect_case <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_quan_val, sim_num_thre, max_ar_order, pre_known){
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
  data_size_none <- length(data_test)
  
  #
  sim_num <- 100
  opt_test_list <- test_sta_iid_list <- NULL
  
  #
  for (i in 1:sim_num_thre){
    seed_train <- seed_train + 1
    set.seed(seed_train)
    
    # simulate none change data set #
    data_none_thre <- data_with_noise_paper_ar(data_size_none,real_changes=data_size_none,segment_level=c(pre_est,pre_est),
                                               p_order=length(ar_est),q_order=0,p_para=ar_est,q_para=NULL,sd=sd_est)$data.none
    
    # get arp threshold #
    if (pre_known){
      res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=pre_est, mu0_arp=pre_est)
    } else {
      res_arp <- focus_offline(Y=data_none_thre, threshold=Inf, type='arp', rho=ar_est, theta0=NULL, mu0_arp=NULL)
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
  sta_arp <- NULL
  sta_iid <- rep(NA,length(ar_est))
  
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
    data_pre_witten <- c(rep(NA,length(ar_est)),data_pre_witten)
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
  #Y <- data_pre_witten
  len_y <- length(data_pre_witten)
  #
  start <- if(prewhitting){length(ar_est)+1}else{1}
  end <- FALSE
  #
  while ( (start < len_y) && (!end) ){
    #
    old_start <- start
    #Y <- data_test[start:len_y]
    Y <- data_pre_witten[start:len_y]
    #
    det <- detector_create("univariate", mu0_arp=theta0)
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "gaussian")
      sta_iid <- c(sta_iid, result$stat)
      
      # detected changepoint #
      cpt_iid <- result$changepoint
      stop_iid <- result$stopping_time
      
      #
      if (result$stat > thre_iid) {
        cpt_iid_list <- c(cpt_iid_list, cpt_iid + start - 1)
        stop_iid_list <- c(stop_iid_list, stop_iid + start - 1)
        delay_iid_list <- c(delay_iid_list, stop_iid - cpt_iid)
        #
        start <- start + stop_iid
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
      if (abs(cpt_iid - cpt_arp) <= within_win) {
        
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
detect_case_no_thretuning <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_iid, thre_arp, sim_num_thre, max_ar_order, pre_known){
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
  data_size_none <- length(data_test)
  
  #
  sim_num <- 100
  opt_test_list <- test_sta_iid_list <- NULL
  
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
  #Y <- data_pre_witten
  len_y <- length(data_pre_witten)
  #
  start <- 1
  end <- FALSE
  #
  while ( (start < len_y) && (!end) ){
    #
    old_start <- start
    #Y <- data_test[start:len_y]
    Y <- data_pre_witten[start:len_y]
    #
    det <- detector_create("univariate", mu0_arp=theta0)
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "gaussian")
      sta_iid <- c(sta_iid, result$stat)
      
      # detected changepoint #
      if (prewhitting){
        cpt_iid <- result$changepoint + length(ar_est)
        stop_iid <- result$stopping_time + length(ar_est)
      } else {
        cpt_iid <- result$changepoint
        stop_iid <- result$stopping_time
      }
      
      #
      if (result$stat > thre_iid) {
        cpt_iid_list <- c(cpt_iid_list, cpt_iid + start - 1)
        stop_iid_list <- c(stop_iid_list, stop_iid + start - 1)
        delay_iid_list <- c(delay_iid_list, stop_iid - cpt_iid)
        #
        start <- start + stop_iid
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
threhold_tuning <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_quan_val, sim_num_thre, max_ar_order, pre_known){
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




plot_cut <- function(data_test, interval_left, interval_right, res, thre_iid, thre_arp, prewhiten){
  # initialization
  sta_arp <- res$sta_arp
  sta_iid <- res$sta_iid
  stop_arp_point <- res$stop_arp_list
  stop_iid_point <- res$stop_iid_list
  cpt_arp_point <- res$cpt_arp_list
  cpt_iid_point <- res$cpt_iid_list
  #
  iid_sta_name <- if(prewhiten){iid_sta_name="FOCuS_prewhiten stat"}else{iid_sta_name="FOCuS stat"}
  
  # prepare for plot
  idx <- interval_left:interval_right
  data_set <- data_test[idx]
  sta_arp_curve <- sta_arp[idx]
  sta_iid_curve <- sta_iid[idx]
  
  scale_to <- function(x, height = 0.9) {
    x <- x - mean(x, na.rm = TRUE)
    m <- max(abs(x), na.rm = TRUE)
    if (m == 0 || is.na(m)) return(rep(0, length(x)))
    x / m * height
  }
  
  data_y <- scale_to(data_set, height = 0.9)
  arp_y  <- scale_to(sta_arp_curve, height = 0.9)
  iid_y  <- scale_to(sta_iid_curve, height = 0.9)
  
  row_gap <- 2
  row_y <- c(
    data     = 3 * row_gap,
    arp_stat = 2 * row_gap,
    iid_stat = 1 * row_gap
  )
  
  # remove names from scalar values
  data_base <- unname(row_y["data"])
  arp_base  <- unname(row_y["arp_stat"])
  iid_base  <- unname(row_y["iid_stat"])
  
  # stop points
  stop_arp_in <- stop_arp_point[stop_arp_point %in% idx]
  stop_iid_in <- stop_iid_point[stop_iid_point %in% idx]
  
  arp_stop_df <- data.frame(
    x = stop_arp_in,
    y = arp_y[match(stop_arp_in, idx)] + arp_base
  )
  
  iid_stop_df <- data.frame(
    x = stop_iid_in,
    y = iid_y[match(stop_iid_in, idx)] + iid_base
  )
  
  # changepoints
  cpt_arp_in <- cpt_arp_point[cpt_arp_point %in% idx]
  cpt_iid_in <- cpt_iid_point[cpt_iid_point %in% idx]
  
  arp_cp_df <- data.frame(x = cpt_arp_in)
  iid_cp_df <- data.frame(x = cpt_iid_in)
  
  cp_half_height <- 0.25
  arp_cp_offset <- 0.45
  iid_cp_offset <- 0.45
  
  # threshold
  arp_th_raw <- thre_arp
  iid_th_raw <- thre_iid
  
  arp_th_value <- tail(scale_to(c(sta_arp_curve, arp_th_raw), height = 0.5), 1)
  iid_th_value <- tail(scale_to(c(sta_iid_curve, iid_th_raw), height = 0.5), 1)
  
  # line data
  line_df <- rbind(
    data.frame(x = idx, y = data_y + data_base, series = "Data"),
    data.frame(x = idx, y = arp_y  + arp_base,  series = "AR.FOCuS stat"),
    data.frame(x = idx, y = iid_y  + iid_base,  series = "FOCuS stat")
  )
  
  # stop data
  stop_df <- rbind(
    transform(arp_stop_df, series = "AR.FOCuS stop"),
    transform(iid_stop_df, series = "FOCuS stop")
  )
  
  # changepoint data
  arp_cp_df2 <- data.frame(
    x = arp_cp_df$x,
    y0 = (arp_base - arp_cp_offset) - cp_half_height,
    y1 = (arp_base - arp_cp_offset) + cp_half_height,
    series = "AR.FOCuS cpt"
  )
  
  iid_cp_df2 <- data.frame(
    x = iid_cp_df$x,
    y0 = (iid_base - iid_cp_offset) - cp_half_height,
    y1 = (iid_base - iid_cp_offset) + cp_half_height,
    series = "FOCuS cpt"
  )
  
  cp_df <- rbind(arp_cp_df2, iid_cp_df2)
  
  # threshold data
  th_df <- data.frame(
    x0 = min(idx),
    x1 = max(idx),
    y  = c(arp_th_value + arp_base, iid_th_value + iid_base),
    series = c("AR.FOCuS threshold", "FOCuS threshold")
  )
  
  # colors
  col_line <- c(
    "Data"          = "grey20",
    "AR.FOCuS stat" = "grey20",
    "FOCuS stat"    = "grey20"
  )
  
  col_th <- c(
    "AR.FOCuS threshold" = "#2ca02c",
    "FOCuS threshold"    = "#2ca02c"
  )
  
  # plot
  p <- ggplot() +
    
    geom_line(
      data = line_df,
      aes(x = x, y = y, color = series),
      linewidth = 1.05
    ) +
    
    geom_segment(
      data = th_df,
      aes(x = x0, xend = x1, y = y, yend = y, color = series),
      linetype = "dashed",
      linewidth = 1.15
    ) +
    
    geom_point(
      data = stop_df,
      aes(x = x, y = y),
      shape = 21,
      fill = "white",
      color = "#d62728",
      size = 2.4,
      stroke = 1.0
    ) +
    
    geom_segment(
      data = cp_df,
      aes(x = x, xend = x, y = y0, yend = y1),
      linewidth = 0.9,
      color = "#d62728"
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = data_base - 0.25,
      label = "data",
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = arp_base - 0.25,
      label = "AR.FOCuS stat",
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = iid_base-0.25,
      label = iid_sta_name,
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    scale_color_manual(
      values = c(col_line, col_th),
      breaks = c(
        "Data",
        "AR.FOCuS stat",
        "FOCuS stat",
        "AR.FOCuS threshold",
        "FOCuS threshold"
      ),
      name = NULL
    ) +
    
    coord_cartesian(xlim = c(min(idx), max(idx))) +
    
    scale_x_continuous(
      breaks = sort(unique(c(
        pretty(idx, n = 6),
        interval_left,
        interval_right
      ))),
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


plot_cut_all_methods <- function(data_test, interval_left, interval_right, res,
                                 thre_iid, thre_arp, sta_iid_prewhiten, stop_iid_prewhiten_point, cpt_iid_prewhiten_point, thre_iid_prewhiten) {
  
  # initialization
  sta_arp <- res$sta_arp
  sta_iid <- res$sta_iid
  sta_iid_prewhiten <- sta_iid_prewhiten
  
  stop_arp_point <- res$stop_arp_list
  stop_iid_point <- res$stop_iid_list
  stop_iid_prewhiten_point <- stop_iid_prewhiten_point
  
  cpt_arp_point <- res$cpt_arp_list
  cpt_iid_point <- res$cpt_iid_list
  cpt_iid_prewhiten_point <- cpt_iid_prewhiten_point
  
  
  # prepare for plot
  idx <- interval_left:interval_right
  data_set <- data_test[idx]
  sta_arp_curve <- sta_arp[idx]
  sta_iid_curve <- sta_iid[idx]
  sta_iid_prewhiten_curve <- sta_iid_prewhiten[idx]
  
  # scale function #
  scale_to <- function(x, height) {
    #x <- x - mean(x, na.rm = TRUE)
    m <- max(abs(x), na.rm = TRUE)
    if (m == 0 || is.na(m)) return(rep(0, length(x)))
    x / m
  }
  
  # scale data #
  data_y <- scale_to(data_set, height = 0.9)
  
  # threshold
  arp_th_raw <- thre_arp
  iid_th_raw <- thre_iid
  iid_prewhiten_th_raw <- thre_iid_prewhiten
  
  # sta value scale #
  arp_y  <- scale_to(c(sta_arp_curve, arp_th_raw), height = 0.9)
  iid_y  <- scale_to(c(sta_iid_curve, iid_th_raw), height = 0.9)
  iid_prewhiten_y <- scale_to(c(sta_iid_prewhiten_curve, iid_prewhiten_th_raw), height = 0.9)
  
  # drop last one #
  arp_y <- arp_y[-length(arp_y)]
  iid_y <- iid_y[-length(iid_y)]                            
  iid_prewhiten_y <- iid_prewhiten_y[-length(iid_prewhiten_y)]                          
  
  # scale for threshold #
  arp_th_value <- tail(scale_to(c(sta_arp_curve, arp_th_raw), height = 0.9), 1)
  iid_th_value <- tail(scale_to(c(sta_iid_curve, iid_th_raw), height = 0.9), 1)
  iid_prewhiten_th_value <- tail(
    scale_to(c(sta_iid_prewhiten_curve, iid_prewhiten_th_raw), height = 0.9),
    1
  )
  
  #
  row_gap <- 2
  row_y <- c(
    data          = 4 * row_gap,
    arp_stat      = 3 * row_gap,
    iid_prewhiten = 2 * row_gap,
    iid_stat      = 1 * row_gap
  )
  
  data_base <- unname(row_y["data"])
  arp_base  <- unname(row_y["arp_stat"])
  iid_base  <- unname(row_y["iid_stat"])
  iid_prewhiten_base <- unname(row_y["iid_prewhiten"])
  
  # stop points
  stop_arp_in <- stop_arp_point[stop_arp_point %in% idx]
  stop_iid_in <- stop_iid_point[stop_iid_point %in% idx]
  stop_iid_prewhiten_in <- stop_iid_prewhiten_point[
    stop_iid_prewhiten_point %in% idx
  ]
  
  arp_stop_df <- data.frame(
    x = stop_arp_in,
    y = arp_y[match(stop_arp_in, idx)] + arp_base
  )
  
  iid_stop_df <- data.frame(
    x = stop_iid_in,
    y = iid_y[match(stop_iid_in, idx)] + iid_base
  )
  
  iid_prewhiten_stop_df <- data.frame(
    x = stop_iid_prewhiten_in,
    y = iid_prewhiten_y[match(stop_iid_prewhiten_in, idx)] +
      iid_prewhiten_base
  )
  
  # changepoints
  cpt_arp_in <- cpt_arp_point[cpt_arp_point %in% idx]
  cpt_iid_in <- cpt_iid_point[cpt_iid_point %in% idx]
  cpt_iid_prewhiten_in <- cpt_iid_prewhiten_point[
    cpt_iid_prewhiten_point %in% idx
  ]
  
  arp_cp_df <- data.frame(x = cpt_arp_in)
  iid_cp_df <- data.frame(x = cpt_iid_in)
  iid_prewhiten_cp_df <- data.frame(x = cpt_iid_prewhiten_in)
  
  cp_half_height <- 0.25
  arp_cp_offset <- 0.45
  iid_cp_offset <- 0.45
  iid_prewhiten_cp_offset <- 0.45
  
  # line data
  line_df <- rbind(
    data.frame(x = idx, y = data_y + data_base, series = "Data"),
    data.frame(x = idx, y = arp_y + arp_base, series = "AR.FOCuS stat"),
    data.frame(x = idx, y = iid_y + iid_base, series = "FOCuS stat"),
    data.frame(
      x = idx,
      y = iid_prewhiten_y + iid_prewhiten_base,
      series = "FOCuS_prewhiten stat"
    )
  )
  
  # stop data
  stop_df <- rbind(
    transform(arp_stop_df, series = "AR.FOCuS stop"),
    transform(iid_stop_df, series = "FOCuS stop"),
    transform(iid_prewhiten_stop_df, series = "FOCuS_prewhiten stop")
  )
  
  # changepoint data
  arp_cp_df2 <- data.frame(
    x = arp_cp_df$x,
    y0 = (arp_base - arp_cp_offset) - cp_half_height,
    y1 = (arp_base - arp_cp_offset) + cp_half_height,
    series = "AR.FOCuS cpt"
  )
  
  iid_cp_df2 <- data.frame(
    x = iid_cp_df$x,
    y0 = (iid_base - iid_cp_offset) - cp_half_height,
    y1 = (iid_base - iid_cp_offset) + cp_half_height,
    series = "FOCuS cpt"
  )
  
  iid_prewhiten_cp_df2 <- data.frame(
    x = iid_prewhiten_cp_df$x,
    y0 = (iid_prewhiten_base - iid_prewhiten_cp_offset) - cp_half_height,
    y1 = (iid_prewhiten_base - iid_prewhiten_cp_offset) + cp_half_height,
    series = "FOCuS_prewhiten cpt"
  )
  
  cp_df <- rbind(
    arp_cp_df2,
    iid_cp_df2,
    iid_prewhiten_cp_df2
  )
  
  # threshold data
  th_df <- data.frame(
    x0 = min(idx),
    x1 = max(idx),
    y = c(
      arp_th_value + arp_base,
      iid_th_value + iid_base,
      iid_prewhiten_th_value + iid_prewhiten_base
    ),
    series = c(
      "AR.FOCuS threshold",
      "FOCuS threshold",
      "FOCuS_prewhiten threshold"
    )
  )
  
  # colors
  col_line <- c(
    "Data"                  = "grey20",
    "AR.FOCuS stat"          = "grey20",
    "FOCuS stat"             = "grey20",
    "FOCuS_prewhiten stat"   = "grey20"
  )
  
  col_th <- c(
    "AR.FOCuS threshold"        = "#2ca02c",
    "FOCuS threshold"           = "#2ca02c",
    "FOCuS_prewhiten threshold" = "#2ca02c"
  )
  
  # plot
  p <- ggplot() +
    
    geom_line(
      data = line_df,
      aes(x = x, y = y, color = series),
      linewidth = 1.05
    ) +
    
    geom_segment(
      data = th_df,
      aes(x = x0, xend = x1, y = y, yend = y, color = series),
      linetype = "dashed",
      linewidth = 1.15
    ) +
    
    geom_point(
      data = stop_df,
      aes(x = x, y = y),
      shape = 21,
      fill = "white",
      color = "#d62728",
      size = 2.4,
      stroke = 1.0
    ) +
    
    geom_segment(
      data = cp_df,
      aes(x = x, xend = x, y = y0, yend = y1),
      linewidth = 0.9,
      color = "#d62728"
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = data_base - 0.25,
      label = "data",
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = arp_base - 0.25,
      label = "AR.FOCuS stat",
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = iid_base - 0.25,
      label = "FOCuS stat",
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    annotate(
      "label",
      x = min(idx),
      y = iid_prewhiten_base - 0.25,
      label = "FOCuS_prewhiten stat",
      hjust = 0,
      size = 3.2,
      alpha = 0.75
    ) +
    
    scale_color_manual(
      values = c(col_line, col_th),
      breaks = c(
        "Data",
        "AR.FOCuS stat",
        "FOCuS stat",
        "FOCuS_prewhiten stat",
        "AR.FOCuS threshold",
        "FOCuS threshold",
        "FOCuS_prewhiten threshold"
      ),
      name = NULL
    ) +
    
    coord_cartesian(xlim = c(min(idx), max(idx))) +
    
    scale_x_continuous(
      breaks = sort(unique(c(
        pretty(idx, n = 6),
        interval_left,
        interval_right
      ))),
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



###
generate_cut_plot_BT <- function(index, cut_index, edge_left, edge_right, filter_BT_dataframe, res_multiple_dataframe, res_summary_dataframe, threshold_dataframe, prewhiten){
  # initialization #
  data_test <- filter_BT_dataframe[filter_BT_dataframe$source==index,]$value
  res_multiple <- res_multiple_dataframe[[index]]
  res_summary <- res_summary_dataframe[res_summary_dataframe$id==index,]
  # select threshold #
  thre_iid <- if(prewhiten){threshold_dataframe[index,3]}else{threshold_dataframe[index,1]}
  thre_arp <- threshold_dataframe[index,2]
  
  # select which interval, could check res_summary above #
  i <- cut_index
  interval_left <- min(res_summary[i,4], res_summary[i,5]) - edge_left
  interval_right <- max(res_summary[i+1,4], res_summary[i+1,5]) + edge_right
  
  # plot the cut #
  cutplot <- plot_cut(data_test=data_test, interval_left=interval_left, interval_right=interval_right, res=res_multiple, thre_iid=thre_iid, thre_arp=thre_arp, prewhiten=prewhiten)
  print(cutplot)
}




#
detect_case_no_thretuning_prewhiten <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_iid_prewhiten, sim_num_thre, max_ar_order, pre_known){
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
  data_size_none <- length(data_test)
  
  #
  sim_num <- 100
  opt_test_list <- test_sta_iid_list <- NULL
  
  ########## detect for test data set ##############
  delay_arp_list <- delay_iid_list <- NULL
  cpt_arp_list <- cpt_iid_list <- stop_arp_list <- stop_iid_list <-  delay_arp_list <- delay_iid_list <- NULL
  sta_arp <- NULL
  sta_iid <- rep(NA,length(ar_est))
  
  ### iid sequential detect ###
  if (prewhitting){
    data_pre_witten <- pre_witten(data.point=data_test,rho=ar_est)
    data_pre_witten <- c(rep(NA,length(ar_est)),data_pre_witten)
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
  #Y <- data_pre_witten
  len_y <- length(data_pre_witten)
  #
  start <- length(ar_est)+1
  end <- FALSE
  #
  while ( (start < len_y) && (!end) ){
    #
    old_start <- start
    #Y <- data_test[start:len_y]
    Y <- data_pre_witten[start:len_y]
    #
    det <- detector_create("univariate", mu0_arp=theta0)
    #
    for (i in seq_along(Y)) {
      detector_update(det, Y[i])
      result <- get_statistics(det, family = "gaussian")
      sta_iid <- c(sta_iid, result$stat)
      
      # detected changepoint #
      cpt_iid <- result$changepoint
      stop_iid <- result$stopping_time
      
      #
      if (result$stat > thre_iid_prewhiten) {
        cpt_iid_list <- c(cpt_iid_list, cpt_iid + start - 1)
        stop_iid_list <- c(stop_iid_list, stop_iid + start - 1)
        delay_iid_list <- c(delay_iid_list, stop_iid - cpt_iid)
        #
        start <- start + stop_iid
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
       ar_est_info=ar_est_info, sta_iid=sta_iid)
}


#
threhold_tuning_prewhiten <- function(df_norm2, prewhitting, train_size, test_size, win_size, thre_quan_val, sim_num_thre, max_ar_order, pre_known){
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
  thre_iid <- quantile(test_sta_iid_list, quantile_val)
  
  #
  list(thre_iid=thre_iid, ar_est_info=ar_est_info)
}











# 
# #
# plot_change <- function(df_norm2, train_size, test_size, win_size, cpt_iid_list, cpt_arp_list){
#   #
#   data_train_original <- df_norm2[1:train_size]
#   data_test_original <- df_norm2[(train_size+1):(train_size+test_size)]
#   
#   # filter out analomy #
#   data_train <- filter_anomaly(data_point=data_train_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
#   data_test <- filter_anomaly(data_point=data_test_original, win_size=win_size, quan_lower=0.1, quan_upper=0.9)
#   
#   #
#   df_test_processed <- data.frame(
#     t = seq_along(data_test),
#     y = data_test
#   )
#   #
#   pl_test <- ggplot(df_test_processed, aes(x = t, y = y)) +
#     geom_line() +
#     geom_vline(
#       xintercept = cpt_arp_list,
#       color = "red",
#       linetype = "solid",
#       linewidth = 0.4
#     ) +
#     geom_vline(
#       xintercept = cpt_iid_list,
#       color = "blue",
#       linetype = "dashed",
#       linewidth = 0.8
#     )
#   #
#   output <- ggplotly(pl_test)
#   output
# }







