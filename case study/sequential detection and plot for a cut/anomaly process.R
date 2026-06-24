#### we choose third data set because it looks have a long no change data set at the beginning and can be training data ####

##

### 1. set a window with 100 data points and filter out value > Q0.95 and value < Q0.05 for 1e4 data points from BT ###
### 2. Choose 2000 training data points at the beginning and use that estimate AR para or prechange mean ### 
### 3. use estimate AR to simulate no change data set and get threshold ###
### 4. plug estimate AR and threshold to detect data set from BT ###
### (Remark) Once get a stop_point, we apply focus arp start from stop_point+1 ###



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











