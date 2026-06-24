#############
set.seed(1)

#
n <- 1e4
real_changes <- 5e3
pre_change <- 50
post_change <- 55
p_order <- 1
q_order <- 0
q_para <- NULL
sd <- 1

#
curves_0.95 <- curves_num_output(n,
                                 real_changes,
                                 segment_level = c(pre_change, post_change),
                                 p_order,
                                 q_order,
                                 p_para=0.95,
                                 q_para,
                                 sd, sim_sum=10)

#
curves_0.5 <- curves_num_output(n,
                                real_changes,
                                segment_level = c(pre_change, post_change),
                                p_order,
                                q_order,
                                p_para=0.5,
                                q_para,
                                sd, sim_sum=10)

#
curves_0.25 <- curves_num_output(n,
                                 real_changes,
                                 segment_level = c(pre_change, post_change),
                                 p_order,
                                 q_order,
                                 p_para=0.25,
                                 q_para,
                                 sd, sim_sum=10)

#
save(curves_0.95,file='curves_0.95.Rdata')
save(curves_0.5,file='curves_0.5.Rdata')
save(curves_0.25,file='curves_0.25.Rdata')




############################
load('curves_0.95.Rdata')
load('curves_0.5.Rdata')
load('curves_0.25.Rdata')

#
y1 <- curves_0.95
y2 <- curves_0.5
y3 <- curves_0.25
y4 <- seq(1, 1e4 - 3)

#
time <- seq(4, 1e4)

#
df <- rbind(
  data.frame(time = time,
             curves = y1,
             group = "0.95"),
  data.frame(time = time,
             curves = y2,
             group = "0.5"),
  data.frame(time = time,
             curves = y3,
             group = "0.25"),
  data.frame(time = time,
             curves = y4,
             group = "Brute Force")
)

p <- ggplot(df,
       aes(x = time,
           y = curves,
           color = group,
           linetype = group)) +
  
  geom_line(linewidth = 1.1) +
  
  scale_color_manual(
    values = c(
      "0.95" = "purple",
      "0.5" = "red",
      "0.25" = "blue",
      "Brute Force" = "grey50"
    )
  ) +
  
  scale_linetype_manual(
    values = c(
      "0.95" = "solid",
      "0.5" = "solid",
      "0.25" = "solid",
      "Brute Force" = "solid"
    )
  ) +
  
  scale_x_log10(name = "t") +
  scale_y_log10(name = "curves") +
  
  theme_bw(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = 'none'
  )

#
ggsave('curves_num.pdf',plot=p, scale=1,width = 10,height=5)






library(ggplot2)

# Data
y1 <- curves_0.95
y2 <- curves_0.5
y3 <- curves_0.25
y4 <- seq(1, 1e4 - 3)          # Brute Force

time <- seq(4, 1e4)

# O(log T) reference line
y5 <- 2*log(time)

# Data frame
df <- rbind(
  data.frame(time = time,
             curves = y1,
             group = "0.95"),
  data.frame(time = time,
             curves = y2,
             group = "0.5"),
  data.frame(time = time,
             curves = y3,
             group = "0.25"),
  data.frame(time = time,
             curves = y4,
             group = "Brute Force"),
  data.frame(time = time,
             curves = y5,
             group = "O(log T)")
)

# Plot
p <- ggplot(
  df,
  aes(
    x = time,
    y = curves,
    color = group,
    linetype = group
  )
) +
  geom_line(linewidth = 1.1) +
  
  scale_color_manual(
    values = c(
      "0.95" = "purple",
      "0.5" = "red",
      "0.25" = "blue",
      "Brute Force" = "grey50",
      "O(log T)" = "black"
    )
  ) +
  
  scale_linetype_manual(
    values = c(
      "0.95" = "solid",
      "0.5" = "solid",
      "0.25" = "solid",
      "Brute Force" = "solid",
      "O(log T)" = "dashed"
    )
  ) +
  
  scale_x_log10(name = "t") +
  scale_y_log10(name = "curves") +
  
  theme_bw(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = 'none'
  )


#
ggsave('curves_num.pdf',plot=p, scale=1,width = 5,height=5)







# #
# data1 <- data_with_noise_paper_ar(n=1e2,real_changes=50,segment_level=c(0,5),
#                                   p_order,q_order,p_para=0.95,q_para,sd)
# #
# ar_buffer <- Focus_arp(data.point=data1$data.none+0, rho=c(0.95,0.0), lambda=Inf, pre_change_mean = NULL, prune=TRUE)
# ar_buffer_100 <- Focus_arp(data.point=data1$data.none+100, rho=c(0.95,0.0), lambda=Inf, pre_change_mean = NULL, prune=TRUE)
# 
# #
# max(abs(ar_buffer$triples_num_list - ar_buffer_100$triples_num_list))
# 
# #
# max(abs(ar_buffer$stat_history - ar_buffer_100$stat_history))










##############################
source('FoCuS AR(p) and IID sim functions.R')
source('update arfocus R code 2.0 (use y_pre for known).R')
library(ggplot2)
#
curves_num_output <- function(n,
                              real_changes,
                              segment_level = c(pre_change, post_change),
                              p_order,
                              q_order,
                              p_para,
                              q_para,
                              sd, sim_sum){
  set.seed(1)
  #
  triple_num_unknown <- NULL
  #
  for(i in 1:sim_sum){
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
    
    # unknonw #
    res_arp_unknown <- Focus_arp(
      data.point = data1$data.none,
      rho = c(p_para, 0.0),
      lambda = Inf,
      pre_change_mean = NULL,
      prune = TRUE
    )
    
    #
    triple_num_unknown <- rbind(triple_num_unknown, res_arp_unknown$triples_num_list)
    
    #
    print(i)
  }
  
  #
  colMeans(triple_num_unknown)
}


  
##################
### Main function - simplified & memory-efficient ###
Focus_arp <- function(data.point, rho, lambda, pre_change_mean = NULL, prune=TRUE){
  stat_history <- numeric(0)
  stop_sta <- NULL
  p <- length(rho)
  known_prechange <- !is.null(pre_change_mean)
  if (known_prechange) data.point <- data.point - pre_change_mean
  
  #
  data_old <- data.point
  data.point <- data.point[(p+1):length(data_old)]
  
  #
  n <- length(data.point)
  buf_max <- max(2 * p, p + 1)
  
  # Initialize containers for right and left, positive and negative
  init_state_pos <- list(
    triples = list(),
    buf = data.point[1],
    buf_start = 1,
    buf_sum_offset = 0,
    S_n_1 = 0,
    sum_square = NULL,
    y_start = NULL
  )
  init_state_neg <- list(
    triples = list(),
    buf = -data.point[1],
    buf_start = 1,
    buf_sum_offset = 0,
    S_n_1 = 0,
    sum_square = NULL,
    y_start = NULL
  )
  state_right_pos <- init_state_pos
  state_left_pos  <- init_state_pos
  state_right_neg <- init_state_neg
  state_left_neg  <- init_state_neg
  
  # record initial prewhiten data y1 y2 #
  y_pre <- c( data_old[p+1]-rho%*%data_old[p:1] )
  
  #  
  i <- 2
  no_detect <- TRUE
  
  #
  triples_num_list <- NULL
  
  #
  while (no_detect && i <= n) {
    
    #
    y_pre <- c(y_pre, data_old[p+i]-rho%*%data_old[(p+i-1):(i)])
    
    # Positive data updates
    #if (i==4){debugonce(focus_arp_two_sides_update)}
    res_pos <- focus_arp_two_sides_update(
      data.point, i, state_right_pos, state_left_pos, buf_max, p, rho, n, known_prechange, y_pre, prune
    )
    state_right_pos <- res_pos$state_right
    state_left_pos  <- res_pos$state_left
    
    # Negative data updates
    #if (i==10){debugonce(focus_arp_two_sides_update)}
    res_neg <- focus_arp_two_sides_update(
      -data.point, i, state_right_neg, state_left_neg, buf_max, p, rho, n, known_prechange, -y_pre, prune
    )
    state_right_neg <- res_neg$state_right
    state_left_neg  <- res_neg$state_left
    
    # # print the max_vals for debugging to output
    # cat("i=", i, ": ",
    #     "right_pos=", state_right_pos$max_val, ", ",
    #     "left_pos=",  state_left_pos$max_val,  ", ",
    #     "right_neg=", state_right_neg$max_val, ", ",
    #     "left_neg=",  state_left_neg$max_val,  "\n")
    
    # # print the number of triples for debugging to output
    # cat("  #triples: ",
    #     "right_pos=", length(state_right_pos$triples), ", ",
    #     "left_pos=",  length(state_left_pos$triples),  ", ",
    #     "right_neg=", length(state_right_neg$triples), ", ",
    #     "left_neg=",  length(state_left_neg$triples),  "\n")
    
    
    
    # Take max statistic among all four
    max_vals <- c(
      state_right_pos$max_val, state_left_pos$max_val,
      state_right_neg$max_val, state_left_neg$max_val
    )
    max_val <- max(max_vals, na.rm = TRUE)
    # Pick the corresponding changepoint
    cpt_candidates <- c(
      state_right_pos$cpt, state_left_pos$cpt,
      state_right_neg$cpt, state_left_neg$cpt
    )
    cpt <- cpt_candidates[which.max(max_vals)]
    
    #
    stat_history <- c(stat_history, max_val)
    stop_sta <- rbind(stop_sta, c(i, cpt, max_val))
    
    #
    if (max_val >= lambda) {
      no_detect <- FALSE
      stop_point <- i
    } else {
      i <- i + 1
      stop_point <- i
    }
    
    # triple num recorded #
    triples_num_list <- c(triples_num_list, length(state_right_pos$triples)+length(state_right_pos$triples_out))
  }
  
  #
  colnames(stop_sta) <- c("stoppoint", "changepoint", "statistics")
  
  # coef matrix #
  coef_m <- NULL
  triples_inre <- state_right_pos$triples
  triples_outre <- state_right_pos$triples_out
  
  # #
  # for (i in 1:length(triples_inre)){
  #   coef_vec <- c(triples_inre[[i]]$A, triples_inre[[i]]$B, triples_inre[[i]]$C, triples_inre[[i]]$D, triples_inre[[i]]$E, triples_inre[[i]]$f)*2
  #   coef_m <- rbind(coef_m, coef_vec)
  # }
  # 
  # #
  # for (i in 1:length(triples_outre)){
  #   coef_vec_out <- c(triples_outre[[i]]$A, triples_outre[[i]]$B, triples_outre[[i]]$C, triples_outre[[i]]$D, triples_outre[[i]]$E, triples_outre[[i]]$f)*2
  #   coef_m <- rbind(coef_m, coef_vec_out)
  # }
  # rownames(coef_m) <- NULL
  
  if (no_detect) cpt <- -1
  list(cpt = cpt, stop_point = stop_point, stat_history = stat_history, stop_sta=stop_sta, triples_in=state_right_pos$triples, triples_out=state_right_pos$triples_out, 
       triples_num_list=triples_num_list, coef_m=coef_m)
}




















