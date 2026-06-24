############# main function #######################
############# main function #######################
############# main function #######################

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
  list(cpt = cpt, stop_point = stop_point, stat_history = stat_history, stop_sta=stop_sta, triples_in=state_right_pos$triples, triples_out=state_right_pos$triples_out, coef_m=coef_m)
}





###############################################
focus_arp_two_sides_update <- function(data.point, i, state_right, state_left, buf_max, p, rho, n, known_prechange, y_pre, prune) {
  state_right <- focus_arp_one_iter(
    data.point, i,
    state_right$triples, state_right$buf, state_right$buf_start, state_right$buf_sum_offset,
    state_right$S_n_1, state_right$sum_square, state_right$y_start,
    buf_max, p, rho, n, known_prechange, side = "right", y_pre, prune
  )
  state_left <- focus_arp_one_iter(
    data.point, i,
    state_left$triples, state_left$buf, state_left$buf_start, state_left$buf_sum_offset,
    state_left$S_n_1, state_left$sum_square, state_left$y_start,
    buf_max, p, rho, n, known_prechange, side = "left", y_pre, prune
  )
  list(state_right = state_right, state_left = state_left)
}



############ new focus arp one iteration #############
focus_arp_one_iter <- function(data.point, i, triples, buf, buf_start, buf_sum_offset, S_n_1, sum_square, y_start, buf_max, p, rho, n, known_prechange, side, y_pre, prune){
  # append new observation to rolling buffer (drop oldest if full)
  x_new <- data.point[i]
  if (length(buf) < buf_max) {
    buf <- c(buf, x_new)
  } else {
    buf_sum_offset <- buf_sum_offset + buf[1]
    buf <- c(buf[-1], x_new)
    buf_start <- buf_start + 1
  }
  
  # if current n <= p+1
  y_current <- buf[1]
  if ( (i>=2) && (i<=(p+1)) ) {
    #
    if (p >= 2) {
      for (j in 2:i) {
        # lag vector in descending order (x_{j-1}, ..., x_1), padded with zeros to length p
        lag_vec <- c(rev(buf[1:(j-1)]), rep(0, (p-j+1)))
        y_current <- c(y_current, buf[j] - rho %*% lag_vec)
      }
    }
    #
    if(!known_prechange) {triples_out <- exact_form_out_start(rho=rho, y_current=y_current, y_pre=y_pre)} else {triples_out <- exact_form_out_start_pre0(rho=rho, y_current=y_current, y_pre=y_pre)}
    # max function
    if(!known_prechange) {max_info_out <- max_val_compute_arp_out_start(triples_out, i, rho, y_current, y_pre=y_pre)} else {max_info_out <- max_val_compute_pre0(triples_out)}
    max_val <- max_info_out$opt_max_val
    cpt <- max_info_out$cpt
  }
  
  # if current n >= p+2
  enter_recursion <- (i >= (p + 2))
  
  # initial entry when i == p+2: prepare y_start and initial triple
  if ((i == (p + 2)) && (i <= n)) {
    if (!known_prechange) {
      # build y_start = (y1, ..., yp)
      # at this stage buf_start == 1 so buf[1:(p+1)] == data.point[1:(p+1)]
      y_start <- buf[1]
      if (p >= 2) {
        for (j in 2:p) {
          # lag vector in descending order (x_{j-1}, ..., x_1), padded with zeros to length p
          lag_vec <- c(rev(buf[1:(j-1)]), rep(0, (p-j+1)))
          y_start <- c(y_start, buf[j] - rho %*% lag_vec)
        }
      }
      # initial sum of squares: y1^2 + ... + y_{p+1}^2
      y_tau_p2 <- c(y_start, buf[p+1] - rho %*% buf[p:1], buf[p+2] - rho %*% buf[(p+1):2])
      sum_square <- as.numeric(y_tau_p2 %*% y_tau_p2)
    }
    
    # S_tau for tau = 1 (vector of length 2*p+1 expected)
    tau_1 <- 1
    S_tau <- c(rep(0, p))
    for (k in 0:p) S_tau <- c(S_tau, sum(data.point[1:(1+k)]))
    
    triple_1 <- create_triple(tau_1, S_tau)
    if (!known_prechange) triple_1 <- coef_introduce(triple_1, y_start, rho, sum_square, y_pre[1:(p+1)]) else triple_1 <- coef_introduce_pre0(triple_1, rho, y_pre[1:(p+1)])
    
    triples <- list(triple_1)
    S_n_1 <- sum(data.point[1:(p+1)])
    enter_recursion <- TRUE
  }
  
  ### enter recursion processing ###
  if (enter_recursion && i <= n) {
    # y_next = x_i - rho %*% (x_{i-1}, ..., x_{i-p})
    len_buf <- length(buf)
    len_prev <- max(0, len_buf - 1)  # number of observations before x_i in buf
    needed <- p
    if (len_prev >= needed) {
      lag_vec <- rev(buf[(len_prev - needed + 1):len_prev])
    } else if (len_prev > 0) {
      lag_vec <- c(rev(buf[1:len_prev]), rep(0, needed - len_prev))
    } else {
      lag_vec <- rep(0, needed)
    }
    y_next_n <- as.numeric(data.point[i] - rho %*% lag_vec)
    
    if (!known_prechange) {
      #if (i==(p+2)){sum_square <- sum_square} else {sum_square <- sum_square + y_next_n^2}
      if (i==(p+2)){
        in_re <- Q_n_mu_arp_unified(triples, buf, buf_start, buf_sum_offset, data.point[i], i, S_n_1, rho, known_prechange, side, sum_square, y_start, y_pre=y_pre, prune=prune)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_pre[p+2], known_prechange)
      } else {
        in_re <- Q_n_mu_arp_unified(triples, buf, buf_start, buf_sum_offset, data.point[i], i, S_n_1, rho, known_prechange, side, sum_square, y_start, y_pre=y_pre, prune=prune)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_next_n, known_prechange)
      }
      # give triples out and prepare last triple in recursion
      q_new_pre <- in_re$q_new
      triples_out <- in_re$triples_out
    } else {
      if (i==(p+2)){
        in_re <- Q_n_mu_arp_unified(triples, buf, buf_start, buf_sum_offset, data.point[i], i, S_n_1, rho, known_prechange, side, prune=prune, y_pre=y_pre)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_pre[p+2], known_prechange)
      } else {
        in_re <- Q_n_mu_arp_unified(triples, buf, buf_start, buf_sum_offset, data.point[i], i, S_n_1, rho, known_prechange, side, prune=prune, y_pre=y_pre)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_next_n, known_prechange)
      }
      # give triples out
      triples_out <- in_re$triples_out
    }
  }
  
  # evaluate statistic (max over triples)
  if (length(triples) > 0) {
    if (!known_prechange) {
      max_info <- max_val_compute_arp(triples, i, rho, sum_square, y_start, y_pre)
      max_info_out <- max_val_compute_arp_out(triples_out, i, rho, sum_square, y_start, q_new_pre=q_new_pre, y_pre)
      #
      if (max_info$opt_max_val>max_info_out$opt_max_val) {max_val <- max_info$opt_max_val; cpt <- max_info$cpt} else {max_val <- max_info_out$opt_max_val; cpt <- max_info_out$cpt}
    } else {
      max_info <- max_val_compute_pre0(triples)
      max_info_out <- max_val_compute_pre0(triples_out)
      #
      if (max_info$opt_max_val>max_info_out$opt_max_val) {max_val <- max_info$opt_max_val; cpt <- max_info$cpt} else {max_val <- max_info_out$opt_max_val; cpt <- max_info_out$cpt}
    }
  } else {
    max_val <- max_info_out$opt_max_val
    cpt <- max_info_out$cpt
  }
  
  # return(max_val, cpt, buf, buf_start, buf_sum_offset, triples, S_n_1, sum_square, y_start)
  
  return(
    list(
      current_time = i,
      max_val = max_val,
      cpt = cpt,
      triples = triples,
      triples_out = triples_out,
      buf = buf,
      buf_start = buf_start,
      buf_sum_offset = buf_sum_offset,
      S_n_1 = S_n_1,
      sum_square = sum_square,
      y_start = y_start)
  )
  
}






############################# prune and curve introduce function #####################
############################# prune and curve introduce function #####################
############################# prune and curve introduce function #####################

########## Unified Q_n_mu function (buffer-aware) ###########
Q_n_mu_arp_unified <- function(triples, buf, buf_start, buf_sum_offset, xn, current_n, S_n_1, rho, known_prechange, side, sum_square = NULL, y_start = NULL, y_pre=NULL, prune=TRUE){
  p <- length(rho)
  
  # construct backshift from rolling buffer (last up to 2*p-1 previous observations)
  len_buf <- length(buf)
  if (len_buf <= (2*p - 1)){
    backshift <- c(rep(0, 2*p - len_buf), buf[1:(len_buf-1)])
  } else {
    backshift <- buf[(len_buf+1-2*p):(len_buf-1)]
  }
  
  S_n <- S_n_1 + xn
  
  # prepare S_new vector (length p+1): (S_{n-p}, ..., S_n)
  S_n_minus <- NULL
  for (i in 1:(2*p-1)){
    S_n_minus <- c(S_n_minus, xn + sum(backshift[i:(2*p-1)]))
  }
  S_n_minus <- c(S_n_minus, xn)
  S_n_back <- rep(S_n, p) - S_n_minus
  S_new <- c(S_n_back, S_n)
  
  
  #
  current_n <- length(y_pre)
  
  # update l for newest triple and prune if necessary
  if (length(triples) > 0) {
    i <- length(triples)
    triples[[i]]$l <- intersec_point(triples[[i]], S_new, rho, current_n, y_pre)
    
    if (side == "right") l_0 <- -Inf else l_0 <- Inf
    
    ind <- 0
    while (ind == 0 && i >= 1) {
      l_i <- triples[[i]]$l
      l_i_1 <- if (i-1 == 0) l_0 else triples[[i-1]]$l
      
      cond <- if (side == "right") l_i <= l_i_1 else l_i >= l_i_1
      
      if (cond) {
        i <- i - 1
        if (i > 0) triples[[i]]$l <- intersec_point(triples[[i]], S_new, rho, current_n, y_pre)
      } else {
        ind <- 1
      }
    }
  } else {
    i <- 0
  }
  
  # keep only first i triples
  if (prune){
    if (i < length(triples)) {
      new_triples <- if (i == 0) list() else triples[1:i]
    } else {
      new_triples <- triples
    }
  } else {
    new_triples <- triples
  }
  
  # compute S_tau_new for the new intro curve (length 2*p+1 expected)
  S_tau_new <- NULL
  for (j in (2*p):0){
    k <- current_n - j
    if (k > 0){
      # k will be >= buf_start-1 (we only need recent sums)
      if (k <= (buf_start - 1)) {
        s_k <- buf_sum_offset
      } else {
        idx_in_buf <- k - buf_start + 1
        s_k <- buf_sum_offset + sum(buf[1:idx_in_buf])
      }
      S_tau_new <- c(S_tau_new, s_k)
    } else {
      S_tau_new <- c(S_tau_new, 0)
    }
  }
  
  # compute intersection for new curve (S_new padded to 2p+1 as original expects)
  new_l <- intersec_point_newcurve(S_new = c(rep(0, p), S_new), rho = rho, current_n = current_n)
  
  q_new <- create_triple(current_n - p, S_tau_new, new_l)
  if (!known_prechange){
    new_triples_out <- coef_introduce_outre(q_new, y_start, rho, sum_square, y_pre)
    q_new <- coef_introduce(q_new, y_start, rho, sum_square, y_pre)
  } else {
    # add pre known case here
    new_triples_out <- coef_introduce_outre_pre0(q_new, rho, y_pre=y_pre)
    q_new <- coef_introduce_pre0(q_new, rho, y_pre=y_pre)
  }
  #
  new_triples <- append(new_triples, list(q_new))
  
  #
  list(triples = new_triples, S_n = S_n, triples_out=new_triples_out, q_new=q_new)
}


# ########## Unified Q_n_mu function (buffer-aware) ###########
# Q_n_mu_arp_unified <- function(triples, buf, buf_start, buf_sum_offset, xn, current_n, S_n_1, rho, known_prechange, side, sum_square = NULL, y_start = NULL, y_pre=NULL, prune=TRUE){
#   p <- length(rho)
#   
#   # construct backshift from rolling buffer (last up to 2*p-1 previous observations)
#   len_buf <- length(buf)
#   if (len_buf <= (2*p - 1)){
#     backshift <- c(rep(0, 2*p - len_buf), buf[1:(len_buf-1)])
#   } else {
#     backshift <- buf[(len_buf+1-2*p):(len_buf-1)]
#   }
#   
#   S_n <- S_n_1 + xn
#   
#   # prepare S_new vector (length p+1): (S_{n-p}, ..., S_n)
#   S_n_minus <- NULL
#   for (i in 1:(2*p-1)){
#     S_n_minus <- c(S_n_minus, xn + sum(backshift[i:(2*p-1)]))
#   }
#   S_n_minus <- c(S_n_minus, xn)
#   S_n_back <- rep(S_n, p) - S_n_minus
#   S_new <- c(S_n_back, S_n)
#   
#   # update l for newest triple and prune if necessary
#   if (length(triples) > 0) {
#     i <- length(triples)
#     triples[[i]]$l <- intersec_point(triples[[i]], S_new, rho, current_n)
#     
#     if (side == "right") l_0 <- -Inf else l_0 <- Inf
#     
#     ind <- 0
#     while (ind == 0 && i >= 1) {
#       l_i <- triples[[i]]$l
#       l_i_1 <- if (i-1 == 0) l_0 else triples[[i-1]]$l
#       
#       cond <- if (side == "right") l_i <= l_i_1 else l_i >= l_i_1
#       
#       if (cond) {
#         i <- i - 1
#         if (i > 0) triples[[i]]$l <- intersec_point(triples[[i]], S_new, rho, current_n)
#       } else {
#         ind <- 1
#       }
#     }
#   } else {
#     i <- 0
#   }
#   
#   # keep only first i triples
#   if (prune){
#     if (i < length(triples)) {
#       new_triples <- if (i == 0) list() else triples[1:i]
#     } else {
#       new_triples <- triples
#     }
#   } else {
#     new_triples <- triples
#   }
#   
#   # compute S_tau_new for the new intro curve (length 2*p+1 expected)
#   S_tau_new <- NULL
#   for (j in (2*p):0){
#     k <- current_n - j
#     if (k > 0){
#       # k will be >= buf_start-1 (we only need recent sums)
#       if (k <= (buf_start - 1)) {
#         s_k <- buf_sum_offset
#       } else {
#         idx_in_buf <- k - buf_start + 1
#         s_k <- buf_sum_offset + sum(buf[1:idx_in_buf])
#       }
#       S_tau_new <- c(S_tau_new, s_k)
#     } else {
#       S_tau_new <- c(S_tau_new, 0)
#     }
#   }
#   
#   # compute intersection for new curve (S_new padded to 2p+1 as original expects)
#   new_l <- intersec_point_newcurve(S_new = c(rep(0, p), S_new), rho = rho, current_n = current_n)
#   
#   q_new <- create_triple(current_n - p, S_tau_new, new_l)
#   if (!known_prechange){
#     new_triples_out <- coef_introduce_outre(q_new, y_start, rho, sum_square, y_pre)
#     q_new <- coef_introduce(q_new, y_start, rho, sum_square, y_pre)
#   } else {
#     # add pre known case here
#     new_triples_out <- coef_introduce_outre_pre0(q_new, rho)
#     q_new <- coef_introduce_pre0(q_new, rho)
#   }
#   #
#   new_triples <- append(new_triples, list(q_new))
#   
#   #
#   list(triples = new_triples, S_n = S_n, triples_out=new_triples_out, q_new=q_new)
# }



### Intersection helpers ###
intersec_point_newcurve <- function(S_new, rho, current_n){
  p <- length(rho)
  x_new <- S_new[2:(2*p+1)] - S_new[1:(2*p)]
  rho_star <- c(1)
  if (p >= 2) for (i in 1:(p-1)) rho_star <- c(rho_star, 1 - sum(rho[1:i]))
  x_new_vec <- x_new[(p+1):(2*p)]
  
  m <- NULL
  for (i in 0:(p-1)) m <- rbind(m, x_new[(p+i):(1+i)])
  denom <- as.numeric(rho_star %*% rho_star)
  mu_inter <- 0
  if (denom != 0) mu_inter <- as.numeric(2 * (rho_star %*% (x_new_vec - m %*% rho)) / denom)
  mu_inter
}





#############
intersec_point <- function(input_triple, S_new, rho, current_n, y_pre){
  p <- length(rho)
  # x_tau <- input_triple$S_tau[2:(2*p+1)] - input_triple$S_tau[1:(2*p)]
  # S_tau_p <- input_triple$S_tau[(2*p+1)]
  # S_tau_vec <- input_triple$S_tau[(2*p):(p+1)]
  tau <- input_triple$tau
  
  # x_new <- S_new[2:(2*p+1)] - S_new[1:(2*p)]
  # S_n <- S_new[(2*p+1)]
  # S_new_vec <- S_new[(2*p):(p+1)]
  # 
  rho_star <- c(1)
  if (p >= 2) for (i in 1:(p-1)) rho_star <- c(rho_star, 1 - sum(rho[1:i]))
  
  # x_tau_vec <- x_tau[(p+1):(2*p)]
  # x_new_vec <- x_new[(p+1):(2*p)]
  # 
  # m <- NULL
  # for (i in 0:(p-1)){
  #   m <- rbind(m, x_tau[(p+i):(1+i)] - x_new[(p+i):(1+i)])
  # }
  # 
  # numer <- as.numeric(2 * ( rho_star %*% (x_tau_vec - x_new_vec - m %*% rho) +
  #                             (1 - sum(rho)) * (S_n - S_tau_p - rho %*% (S_new_vec - S_tau_vec)) ))
  # denom <- (1 - sum(rho))^2 * (current_n - p - tau)
  # 
  
  #
  tau_new <- current_n - p
  
  #
  M_tau_plus_p <- sum(y_pre[1:(tau+p)])
  M_new_tau_plus_p <- sum(y_pre[1:(tau_new+p)])
  
  #
  rho_star <- c(rho_star, 1-sum(rho))
  
  #
  m <- NULL
  for (i in 1:p){
    m <- c(m, y_pre[tau+i]-y_pre[tau_new+i])
  }
  m <- c(m, M_new_tau_plus_p-M_tau_plus_p)
  
  #
  numer <- as.numeric(2 * rho_star %*% m )
  
  #
  denom <- (1 - sum(rho))^2 * (tau_new - tau)
  
  #
  mu_inter <- 0
  if (denom != 0) mu_inter <- max(0, numer / denom)
  mu_inter
}






# ### Intersection helpers ###
# intersec_point_newcurve <- function(S_new, rho, current_n){
#   p <- length(rho)
#   x_new <- S_new[2:(2*p+1)] - S_new[1:(2*p)]
#   rho_star <- c(1)
#   if (p >= 2) for (i in 1:(p-1)) rho_star <- c(rho_star, 1 - sum(rho[1:i]))
#   x_new_vec <- x_new[(p+1):(2*p)]
#   
#   m <- NULL
#   for (i in 0:(p-1)) m <- rbind(m, x_new[(p+i):(1+i)])
#   denom <- as.numeric(rho_star %*% rho_star)
#   mu_inter <- 0
#   if (denom != 0) mu_inter <- as.numeric(2 * (rho_star %*% (x_new_vec - m %*% rho)) / denom)
#   mu_inter
# }
# 
# 
# 
# 
# 
# #############
# intersec_point <- function(input_triple, S_new, rho, current_n){
#   p <- length(rho)
#   x_tau <- input_triple$S_tau[2:(2*p+1)] - input_triple$S_tau[1:(2*p)]
#   S_tau_p <- input_triple$S_tau[(2*p+1)]
#   S_tau_vec <- input_triple$S_tau[(2*p):(p+1)]
#   tau <- input_triple$tau
#   
#   x_new <- S_new[2:(2*p+1)] - S_new[1:(2*p)]
#   S_n <- S_new[(2*p+1)]
#   S_new_vec <- S_new[(2*p):(p+1)]
#   
#   rho_star <- c(1)
#   if (p >= 2) for (i in 1:(p-1)) rho_star <- c(rho_star, 1 - sum(rho[1:i]))
#   
#   x_tau_vec <- x_tau[(p+1):(2*p)]
#   x_new_vec <- x_new[(p+1):(2*p)]
#   
#   m <- NULL
#   for (i in 0:(p-1)){
#     m <- rbind(m, x_tau[(p+i):(1+i)] - x_new[(p+i):(1+i)])
#   }
#   
#   numer <- as.numeric(2 * ( rho_star %*% (x_tau_vec - x_new_vec - m %*% rho) +
#                               (1 - sum(rho)) * (S_n - S_tau_p - rho %*% (S_new_vec - S_tau_vec)) ))
#   denom <- (1 - sum(rho))^2 * (current_n - p - tau)
#   mu_inter <- 0
#   if (denom != 0) mu_inter <- max(0, numer / denom)
#   mu_inter
# }










################### coef introduce function (unknown) ###########################
################### coef introduce function (unknown) ###########################
################### coef introduce function (unknown) ###########################


exact_form_out_start <- function(rho, y_current, y_pre){
  # store the tuples for tau out
  new_triples_out <- list()
  # order p
  p <- length(rho)
  current_n <- length(y_current)
  
  # # prepare u_all and v_all
  # vec_all <- c(1)
  # if (p >= 2) for (i in 1:(p-1)) vec_all <- c(vec_all, 1 - sum(rho[1:i]))
  
  # prepare u and v
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  v <- numeric(0)
  for (i in 1:p) v <- c(v, sum(rho[i:p]))
  
  
  # create coefficients for each out tau
  for (tau_out in 1:(current_n-1)){
    
    
    # prepare u_new and v_new
    u_new <- u[1:(current_n-tau_out)]
    v_new <- v[1:(current_n-tau_out)]
    
    
    
    # # give u1, u2, v
    # u1 <- vec_all[1:tau_out]
    # v <- vec_all[1:(current_n-tau_out)]
    # u2 <- c(sum(rho[1:tau_out]))
    # if ( (current_n-tau_out)>1 ) for (i in 2:(current_n-tau_out)) u2 <- c(u2, sum(rho[i:(i+tau_out-1)]))
    
    # give y_start and y_tau
    #y_start <- y_current[1:tau_out]
    #y_tau <- y_current[(tau_out+1):current_n]
    y_tau <- y_pre[(tau_out+1):current_n]
    # sum_square <- y_current %*% y_current
    # M_tau <- sum(y_current[1:tau_out])
    
    sum_square <- y_pre %*% y_pre
    M_tau <- sum(y_pre[1:(tau_out)])
    
    #
    A <- -0.5 * as.numeric( tau_out * (1 - sum(rho))^2 + v_new %*% v_new )
    B <- -0.5 * as.numeric( u_new %*% u_new )
    C <- as.numeric( u_new %*% v_new )
    D <- -0.5 * as.numeric(  -2*(1-sum(rho))*M_tau + 2 * (y_tau %*% v_new)  )
    E <- -0.5 * as.numeric(-2 * (y_tau %*% u_new))
    f <- -0.5 * as.numeric(sum_square)
    
    #
    q_new_out <- create_triple(tau=tau_out, S_tau = NULL, l = NULL, A = A, B = B, C = C,
                               D = D, E = E, f = f)
    
    #
    new_triples_out <- append(new_triples_out, list(q_new_out))
    
  }
  
  #
  new_triples_out
}





###########
coef_introduce_outre <- function(q_new, y_start, rho, sum_square, y_pre){
  p <- length(rho)
  tau <- q_new$tau
  S_tau <- q_new$S_tau
  
  # x_tau = (x_{tau-p+1}, ..., x_{tau+p})
  x_tau <- S_tau[2:(2*p+1)] - S_tau[1:(2*p)]
  
  # y_tau vector (y_{tau+1}, ..., y_{tau+p})
  # y_tau <- numeric(p)
  # for (j in 1:p) y_tau[j] <- as.numeric(x_tau[p+j] - rho %*% x_tau[(p+j-1):j])
  #
  y_tau <- y_pre[(tau+1):(tau+p)]
  
  # store the tuples for tau out
  new_triples_out <- list()
  
  # generate p-1 out recursion curve
  for (tau_out in (tau+1):(tau+p-1)){
    # index of tau out #
    index_out <- tau_out - tau
    # give new y_tau #
    y_tau_new <- y_tau[(index_out+1):p]
    
    # prepare u and v
    u <- c(1)
    if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
    v <- numeric(0)
    for (i in 1:p) v <- c(v, sum(rho[i:p]))
    
    # prepare u_new and v_new
    u_new <- u[1:(p-index_out)]
    v_new <- v[1:(p-index_out)]
    
    # #
    # S_tau_mid <- q_new$S_tau[1:(p+1)]
    # M_tau <- as.numeric(S_tau_mid[length(S_tau_mid)] - rho %*% S_tau_mid[(length(S_tau_mid)-1):(length(S_tau_mid)-p)]) + sum(y_tau[1:index_out])
    
    #
    M_tau <- sum(y_pre[1:(tau_out)])
    sum_square <- y_pre %*% y_pre
    
    #
    A <- -0.5 * as.numeric( tau_out * (1 - sum(rho))^2 + v_new %*% v_new )
    B <- -0.5 * as.numeric(u_new %*% u_new)
    C <- as.numeric(u_new %*% v_new)
    D <- -0.5 * as.numeric(-2 * (1 - sum(rho)) * M_tau + 2 * (v_new %*% y_tau_new))
    E <- -0.5 * as.numeric(-2 * (y_tau_new %*% u_new))
    f <- -0.5 * as.numeric(sum_square)
    
    #
    q_new_out <- create_triple(tau=tau_out, S_tau = NULL, l = NULL, A = A, B = B, C = C,
                               D = D, E = E, f = f)
    
    #
    new_triples_out <- append(new_triples_out, list(q_new_out))
  }
  
  #
  new_triples_out
}




#######
coef_introduce <- function(q_new, y_start, rho, sum_square, y_pre){
  p <- length(rho)
  tau <- q_new$tau
  S_tau <- q_new$S_tau
  
  # x_tau = (x_{tau-p+1}, ..., x_{tau+p})
  x_tau <- S_tau[2:(2*p+1)] - S_tau[1:(2*p)]
  
  # y_tau vector (y_{tau+1}, ..., y_{tau+p})
  y_tau <- numeric(p)
  for (j in 1:p) y_tau[j] <- as.numeric(x_tau[p+j] - rho %*% x_tau[(p+j-1):j])
  
  # prepare u and v
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  v <- numeric(0)
  for (i in 1:p) v <- c(v, sum(rho[i:p]))
  
  #
  S_tau_mid <- q_new$S_tau[1:(p+1)]
  M_tau <- as.numeric(S_tau_mid[length(S_tau_mid)] - rho %*% S_tau_mid[(length(S_tau_mid)-1):(length(S_tau_mid)-p)])
  #M_p <- sum(y_start)
  
  #
  M_tau <- sum(y_pre[1:tau])
  sum_square <- y_pre %*% y_pre
  
  #
  y_tau <- y_pre[(tau+1):(tau+p)]
  
  #
  A <- -0.5 * as.numeric( tau * (1 - sum(rho))^2 + v %*% v)
  B <- -0.5 * as.numeric(u %*% u)
  C <- as.numeric(u %*% v)
  D <- -0.5 * as.numeric( -2 * (1 - sum(rho)) * M_tau + 2 * (v %*% y_tau) )
  E <- -0.5 * as.numeric(-2 * (y_tau %*% u))
  f <- -0.5 * as.numeric(sum_square)
  
  #
  q_new$A <- A; q_new$B <- B; q_new$C <- C; q_new$D <- D; q_new$E <- E; q_new$f <- f
  q_new
}



#################### maximization function (unknown pre) ##########################
#################### maximization function (unknown pre) ##########################
#################### maximization function (unknown pre) ##########################

max_val_compute_arp_out_start <- function(triples, current_n, rho, y_current, y_pre){
  # give order p
  p <- length(rho)
  
  #
  u_whole <- c(1)
  if (p >= 2) for (i in 1:p) u_whole <- c(u_whole, 1 - sum(rho[1:i]))
  u <- u_whole[1:current_n]
  
  #
  a_no <- -0.5 * as.numeric(  current_n * (1-sum(rho))^2  )
  
  #b_no <- as.numeric(  sum(y_current * (1-sum(rho)))  )
  
  b_no <- as.numeric(  sum(y_pre * (1-sum(rho)))  )
  
  #c_no <- -0.5 * as.numeric(y_current%*%y_current)
  
  c_no <- -0.5 * as.numeric(y_pre%*%y_pre)
  
  #
  opt_no <- - (b_no / (2 * a_no))
  max_val_no <- a_no * opt_no^2 + b_no * opt_no + c_no
  
  # compute for each triple and take maximum of statistic = 2*(change_val - no_change_val)
  max_vals <- numeric(length(triples))
  cpts <- numeric(length(triples))
  for (k in seq_along(triples)){
    tr <- triples[[k]]
    A <- as.numeric(tr$A); B <- as.numeric(tr$B); C <- as.numeric(tr$C)
    D <- as.numeric(tr$D); E <- as.numeric(tr$E); f <- as.numeric(tr$f)
    
    denom <- (4*A*B - C^2)
    if (denom == 0) {
      max_val_change <- -Inf
    } else {
      H_inv <- (1 / denom) * matrix(c(2*B, -C, -C, 2*A), nrow = 2, byrow = TRUE)
      mu_vec <- - H_inv %*% c(D, E)
      mu_0 <- mu_vec[1]; mu_1 <- mu_vec[2]
      max_val_change <- A*mu_0^2 + B*mu_1^2 + C*mu_0*mu_1 + D*mu_0 + E*mu_1 + f
    }
    
    max_vals[k] <- 2 * (max_val_change - max_val_no)
    cpts[k] <- tr$tau
  }
  
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index])
}




###############
max_val_compute_arp_out <- function(triples, current_n, rho, sum_square, y_start, q_new_pre, y_pre){
  # use last triple's S_tau to compute M_n
  p <- length(rho)
  S_new <- q_new_pre$S_tau
  #M_n <- as.numeric(S_new[2*p+1] - rho %*% S_new[(2*p):(p+1)])
  
  #
  M_n <- sum(y_pre)
  sum_square <- y_pre %*% y_pre
  
  #
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  #M_p <- sum(y_start)
  
  a_no <- -0.5 * as.numeric(  current_n * (1 - sum(rho))^2  )
  
  b_no <- as.numeric(  (1 - sum(rho)) * M_n  )
  
  c_no <- -0.5 * as.numeric(sum_square)
  
  opt_no <- - (b_no / (2 * a_no))
  max_val_no <- a_no * opt_no^2 + b_no * opt_no + c_no
  
  # compute for each triple and take maximum of statistic = 2*(change_val - no_change_val)
  max_vals <- numeric(length(triples))
  cpts <- numeric(length(triples))
  for (k in seq_along(triples)){
    tr <- triples[[k]]
    A <- as.numeric(tr$A); B <- as.numeric(tr$B); C <- as.numeric(tr$C)
    D <- as.numeric(tr$D); E <- as.numeric(tr$E); f <- as.numeric(tr$f)
    
    denom <- (4*A*B - C^2)
    if (denom == 0) {
      max_val_change <- -Inf
    } else {
      H_inv <- (1 / denom) * matrix(c(2*B, -C, -C, 2*A), nrow = 2, byrow = TRUE)
      mu_vec <- - H_inv %*% c(D, E)
      mu_0 <- mu_vec[1]; mu_1 <- mu_vec[2]
      max_val_change <- A*mu_0^2 + B*mu_1^2 + C*mu_0*mu_1 + D*mu_0 + E*mu_1 + f
    }
    
    max_vals[k] <- 2 * (max_val_change - max_val_no)
    cpts[k] <- tr$tau
  }
  
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index], max_vals_list=max_vals)
}




###############
max_val_compute_arp <- function(triples, current_n, rho, sum_square, y_start, y_pre){
  # use last triple's S_tau to compute M_n
  p <- length(rho)
  S_new <- triples[[length(triples)]]$S_tau
  M_n <- as.numeric(S_new[2*p+1] - rho %*% S_new[(2*p):(p+1)])
  
  #
  M_n <- sum(y_pre)
  sum_square <- y_pre %*% y_pre
  
  # #
  # u <- c(1)
  # if (p >= 2) for (i in 1:(p)) u <- c(u, 1 - sum(rho[1:i]))
  # #M_p <- sum(y_start)
  
  #current_n <- length(y_pre)
  
  a_no <- -0.5 * as.numeric(  current_n * (1 - sum(rho))^2  )
  
  b_no <- as.numeric(  (1 - sum(rho)) * M_n  )
  
  c_no <- -0.5 * as.numeric(sum_square)
  
  opt_no <- - (b_no / (2 * a_no))
  max_val_no <- a_no * opt_no^2 + b_no * opt_no + c_no
  
  # compute for each triple and take maximum of statistic = 2*(change_val - no_change_val)
  max_vals <- numeric(length(triples))
  cpts <- numeric(length(triples))
  for (k in seq_along(triples)){
    tr <- triples[[k]]
    A <- as.numeric(tr$A); B <- as.numeric(tr$B); C <- as.numeric(tr$C)
    D <- as.numeric(tr$D); E <- as.numeric(tr$E); f <- as.numeric(tr$f)
    
    denom <- (4*A*B - C^2)
    if (denom == 0) {
      max_val_change <- -Inf
    } else {
      H_inv <- (1 / denom) * matrix(c(2*B, -C, -C, 2*A), nrow = 2, byrow = TRUE)
      mu_vec <- - H_inv %*% c(D, E)
      mu_0 <- mu_vec[1]; mu_1 <- mu_vec[2]
      max_val_change <- A*mu_0^2 + B*mu_1^2 + C*mu_0*mu_1 + D*mu_0 + E*mu_1 + f
    }
    
    max_vals[k] <- 2 * (max_val_change - max_val_no)
    cpts[k] <- tr$tau
  }
  
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index])
}








################### coef introduce function (known pre) ###########################
################### coef introduce function (known pre) ###########################
################### coef introduce function (known pre) ###########################

#
exact_form_out_start_pre0 <- function(rho, y_current, y_pre){
  #
  y_current <- y_pre
  
  # store the tuples for tau out
  new_triples_out <- list()
  # order p
  p <- length(rho)
  current_n <- length(y_current)
  
  # prepare u_all and v_all
  vec_all <- c(1)
  if (p >= 2) for (i in 1:(p-1)) vec_all <- c(vec_all, 1 - sum(rho[1:i]))
  
  # create coefficients for each out tau
  for (tau_out in 1:(current_n-1)){
    # v
    v <- vec_all[1:(current_n-tau_out)]
    
    # give y_start and y_tau
    y_start <- y_current[1:tau_out]
    y_tau <- y_current[(tau_out+1):current_n]
    
    #
    A <- -0.5 * as.numeric(v %*% v)
    B <- -0.5 * as.numeric(-2 * (v %*% y_tau))
    
    #
    q_new_out <- create_triple(tau=tau_out, S_tau = NULL, l = NULL, A = A, B = B, C = NULL,
                               D = NULL, E = NULL, f = NULL)
    
    #
    new_triples_out <- append(new_triples_out, list(q_new_out))
  }
  
  #
  new_triples_out
}



### coef_introduce_pre0_outre: function set for known pre-change mean case ###
coef_introduce_outre_pre0 <- function(q_new, rho, y_pre){
  p <- length(rho)
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  
  new_triples_out <- list()
  
  S_tau <- q_new$S_tau
  x_tau <- S_tau[2:(2*p+1)] - S_tau[1:(2*p)]
  y_tau <- numeric(p)
  for (j in 1:p) y_tau[j] <- as.numeric(x_tau[p+j] - rho %*% x_tau[(p+j-1):j])
  
  #
  y_tau <- y_pre[(length(y_pre)-p+1):(length(y_pre))]
  
  tau <- q_new$tau
  for (tau_out in (tau+1):(tau+p-1)) {
    index_out <- tau_out - tau
    u_new <- u[1:(p-index_out)]
    # give new y_tau #
    y_tau_new <- y_tau[(index_out+1):p]
    
    A <- -0.5 * as.numeric(u_new %*% u_new)
    B <- as.numeric(y_tau_new %*% u_new)
    q_new_out <- create_triple(tau=tau_out, S_tau = NULL, l = NULL, A = A, B = B)
    new_triples_out <- append(new_triples_out, list(q_new_out))
  }
  
  return(new_triples_out)
}



### coef_introduce_pre0: known pre-change mean case ###
coef_introduce_pre0 <- function(q_new, rho, y_pre){
  p <- length(rho)
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  
  S_tau <- q_new$S_tau
  x_tau <- S_tau[2:(2*p+1)] - S_tau[1:(2*p)]
  y_tau <- numeric(p)
  for (j in 1:p) y_tau[j] <- as.numeric(x_tau[p+j] - rho %*% x_tau[(p+j-1):j])
  
  #
  y_tau <- y_pre[(length(y_pre)-p+1):(length(y_pre))]
  
  #
  A <- -0.5 * as.numeric(u %*% u)
  B <- as.numeric(y_tau %*% u)
  
  q_new$A <- A; q_new$B <- B
  q_new
}



################ maximization function (known pre) ####################
################ maximization function (known pre) ####################
################ maximization function (known pre) ####################

# compute cost value (known pre-change)
max_val_compute_pre0 <- function(triples){
  max_vals <- numeric(length(triples))
  cpts <- numeric(length(triples))
  for (k in seq_along(triples)){
    tr <- triples[[k]]
    a <- as.numeric(tr$A); b <- as.numeric(tr$B)
    opt_mu <- - b / (2 * a)
    max_vals[k] <- 2*(a * opt_mu^2 + b * opt_mu)
    cpts[k] <- tr$tau
  }
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index])
}





################### coef update function ##########################
################### coef update function ##########################
################### coef update function ##########################

### coef_update_arp: incremental update of stored triple coefficients ###
coef_update_arp <- function(new_triples, rho, y_new, known_prechange){
  if (length(new_triples) <= 1) return(new_triples)
  
  # update all but the last (the newest) triple
  for (i in seq_len(length(new_triples)-1)) {
    if (!known_prechange) {
      new_triples[[i]]$B <- new_triples[[i]]$B - 0.5 * (1 - sum(rho))^2
      new_triples[[i]]$E <- new_triples[[i]]$E + (1 - sum(rho)) * y_new
      new_triples[[i]]$f <- new_triples[[i]]$f - 0.5 * (y_new^2)
    } else {
      new_triples[[i]]$A <- new_triples[[i]]$A - 0.5 * (1 - sum(rho))^2
      new_triples[[i]]$B <- new_triples[[i]]$B + (1 - sum(rho)) * y_new
    }
  }
  new_triples
}








################ addition ###################
################ addition ###################
################ addition ###################

# Create a triple object (named fields for readability)
create_triple <- function(tau, S_tau, l = NULL,
                          A = NULL, B = NULL, C = NULL,
                          D = NULL, E = NULL, f = NULL) {
  list(
    tau   = tau,    # changepoint location
    S_tau = S_tau,  # cumulative sums vector (length 2*p+1 expected)
    l     = l,      # intersection point
    A     = A,      # quadratic coeff for mu0
    B     = B,      # quadratic coeff for mu1
    C     = C,      # cross term coeff (mu0 * mu1)
    D     = D,      # linear coeff for mu0
    E     = E,      # linear coeff for mu1
    f     = f       # constant term
  )
}





















