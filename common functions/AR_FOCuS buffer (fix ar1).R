### Main function - simplified & memory-efficient ###
Focus_arp_new <- function(data.point, rho, lambda, pre_change_mean = NULL, prune=TRUE){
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
  buf_max_x <- p
  buf_max_y <- 2*p+1
  
  # initial buffer x and y #
  x_buf <- data_old[1:p]
  y_buf <- c( data_old[p+1]-rho%*%rev(x_buf) )
  M_n <- sum(y_buf)
  sum_square <- y_buf %*% y_buf
  
  # Initialize containers for right and left, positive and negative
  init_state_pos <- list(
    triples = list()
  )
  #
  init_state_neg <- list(
    triples = list()
  )
  #
  state_right_pos <- init_state_pos
  state_left_pos  <- init_state_pos
  state_right_neg <- init_state_neg
  state_left_neg  <- init_state_neg
  
  #  
  i <- 2
  no_detect <- TRUE
  
  #
  while (no_detect && i <= n) {
    #if (i == 4) browser()
    # update x buf #
    x_buf <- c(x_buf[-1], data_old[p+i-1])
    
    # update y_buf #
    if (length(y_buf)<buf_max_y){
      y_buf <- c(y_buf, data_old[p+i]-rho%*%rev(x_buf))
    } else {
      y_buf <- c(y_buf[-1], data_old[p+i]-rho%*%rev(x_buf))
    }
    
    #
    M_n <- M_n + y_buf[length(y_buf)]
    sum_square <- sum_square + y_buf[length(y_buf)]^2
    
    # Positive data updates
    #if (i==18){debugonce(focus_arp_two_sides_update)}
    res_pos <- focus_arp_two_sides_update(
      y_buf, i, state_right_pos, state_left_pos, rho, M_n, sum_square, known_prechange, prune
    )
    state_right_pos <- res_pos$state_right
    state_left_pos  <- res_pos$state_left
    
    # Negative data updates
    #if (i==19){debugonce(focus_arp_two_sides_update)}
    res_neg <- focus_arp_two_sides_update(
      -y_buf, i, state_right_neg, state_left_neg, rho, -M_n, sum_square, known_prechange, prune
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
  
  # # # coef matrix #
  coef_m <- NULL
  triples_inre <- state_right_pos$triples
  #triples_outre <- state_right_pos$triples_out

  #
  for (i in 1:length(triples_inre)){
    coef_vec <- c(triples_inre[[i]]$A, triples_inre[[i]]$B, triples_inre[[i]]$C, triples_inre[[i]]$D, triples_inre[[i]]$E, triples_inre[[i]]$f)*2
    coef_m <- rbind(coef_m, coef_vec)
  }

  # #
  # for (i in 1:length(triples_outre)){
  #   coef_vec_out <- c(triples_outre[[i]]$A, triples_outre[[i]]$B, triples_outre[[i]]$C, triples_outre[[i]]$D, triples_outre[[i]]$E, triples_outre[[i]]$f)*2
  #   coef_m <- rbind(coef_m, coef_vec_out)
  # }
  rownames(coef_m) <- NULL
  
  if (no_detect) cpt <- -1
  list(cpt = cpt, stop_point = stop_point, stat_history = stat_history, stop_sta=stop_sta, triples_in=state_right_pos$triples, triples_out=state_right_pos$triples_out, coef_m=coef_m)
}











###############################################
focus_arp_two_sides_update <- function(y_buf, i, state_right, state_left, rho, M_n, sum_square, known_prechange, prune) {
  #
  state_right <- focus_arp_one_iter(
    y_buf, i,
    state_right$triples, M_n, sum_square, 
    rho, known_prechange, side="right", prune
  )
  
  #
  state_left <- focus_arp_one_iter(
    y_buf, i,
    state_left$triples, M_n, sum_square,  
    rho, known_prechange, side="left", prune
  )
  list(state_right = state_right, state_left = state_left)
}







############ new focus arp one iteration #############
focus_arp_one_iter <- function(y_buf, i, triples, M_n, sum_square, rho, known_prechange, side, prune){
  #
  p <- length(rho)
  
  # y_buf is c(y_n-2p+1, ..., y_n-1, y_n) #
  if ( (i>=2) && (i<=(p+1)) ){
    if(!known_prechange) {triples_out <- exact_form_out_start(rho=rho, current_n=i, y_buf=y_buf)} else {triples_out <- exact_form_out_start_pre0(rho=rho, current_n=i, y_buf=y_buf)}
    # max function
    if(!known_prechange) {max_info_out <- max_val_compute_arp_out_start(triples_out, i, rho, sum_square, M_n)} else {max_info_out <- max_val_compute_pre0(triples_out)}
    max_val <- max_info_out$opt_max_val
    cpt <- max_info_out$cpt
  }
  
  # if current n >= p+2
  enter_recursion <- (i >= (p + 2))
  
  # initial entry when i == p+2: prepare y_start and initial triple
  if ((i == (p + 2)) && (i <= n)) {
    if (!known_prechange) {
      # initial sum of squares: y1^2 + ... + y_{p+1}^2
      y_tau_p2 <- y_buf
      #sum_square <- as.numeric(y_tau_p2 %*% y_tau_p2)
    }
    
    # M_tau for tau = 1 (vector of length 2*p+1 expected)
    tau_1 <- 1
    M_tau <- c(rep(0, p))
    for (k in 0:p) M_tau <- c(M_tau, sum(y_buf[1:(1+k)]))
    
    #
    triple_1 <- create_triple(tau_1, M_tau)
    if (!known_prechange) triple_1 <- coef_introduce(triple_1, rho, y_buf[1:(p+1)], sum_square = sum_square-y_buf[p+2]^2) else triple_1 <- coef_introduce_pre0(triple_1, rho, y_buf[1:(p+1)])
    
    #
    triples <- list(triple_1)
    #S_n_1 <- sum(data.point[1:(p+1)])
    enter_recursion <- TRUE
  }
  
  
  ### enter recursion processing ###
  if (enter_recursion && i <= n) {
    #
    y_next_n <- y_buf[length(y_buf)]
    
    #
    if (!known_prechange) {
      #if (i==(p+2)){sum_square <- sum_square} else {sum_square <- sum_square + y_next_n^2}
      if (i==(p+2)){
        in_re <- Q_n_mu_arp_unified(triples, current_n=i, M_n, y_buf, rho, known_prechange, 
                                    side, sum_square = sum_square, prune=prune)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_buf[p+2], known_prechange)
      } else {
        in_re <- Q_n_mu_arp_unified(triples, current_n=i, M_n, y_buf, rho, known_prechange, 
                                    side, sum_square = sum_square, prune=prune)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_next_n, known_prechange)
      }
      # give triples out and prepare last triple in recursion
      q_new_pre <- in_re$q_new
      triples_out <- in_re$triples_out
    } else {
      if (i==(p+2)){
        in_re <- Q_n_mu_arp_unified(triples, current_n=i, M_n, y_buf, rho, known_prechange, 
                                    side, sum_square = sum_square, prune=prune)
        triples <- in_re$triples
        S_n_1 <- in_re$S_n
        triples <- coef_update_arp(triples, rho, y_buf[p+2], known_prechange)
      } else {
        in_re <- Q_n_mu_arp_unified(triples, current_n=i, M_n, y_buf, rho, known_prechange, 
                                    side, sum_square = sum_square, prune=prune)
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
      max_info <- max_val_compute_arp(triples, current_n=i, rho, sum_square, M_n)
      max_info_out <- max_val_compute_arp_out(triples_out, current_n=i, rho, sum_square, M_n)
      #
      if (max_info$opt_max_val>max_info_out$opt_max_val) {max_val <- max_info$opt_max_val; cpt <- max_info$cpt} else {max_val <- max_info_out$opt_max_val; cpt <- max_info_out$cpt}
    } else {
      max_info <- max_val_compute_pre0(triples)
      max_info_out <- max_val_compute_pre0(triples_out)
      #
      if (max_info$opt_max_val>max_info_out$opt_max_val) {max_val <- max_info$opt_max_val; cpt <- max_info$cpt} else {max_val <- max_info_out$opt_max_val; cpt <- max_info_out$cpt}
    }
    # #
    # max_val_null <- max_info$max_val_null
    # max_val_alter <- c(max_info$max_val_alter,max_info_out$max_val_alter)
    # max_val_list <- c(max_info$max_val_list, max_info_out$max_val_list)
  } else {
    max_val <- max_info_out$opt_max_val
    cpt <- max_info_out$cpt
    # max_val_null <- max_info_out$max_val_null
    # max_val_alter <- max_info_out$max_val_alter
    # max_val_list <- max_info_out$max_val_list
  }
  
  # return(max_val, cpt, buf, buf_start, buf_sum_offset, triples, S_n_1, sum_square, y_start)
  
  return(
    list(
      current_time = i,
      max_val = max_val,
      cpt = cpt,
      triples = triples,
      triples_out = triples_out,
      y_buf = y_buf,
      sum_square = sum_square,
      M_n = M_n)
  )
  
}










############################# prune and curve introduce function #####################
############################# prune and curve introduce function #####################
############################# prune and curve introduce function #####################

########## Unified Q_n_mu function (buffer-aware) ###########
Q_n_mu_arp_unified <- function(triples, current_n, M_n, y_buf, rho, known_prechange, 
                               side, sum_square = NULL, prune=TRUE){
  #
  p <- length(rho)
  
  # update l for newest triple and prune if necessary
  if (length(triples) > 0) {
    i <- length(triples)
    triples[[i]]$l <- intersec_point(triples[[i]], current_n, rho, M_n, y_buf)
    
    if (side == "right") l_0 <- -Inf else l_0 <- Inf
    
    ind <- 0
    while (ind == 0 && i >= 1) {
      l_i <- triples[[i]]$l
      l_i_1 <- if (i-1 == 0) l_0 else triples[[i-1]]$l
      
      cond <- if (side == "right") l_i <= l_i_1 else l_i >= l_i_1
      
      if (cond) {
        i <- i - 1
        if (i > 0) triples[[i]]$l <- intersec_point(triples[[i]], current_n, rho, M_n, y_buf)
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
  
  # compute M_tau_new for the new intro curve (length 2*p+1 expected)
  M_tau_new <- c(M_n)
  buf_len <- length(y_buf)
  
  for (i in buf_len:2){
    M_tau_new <- c( (M_n - sum(y_buf[i:(buf_len)])), M_tau_new )
  }
  
  #
  zero_num <- (2*p+1)-length(M_tau_new)
  M_tau_new <- c( rep(0, zero_num), M_tau_new )
  
  # compute intersection for new curve (S_new padded to 2p+1 as original expects)
  new_l <- intersec_point_newcurve(M_new = M_tau_new, rho = rho, current_n = current_n)
  
  #
  q_new <- create_triple(current_n - p, M_tau_new, new_l)
  
  #
  if (!known_prechange){
    if(p>=2){new_triples_out <- coef_introduce_outre(q_new, rho, sum_square, M_n, y_buf)}else{new_triples_out<-NULL}
    q_new <- coef_introduce(q_new, rho, y_buf, sum_square)
  } else {
    # add pre known case here
    if(p>=2){new_triples_out <- coef_introduce_outre_pre0(q_new, rho, y_buf)}else{new_triples_out<-NULL}
    q_new <- coef_introduce_pre0(q_new, rho, y_buf)
  }
  #
  new_triples <- append(new_triples, list(q_new))
  
  #
  list(triples = new_triples, M_n = M_n, triples_out=new_triples_out, q_new=q_new)
}



### Intersection helpers ###
intersec_point_newcurve <- function(M_new, rho, current_n){
  #
  p <- length(rho)
  
  #
  y_new <- M_new[2:(2*p+1)] - M_new[1:(2*p)]
  
  #
  rho_star <- c(1)
  if (p >= 2) for (i in 1:(p-1)) rho_star <- c(rho_star, 1 - sum(rho[1:i]))
  y_new_vec <- y_new[(p+1):(2*p)]
  
  #
  denom <- as.numeric(rho_star %*% rho_star)
  mu_inter <- 0
  if (denom != 0) mu_inter <- as.numeric(2 * (rho_star %*% y_new_vec) / denom)
  mu_inter
}





#############
intersec_point <- function(input_triple, current_n, rho, M_n, y_buf){
  #
  p <- length(rho)
  tau <- input_triple$tau
  M_tau_list <- input_triple$M_tau
  
  # 
  rho_star <- c(1)
  if (p >= 2) for (i in 1:(p-1)) rho_star <- c(rho_star, 1 - sum(rho[1:i]))
  
  #
  tau_new <- current_n - p
  
  #
  M_tau_plus_p <- M_tau_list[2*p+1]
  M_new_tau_plus_p <- M_n
  
  #
  rho_star <- c(rho_star, 1-sum(rho))
  
  #
  m <- NULL
  y_tau <- M_tau_list[2:(2*p+1)] - M_tau_list[1:(2*p)]
  buf_len <- length(y_buf)
  for (i in 1:p){
    m <- c(m, y_tau[p+i]-y_buf[buf_len-p+i])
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












################### coef introduce function (unknown) ###########################
################### coef introduce function (unknown) ###########################
################### coef introduce function (unknown) ###########################
exact_form_out_start <- function(rho, current_n, y_buf){
  # store the tuples for tau out
  new_triples_out <- list()
  
  # order p
  p <- length(rho)
  current_n <- current_n
  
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
    
    #
    y_tau <- y_buf[(tau_out+1):current_n]
    
    #
    sum_square <- y_buf %*% y_buf
    M_tau <- sum(y_buf[1:(tau_out)])
    
    #
    A <- -0.5 * as.numeric( tau_out * (1 - sum(rho))^2 + v_new %*% v_new )
    B <- -0.5 * as.numeric( u_new %*% u_new )
    C <- as.numeric( u_new %*% v_new )
    D <- -0.5 * as.numeric(  -2*(1-sum(rho))*M_tau + 2 * (y_tau %*% v_new)  )
    E <- -0.5 * as.numeric(-2 * (y_tau %*% u_new))
    f <- -0.5 * as.numeric(sum_square)
    
    #
    q_new_out <- create_triple(tau=tau_out, M_tau = NULL, l = NULL, A = A, B = B, C = C,
                               D = D, E = E, f = f)
    
    #
    new_triples_out <- append(new_triples_out, list(q_new_out))
    
  }
  
  #
  new_triples_out
}




##########
coef_introduce_outre <- function(q_new, rho, sum_square, M_n, y_buf){
  #
  p <- length(rho)
  tau <- q_new$tau
  buf_len <- length(y_buf)
  
  #
  y_tau <- y_buf[(buf_len-p+1):(buf_len)]
  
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
    
    #
    M_tau <- M_n - sum(y_tau_new)
    sum_square <- sum_square
    
    #
    A <- -0.5 * as.numeric( tau_out * (1 - sum(rho))^2 + v_new %*% v_new )
    B <- -0.5 * as.numeric(u_new %*% u_new)
    C <- as.numeric(u_new %*% v_new)
    D <- -0.5 * as.numeric(-2 * (1 - sum(rho)) * M_tau + 2 * (v_new %*% y_tau_new))
    E <- -0.5 * as.numeric(-2 * (y_tau_new %*% u_new))
    f <- -0.5 * as.numeric(sum_square)
    
    #
    q_new_out <- create_triple(tau=tau_out, M_tau = NULL, l = NULL, A = A, B = B, C = C,
                               D = D, E = E, f = f)
    
    #
    new_triples_out <- append(new_triples_out, list(q_new_out))
  }
  
  #
  new_triples_out
}




#######
coef_introduce <- function(q_new, rho, y_buf, sum_square){
  #
  p <- length(rho)
  tau <- q_new$tau
  M_tau_list <- q_new$M_tau
  
  # prepare u and v
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  v <- numeric(0)
  for (i in 1:p) v <- c(v, sum(rho[i:p]))
  
  #
  M_tau <- M_tau_list[p+1]
  sum_square <- sum_square
  
  #
  buf_len <- length(y_buf)
  y_tau <- y_buf[(buf_len-p+1):(buf_len)]
  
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

max_val_compute_arp_out_start <- function(triples, current_n, rho, sum_square, M_n){
  # give order p
  p <- length(rho)
  
  #
  u_whole <- c(1)
  if (p >= 2) for (i in 1:p) u_whole <- c(u_whole, 1 - sum(rho[1:i]))
  u <- u_whole[1:current_n]
  
  #
  a_no <- -0.5 * as.numeric(  current_n * (1-sum(rho))^2  )
  b_no <- as.numeric(  (1 - sum(rho)) * M_n  )
  c_no <- -0.5 *  as.numeric(sum_square)
  
  #
  opt_no <- - (b_no / (2 * a_no))
  max_val_no <- a_no * opt_no^2 + b_no * opt_no + c_no
  
  # compute for each triple and take maximum of statistic = 2*(change_val - no_change_val)
  max_vals <- numeric(length(triples))
  max_vals_alter <- numeric(length(triples))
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
    
    #
    max_vals_alter[k] <- max_val_change
  }
  
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index],  max_vals_list=max_vals, max_val_null=max_val_no, max_vals_alter=max_vals_alter)
}






###############
max_val_compute_arp_out <- function(triples, current_n, rho, sum_square, M_n){
  # use last triple's S_tau to compute M_n
  p <- length(rho)
  
  #
  M_n <- M_n
  sum_square <- sum_square
  
  #
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  #M_p <- sum(y_start)
  
  a_no <- -0.5 * as.numeric(  current_n * (1 - sum(rho))^2  )
  
  b_no <- as.numeric(  (1 - sum(rho)) * M_n  )
  
  c_no <- -0.5 * as.numeric(sum_square)
  
  opt_no <- - (b_no / (2 * a_no))
  max_val_no <- a_no * opt_no^2 + b_no * opt_no + c_no
  
  #
  if (p == 1) {
    return(list(
      cpt = -1,
      opt_max_val = -Inf,
      max_vals_list = -Inf,
      max_val_null = -Inf,
      max_vals_alter = -Inf
    ))
  }
  
  # compute for each triple and take maximum of statistic = 2*(change_val - no_change_val)
  max_vals <- numeric(length(triples))
  max_vals_alter <- numeric(length(triples))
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
    
    #
    max_vals_alter[k] <- max_val_change
  }
  
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index], max_vals_list=max_vals, max_val_null=max_val_no, max_vals_alter=max_vals_alter)
}






###############
max_val_compute_arp <- function(triples, current_n, rho, sum_square, M_n){
  # use last triple's S_tau to compute M_n
  p <- length(rho)
  
  #
  M_n <- M_n
  sum_square <- sum_square
  
  #
  a_no <- -0.5 * as.numeric(  current_n * (1 - sum(rho))^2  )
  b_no <- as.numeric(  (1 - sum(rho)) * M_n  )
  c_no <- -0.5 * as.numeric(sum_square)
  
  #
  opt_no <- - (b_no / (2 * a_no))
  max_val_no <- a_no * opt_no^2 + b_no * opt_no + c_no
  
  # compute for each triple and take maximum of statistic = 2*(change_val - no_change_val)
  max_vals <- numeric(length(triples))
  max_vals_alter <- numeric(length(triples))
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
    
    #
    max_vals_alter[k] <- max_val_change
  }
  
  opt_index <- which.max(max_vals)
  list(cpt = cpts[opt_index], opt_max_val = max_vals[opt_index], max_vals_list=max_vals, max_val_null=max_val_no, max_vals_alter=max_vals_alter)
}











################### coef introduce function (known pre) ###########################
################### coef introduce function (known pre) ###########################
################### coef introduce function (known pre) ###########################

#
exact_form_out_start_pre0 <- function(rho, current_n, y_buf){
  #
  y_current <- y_buf
  
  # store the tuples for tau out
  new_triples_out <- list()
  # order p
  p <- length(rho)
  current_n <- current_n
  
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
    q_new_out <- create_triple(tau=tau_out, M_tau = NULL, l = NULL, A = A, B = B, C = NULL,
                               D = NULL, E = NULL, f = NULL)
    
    #
    new_triples_out <- append(new_triples_out, list(q_new_out))
  }
  
  #
  new_triples_out
}


### coef_introduce_pre0_outre: function set for known pre-change mean case ###
coef_introduce_outre_pre0 <- function(q_new, rho, y_buf){
  p <- length(rho)
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  
  #
  new_triples_out <- list()
  
  #
  y_tau <- y_buf[(length(y_buf)-p+1):(length(y_buf))]
  
  tau <- q_new$tau
  for (tau_out in (tau+1):(tau+p-1)) {
    index_out <- tau_out - tau
    u_new <- u[1:(p-index_out)]
    # give new y_tau #
    y_tau_new <- y_tau[(index_out+1):p]
    #
    A <- -0.5 * as.numeric(u_new %*% u_new)
    B <- as.numeric(y_tau_new %*% u_new)
    q_new_out <- create_triple(tau=tau_out, M_tau = NULL, l = NULL, A = A, B = B)
    new_triples_out <- append(new_triples_out, list(q_new_out))
  }
  
  return(new_triples_out)
}




### coef_introduce_pre0: known pre-change mean case ###
coef_introduce_pre0 <- function(q_new, rho, y_buf){
  p <- length(rho)
  u <- c(1)
  if (p >= 2) for (i in 1:(p-1)) u <- c(u, 1 - sum(rho[1:i]))
  
  #
  y_tau <- y_buf[(length(y_buf)-p+1):(length(y_buf))]
  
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
create_triple <- function(tau, M_tau, l = NULL,
                          A = NULL, B = NULL, C = NULL,
                          D = NULL, E = NULL, f = NULL) {
  list(
    tau   = tau,    # changepoint location
    M_tau = M_tau,  # cumulative sums vector for y (length 2*p+1 expected)
    l     = l,      # intersection point
    A     = A,      # quadratic coeff for mu0
    B     = B,      # quadratic coeff for mu1
    C     = C,      # cross term coeff (mu0 * mu1)
    D     = D,      # linear coeff for mu0
    E     = E,      # linear coeff for mu1
    f     = f       # constant term
  )
}











