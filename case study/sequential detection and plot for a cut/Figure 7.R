source('case study function sets.R')
load('filter_BT_dataframe.Rdata')
load('res_multiple_dataframe.Rdata')
load('res_summary_dataframe.Rdata')
load('threshold_dataframe.Rdata')


###
index <- 1
res_summary_dataframe[res_summary_dataframe$id==index,]
length(res_summary_dataframe[res_summary_dataframe$id==index,][,1])
#
cut_index <- 43 # should less than length above #
#
cut_plot <- generate_cut_plot_BT(index=index, cut_index=cut_index, edge_left=100, edge_right=100, 
                                 filter_BT_dataframe=filter_BT_dataframe, 
                                 res_multiple_dataframe=res_multiple_dataframe, 
                                 res_summary_dataframe=res_summary_dataframe,
                                 threshold_dataframe=threshold_dataframe, prewhiten=FALSE)


#
ggsave("compare_focsu_arfocus.pdf", cut_plot,
       width = 7,
       height = 3.5)




length(res_multiple2_1e6$sta_arp[res_multiple2_1e6$sta_arp>threshold_dataframe[3,2]])
length(res_multiple2_1e6$cpt_arp_list)
length(res_multiple2_1e6$stop_arp_list)
length(res_multiple2_1e6$delay_arp_list)


# summary the close cpt #
load('case study 7.0 (1) 1e6 test size.Rdata')
load('case study 7.0 (2) 1e6 test size.Rdata')
load('case study 7.0 (3) 1e6 test size.Rdata')

# all results #
res_multiple_1e6$ar_est_info
res_multiple1_1e6$ar_est_info
res_multiple2_1e6$ar_est_info

# closed cpt results #
measure <- 'min'
res_summary <- res_cpt_sum(result=res_multiple_1e6, within_win = 10, measure=measure)
res_summary1 <- res_cpt_sum(result=res_multiple1_1e6, within_win = 10, measure=measure)
res_summary2 <- res_cpt_sum(result=res_multiple2_1e6, within_win = 10, measure=measure)
#
res_summary
res_summary1
res_summary2















######################### single detection plot ######################
#
train_size <- 1000
test_size <- 1e6
#
load('df_norm.Rdata')
load('df_norm1.Rdata')
load('df_norm2.Rdata')
# whole data
df <- df_norm[1:(train_size+test_size)]
df1 <- df_norm1[1:(train_size+test_size)]
df2 <- df_norm2[1:(train_size+test_size)]
#
df_test_origin <- df_norm[(train_size+1):(train_size+test_size)]
df1_test_origin <- df_norm1[(train_size+1):(train_size+test_size)]
df2_test_origin <- df_norm2[(train_size+1):(train_size+test_size)]


#### get threshold for 1e6 ####
load('multiple features thre.Rdata')
#
index <- 1 # select the data set threshold #
iid_thre <- multiple_thre_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(threshold) %>%
  dplyr::pull(threshold) %>%
  purrr::map_dbl(1)
arp_thre <- multiple_thre_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(threshold) %>%
  dplyr::pull(threshold) %>%
  purrr::map_dbl(2)
thre_iid <- iid_thre[4]
thre_arp <- arp_thre[4]

# other data set threhold #
index <- 2 # select the data set threshold #
iid_thre <- multiple_thre_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(threshold) %>%
  dplyr::pull(threshold) %>%
  purrr::map_dbl(1)
arp_thre <- multiple_thre_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(threshold) %>%
  dplyr::pull(threshold) %>%
  purrr::map_dbl(2)
thre_iid1 <- iid_thre[4]
thre_arp1 <- arp_thre[4]
#
index <- 3 # select the data set threshold #
iid_thre <- multiple_thre_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(threshold) %>%
  dplyr::pull(threshold) %>%
  purrr::map_dbl(1)
arp_thre <- multiple_thre_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(threshold) %>%
  dplyr::pull(threshold) %>%
  purrr::map_dbl(2)
thre_iid2 <- iid_thre[4]
thre_arp2 <- arp_thre[4]


########## start to detect ##########
res_multiple_1e6 <- detect_case_no_thretuning(df_norm2=df, prewhitting=FALSE, train_size=train_size, test_size=test_size, win_size = 100, thre_iid = thre_iid, thre_arp = thre_arp,
                                               sim_num_thre=100, max_ar_order = 5, pre_known = FALSE)
#
res_multiple1_1e6 <- detect_case_no_thretuning(df_norm2=df1, prewhitting=FALSE, train_size=train_size, test_size=test_size, win_size = 100, thre_iid = thre_iid1, thre_arp = thre_arp1, 
                                               sim_num_thre=100, max_ar_order = 5, pre_known = FALSE)
#
res_multiple2_1e6 <- detect_case_no_thretuning(df_norm2=df2, prewhitting=FALSE, train_size=train_size, test_size=test_size, win_size = 100, thre_iid = thre_iid2, thre_arp = thre_arp2, 
                                               sim_num_thre=100, max_ar_order = 5, pre_known = FALSE)
#
#save(res_multiple_1e6, file='case study 7.0 (1) 1e6 test size.Rdata')
save(res_multiple1_1e6, file='case study 7.0 (2) 1e6 test size.Rdata')
save(res_multiple2_1e6, file='case study 7.0 (3) 1e6 test size.Rdata')



length(res_multiple_1e6$cpt_arp_list)
length(res_multiple1_1e6$cpt_arp_list)
length(res_multiple2_1e6$cpt_arp_list)
#
length(res_multiple_1e6$cpt_iid_list)
length(res_multiple1_1e6$cpt_iid_list)
length(res_multiple2_1e6$cpt_iid_list)


# summary the close cpt #
load('case study 7.0 (1) 1e6 test size.Rdata')
load('case study 7.0 (2) 1e6 test size.Rdata')
load('case study 7.0 (3) 1e6 test size.Rdata')
#
measure <- 'min'
res_summary <- res_cpt_sum(result=res_multiple_1e6, within_win = 10, measure=measure)
res_summary1 <- res_cpt_sum(result=res_multiple1_1e6, within_win = 10, measure=measure)
res_summary2 <- res_cpt_sum(result=res_multiple2_1e6, within_win = 10, measure=measure)

# select which interval, could check res_summary above #
i <- 50
interval_left <- min(res_summary$data_frame[i,3], res_summary$data_frame[i,4]) - 100
interval_right <- max(res_summary$data_frame[i+1,3], res_summary$data_frame[i+1,4]) + 100

# plot the cut #
cutplot <- plot_cut(data_test=data_test, interval_left=interval_left, interval_right=interval_right, res=res, thre_iid=thre_iid1, thre_arp=thre_arp1)
cutplot





###############################################################






# select the BT data set #
data_point <- df_test_origin # select from 1,2,3 BT data set #
res <- res_multiple_1e6 # select detection results from 1,2,3 BT data set #
data_test <- filter_anomaly(data_point=data_point, win_size=100, quan_lower=0.1, quan_upper=0.9) # dont need to run every time #

# select the BT data set #
data_point <- df1_test_origin # select from 1,2,3 BT data set #
res <- res_multiple1_1e6 # select detection results from 1,2,3 BT data set #
data_test1 <- filter_anomaly(data_point=data_point, win_size=100, quan_lower=0.1, quan_upper=0.9) # dont need to run every time #

# select the BT data set #
data_point <- df2_test_origin # select from 1,2,3 BT data set #
res <- res_multiple2_1e6 # select detection results from 1,2,3 BT data set #
data_test2 <- filter_anomaly(data_point=data_point, win_size=100, quan_lower=0.1, quan_upper=0.9) # dont need to run every time #







######
# save simplified BT data set #
filter_BT_dataframe <- rbind(
  data.frame(source = 1, value = data_test),
  data.frame(source = 2, value = data_test1),
  data.frame(source = 3, value = data_test2)
)
save(filter_BT_dataframe, file='filter_BT_dataframe.Rdata')

# save detection results #
res_multiple_dataframe <- list(
  res = res_multiple_1e6,
  res2 = res_multiple1_1e6,
  res3 = res_multiple2_1e6 
)
save(res_multiple_dataframe, file='res_multiple_dataframe.Rdata')

# save closed cpt results #
res_summary_dataframe <- rbind(
  cbind(id = 1, res_summary$data_frame),
  cbind(id = 2, res_summary1$data_frame),
  cbind(id = 3, res_summary2$data_frame))
#
save(res_summary_dataframe, file='res_summary_dataframe.Rdata')

# save different threshold for 1e6 #
threshold_dataframe <- rbind(c(thre_iid,thre_arp), c(thre_iid1, thre_arp1), c(thre_iid2, thre_arp2))
save(threshold_dataframe,file='threshold_dataframe.Rdata')

















# 
# ####################################
# library(ggplot2)
# library(plotly)
# 
# plot_cut <- function(data_test, interval_left, interval_right, res, thre_iid, thre_arp){
#   # initialization #
#   sta_arp <- res$sta_arp
#   sta_iid <- res$sta_iid
#   stop_arp_point <- res$stop_arp_list
#   stop_iid_point <- res$stop_iid_list
#   cpt_arp_point <- res$cpt_arp_list
#   cpt_iid_point <- res$cpt_iid_list
#   thre_iid <- thre_iid
#   thre_arp <- thre_arp
#   
#   # prepare for plot #
#   idx <- interval_left:interval_right
#   data_set <- data_test[idx]
#   sta_arp_curve <- sta_arp[idx]
#   sta_iid_curve <- sta_iid[idx]
#   
#   #
#   scale_to <- function(x, height = 0.9){
#     x <- x - mean(x, na.rm = TRUE)
#     m <- max(abs(x), na.rm = TRUE)
#     if (m == 0) return(rep(0, length(x)))
#     x / m * height
#   }
#   
#   #
#   data_y <- scale_to(data_set,      height = 0.9)
#   arp_y  <- scale_to(sta_arp_curve, height = 0.9)
#   iid_y  <- scale_to(sta_iid_curve, height = 0.9)
#   
#   #
#   row_gap <- 2
#   row_y <- c(
#     data     = 3 * row_gap,
#     arp_stat = 2 * row_gap,
#     iid_stat = 1 * row_gap
#   )
#   
#   ###
#   stop_arp_in <- stop_arp_point[stop_arp_point %in% idx]
#   stop_iid_in <- stop_iid_point[stop_iid_point %in% idx]
#   
#   arp_stop_df <- data.frame(
#     x = stop_arp_in,
#     y = arp_y[match(stop_arp_in, idx)] + row_y["arp_stat"]
#   )
#   
#   iid_stop_df <- data.frame(
#     x = stop_iid_in,
#     y = iid_y[match(stop_iid_in, idx)] + row_y["iid_stat"]
#   )
#   
#   ###
#   cpt_arp_in <- cpt_arp_point[cpt_arp_point %in% idx]
#   cpt_iid_in <- cpt_iid_point[cpt_iid_point %in% idx]
#   
#   arp_cp_df <- data.frame(x = cpt_arp_in)
#   iid_cp_df <- data.frame(x = cpt_iid_in)
#   
#   #
#   cp_half_height <- 0.55
#   iid_cp_offset <- 0.7
#   
#   # threshold horrizon
#   # -----------------------
#   arp_th_raw <- thre_arp
#   iid_th_raw <- thre_iid 
#   
#   # threshold scale #
#   arp_th_value <- tail(scale_to(c(sta_arp_curve, arp_th_raw), height = 0.8), 1)
#   iid_th_value <- tail(scale_to(c(sta_iid_curve, iid_th_raw), height = 0.8), 1)
#   
#   
#   ###################################################################
#   
#   # =========================
#   # =========================
#   line_df <- rbind(
#     data.frame(x = idx, y = data_y + row_y["data"],     series = "Data"),
#     data.frame(x = idx, y = arp_y  + row_y["arp_stat"], series = "AR.FOCuS stat"),
#     data.frame(x = idx, y = iid_y  + row_y["iid_stat"], series = "FOCuS stat")
#   )
#   
#   # stop
#   stop_df <- rbind(
#     transform(arp_stop_df, series = "AR.FOCuS stop"),
#     transform(iid_stop_df, series = "FOCuS stop")
#   )
#   
#   # cpt
#   arp_cp_df2 <- data.frame(
#     x = arp_cp_df$x,
#     y0 = row_y["arp_stat"] - cp_half_height,
#     y1 = row_y["arp_stat"] + cp_half_height,
#     series = "AR.FOCuS cpt"
#   )
#   
#   iid_cp_df2 <- data.frame(
#     x = iid_cp_df$x,
#     y0 = (row_y["iid_stat"] - iid_cp_offset) - cp_half_height,
#     y1 = (row_y["iid_stat"] - iid_cp_offset) + cp_half_height,
#     series = "FOCuS cpt"
#   )
#   
#   cp_df <- rbind(arp_cp_df2, iid_cp_df2)
#   
#   # threshold
#   th_df <- data.frame(
#     x0 = min(idx), x1 = max(idx),
#     y  = c(arp_th_value + row_y["arp_stat"], iid_th_value + row_y["iid_stat"]),
#     series = c("AR.FOCuS threshold", "FOCuS threshold")
#   )
#   
#   # =========================
#   # =========================
#   col_line <- c(
#     "Data"         = "grey20",
#     "AR.FOCuS stat"= "grey20",
#     "FOCuS stat"   = "grey20"
#   )
#   
#   col_stop <- c(
#     "AR.FOCuS stop"= "#d62728",
#     "FOCuS stop"   = "#d62728"
#   )
#   
#   col_cp <- c(
#     "AR.FOCuS cpt" = "#d62728",
#     "FOCuS cpt"    = "#d62728"
#   )
#   
#   col_th <- c(
#     "AR.FOCuS threshold" = "#2ca02c",
#     "FOCuS threshold"    = "#2ca02c"
#   )
#   
#   # =========================
#   # =========================
#   p <- ggplot() +
#     
#     #
#     geom_line(
#       data = line_df,
#       aes(x = x, y = y, color = series),
#       linewidth = 1.05
#     ) +
#     
#     # thresholds
#     geom_segment(
#       data = th_df,
#       aes(x = x0, xend = x1, y = y, yend = y, color = series),
#       linetype = "dashed",
#       linewidth = 1.15
#     ) +
#     
#     # stop points
#     geom_point(
#       data = stop_df,
#       aes(x = x, y = y),
#       shape = 21, fill = "white", color = "#d62728",
#       size = 2.4, stroke = 1.0
#     ) +
#     
#     # cpt
#     geom_segment(
#       data = cp_df,
#       aes(x = x, xend = x, y = y0, yend = y1),
#       linewidth = 0.9, color = "#d62728"
#     ) +
#     
#     annotate("label", x = min(idx), y = row_y["data"] - 0.25,
#              label = "data", hjust = 0, size = 3.2, alpha = 0.75) +
#     annotate("label", x = min(idx), y = row_y["arp_stat"] - 0.25,
#              label = "AR.FOCuS stat", hjust = 0, size = 3.2, alpha = 0.75) +
#     annotate("label", x = min(idx), y = row_y["iid_stat"],
#              label = "FOCuS stat", hjust = 0, size = 3.2, alpha = 0.75) +
#     
#     #
#     scale_color_manual(
#       values = c(col_line, col_th),
#       breaks = c("Data", "AR.FOCuS stat", "FOCuS stat", "AR.FOCuS threshold", "FOCuS threshold"),
#       name = NULL
#     ) +
#     
#     #
#     coord_cartesian(xlim = c(min(idx), max(idx))) +
#     scale_x_continuous(
#       breaks = sort(unique(c(pretty(idx, n = 6), interval_left, interval_right))),
#       expand = expansion(mult = c(0.01, 0.01))
#     ) +
#     labs(x = NULL, y = NULL) +
#     theme_classic(base_size = 13) +
#     theme(
#       legend.position = "none",
#       legend.direction = "horizontal",
#       legend.spacing.x = unit(10, "pt"),
#       axis.text.y = element_blank(),
#       axis.ticks.y = element_blank(),
#       axis.line.y = element_blank(),
#       plot.margin = margin(8, 12, 8, 12)
#     )
#   p
# }









