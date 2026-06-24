source('case study function sets.R')
load('filter_BT_dataframe.Rdata')
load('res_multiple_dataframe_compare_prewhiten.Rdata')
load('res_summary_dataframe_compare_prewhiten.Rdata')
load('threshold_dataframe.Rdata')


###
index <- 1
res_summary_dataframe_compare_prewhiten[res_summary_dataframe_compare_prewhiten$id==index,]
length(res_summary_dataframe_compare_prewhiten[res_summary_dataframe_compare_prewhiten$id==index,][,1])
#
cut_index <- 150 # should less than length above #
#
cut_plot <- generate_cut_plot_BT(index=index, cut_index=cut_index, edge_left=100, edge_right=100, 
                                 filter_BT_dataframe=filter_BT_dataframe, 
                                 res_multiple_dataframe=res_multiple_dataframe_compare_prewhiten, 
                                 res_summary_dataframe=res_summary_dataframe_compare_prewhiten,
                                 threshold_dataframe=threshold_dataframe,prewhiten = TRUE)




length(res_multiple_dataframe_compare_prewhiten$res3$cpt_arp_list)
length(res_multiple_dataframe_compare_prewhiten$res3$cpt_iid_list)



### show ar and average delay #####
# all results #
load('res_multiple_1e6_compare_prewhiten.Rdata')
load('res_multiple1_1e6_compare_prewhiten.Rdata')
load('res_multiple2_1e6_compare_prewhiten.Rdata')
# all results #
res_multiple_1e6_compare_prewhiten$ar_est_info
res_multiple1_1e6_compare_prewhiten$ar_est_info
res_multiple2_1e6_compare_prewhiten$ar_est_info

# closed cpt results #
measure <- 'min'
res_summary_compare_prewhiten <- res_cpt_sum(result=res_multiple_1e6_compare_prewhiten, within_win = 10, measure=measure)
res_summary1_compare_prewhiten <- res_cpt_sum(result=res_multiple1_1e6_compare_prewhiten, within_win = 10, measure=measure)
res_summary2_compare_prewhiten <- res_cpt_sum(result=res_multiple2_1e6_compare_prewhiten, within_win = 10, measure=measure)
#
res_summary_compare_prewhiten
res_summary1_compare_prewhiten
res_summary2_compare_prewhiten




length(res_multiple_1e6_compare_prewhiten$cpt_iid_list)
length(res_multiple1_1e6_compare_prewhiten$cpt_iid_list)
length(res_multiple2_1e6_compare_prewhiten$cpt_iid_list)



threshold_dataframe[3,3]
threshold_dataframe[3,2]








############################# collect all results and prepare for 'generate_cut_plot_BT' ######################
############################# collect all results and prepare for 'generate_cut_plot_BT' ######################
############################# collect all results and prepare for 'generate_cut_plot_BT' ######################

# all results #
load('res_multiple_1e6_compare_prewhiten.Rdata')
load('res_multiple1_1e6_compare_prewhiten.Rdata')
load('res_multiple2_1e6_compare_prewhiten.Rdata')

# save detection results #
res_multiple_dataframe_compare_prewhiten <- list(
  res = res_multiple_1e6_compare_prewhiten,
  res2 = res_multiple1_1e6_compare_prewhiten,
  res3 = res_multiple2_1e6_compare_prewhiten
)
save(res_multiple_dataframe_compare_prewhiten, file='res_multiple_dataframe_compare_prewhiten.Rdata')

# closed cpt results #
measure <- 'min'
res_summary_compare_prewhiten <- res_cpt_sum(result=res_multiple_1e6_compare_prewhiten, within_win = 10, measure=measure)
res_summary1_compare_prewhiten <- res_cpt_sum(result=res_multiple1_1e6_compare_prewhiten, within_win = 10, measure=measure)
res_summary2_compare_prewhiten <- res_cpt_sum(result=res_multiple2_1e6_compare_prewhiten, within_win = 10, measure=measure)
#
res_summary_dataframe_compare_prewhiten <- rbind(
  cbind(id = 1, res_summary_compare_prewhiten$data_frame),
  cbind(id = 2, res_summary1_compare_prewhiten$data_frame),
  cbind(id = 3, res_summary2_compare_prewhiten$data_frame))
#
save(res_summary_dataframe_compare_prewhiten, file='res_summary_dataframe_compare_prewhiten.Rdata')


# # save different threshold for 1e6 #
# load('multiple features thre.Rdata')
# threshold_dataframe <- rbind(c(thre_iid,thre_arp,as.numeric(prewhiten_threhold_1e6$thre_iid)), c(thre_iid1, thre_arp1, as.numeric(prewhiten1_threhold_1e6$thre_iid)), 
#                              c(thre_iid2, thre_arp2, as.numeric(prewhiten2_threhold_1e6$thre_iid)))
# save(threshold_dataframe,file='threshold_dataframe.Rdata')





















#################### add prewhiten results ##################
#################### add prewhiten results ##################
#################### add prewhiten results ##################
source('case study function sets.R')
#
train_size <- 1000
test_size <- 1e6
#
load('df_norm.Rdata')
load('df_norm1.Rdata')
load('df_norm2.Rdata')
#
df <- df_norm[1:(train_size+test_size)]
df1 <- df_norm1[1:(train_size+test_size)]
df2 <- df_norm2[1:(train_size+test_size)]


####### getting threshold ########
prewhiten_threhold_1e6 <- threhold_tuning_prewhiten(df_norm2=df, prewhitting=TRUE, train_size=train_size, test_size=test_size, win_size=100, 
                                                    thre_quan_val=0.99, sim_num_thre=100, max_ar_order=5, pre_known = FALSE)
#
prewhiten1_threhold_1e6 <- threhold_tuning_prewhiten(df_norm2=df1, prewhitting=TRUE, train_size=train_size, test_size=test_size, win_size=100, 
                                                     thre_quan_val=0.99, sim_num_thre=100, max_ar_order=5, pre_known = FALSE)
#
prewhiten2_threhold_1e6 <- threhold_tuning_prewhiten(df_norm2=df2, prewhitting=TRUE, train_size=train_size, test_size=test_size, win_size=100, 
                                                     thre_quan_val=0.99, sim_num_thre=100, max_ar_order=5, pre_known = FALSE)

#
save(prewhiten_threhold_1e6, file='threshold 1e6 prewhiten.Rdata')
save(prewhiten1_threhold_1e6, file='threshold1 1e6 prewhiten.Rdata')
save(prewhiten2_threhold_1e6, file='threshold2 1e6 prewhiten.Rdata')



###############
load('threshold 1e6 prewhiten.Rdata')
load('threshold1 1e6 prewhiten.Rdata')
load('threshold2 1e6 prewhiten.Rdata')

######## detection #########
res_multiple_1e6_prewhiten <- detect_case_no_thretuning_prewhiten(df_norm2=df, prewhitting=TRUE, train_size=train_size, test_size=test_size, win_size = 100, 
                                                                  thre_iid_prewhiten=prewhiten_threhold_1e6$thre_iid,sim_num_thre=100, max_ar_order = 5, pre_known = FALSE)
#
res_multiple1_1e6_prewhiten <- detect_case_no_thretuning_prewhiten(df_norm2=df1, prewhitting=TRUE, train_size=train_size, test_size=test_size, win_size = 100, 
                                                                   thre_iid_prewhiten=prewhiten1_threhold_1e6$thre_iid,sim_num_thre=100, max_ar_order = 5, pre_known = FALSE)
#
res_multiple2_1e6_prewhiten <- detect_case_no_thretuning_prewhiten(df_norm2=df2, prewhitting=TRUE, train_size=train_size, test_size=test_size, win_size = 100, 
                                                                   thre_iid_prewhiten=prewhiten2_threhold_1e6$thre_iid,sim_num_thre=100, max_ar_order = 5, pre_known = FALSE)
#
save(res_multiple_1e6_prewhiten, file='case study 7.0 (1) 1e6 test size prewhiten.Rdata')
save(res_multiple1_1e6_prewhiten, file='case study 7.0 (2) 1e6 test size prewhiten.Rdata')
save(res_multiple2_1e6_prewhiten, file='case study 7.0 (3) 1e6 test size prewhiten.Rdata')


########## delete iid data and put prehiten data ####################
# summary the close cpt #
load('case study 7.0 (1) 1e6 test size.Rdata')
load('case study 7.0 (2) 1e6 test size.Rdata')
load('case study 7.0 (3) 1e6 test size.Rdata')
#
load('case study 7.0 (1) 1e6 test size prewhiten.Rdata')
load('case study 7.0 (2) 1e6 test size prewhiten.Rdata')
load('case study 7.0 (3) 1e6 test size prewhiten.Rdata')

#
new_names <- c('cpt_iid_list','stop_iid_list','delay_iid_list','sta_iid')

### delete ###
res_multiple_1e6[new_names] <- NULL
res_multiple1_1e6[new_names] <- NULL
res_multiple2_1e6[new_names] <- NULL

### all results compare with prewhiten ###
res_multiple_1e6_compare_prewhiten <- c(res_multiple_1e6, res_multiple_1e6_prewhiten)
res_multiple1_1e6_compare_prewhiten <- c(res_multiple1_1e6, res_multiple1_1e6_prewhiten)
res_multiple2_1e6_compare_prewhiten <- c(res_multiple2_1e6, res_multiple2_1e6_prewhiten)
#
save(res_multiple_1e6_compare_prewhiten, file='res_multiple_1e6_compare_prewhiten.Rdata')
save(res_multiple1_1e6_compare_prewhiten, file='res_multiple1_1e6_compare_prewhiten.Rdata')
save(res_multiple2_1e6_compare_prewhiten, file='res_multiple2_1e6_compare_prewhiten.Rdata')






# check stop sta larger than threshold #
threshold_dataframe[1,3]
min(res_multiple_1e6_prewhiten$sta_iid[res_multiple_1e6_prewhiten$stop_iid_list])

threshold_dataframe[2,3]
min(res_multiple1_1e6_prewhiten$sta_iid[res_multiple1_1e6_prewhiten$stop_iid_list])

threshold_dataframe[3,3]
min(res_multiple2_1e6_prewhiten$sta_iid[res_multiple2_1e6_prewhiten$stop_iid_list])










                                          