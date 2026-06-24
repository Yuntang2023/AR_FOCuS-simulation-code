#
load('multiple multiple features thre_1e3_1e4_all.Rdata')
load('multiple multiple features thre_1e5_all.Rdata')
load('multiple multiple features thre_1e6_all.Rdata')

# combine 
multiple_thre_sim_sim <- bind_cols(bind_rows(multiple_thre_sim_sim_1e3_1e4_all, multiple_thre_sim_sim_1e5_all, multiple_thre_sim_sim_1e6_all))

########## check threshold ###########
index <- 2
iid_thre_list <- multiple_thre_sim_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(thre_iid_list) %>%
  dplyr::pull(thre_iid_list)
#
iid_thre_prewhiten_list <- multiple_thre_sim_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(thre_iid_prewhiten_list) %>%
  dplyr::pull(thre_iid_prewhiten_list)
#
arp_thre_list <- multiple_thre_sim_sim %>%
  dplyr::filter(index_dataset == index) %>%
  dplyr::select(thre_arp_list) %>%
  dplyr::pull(thre_arp_list)

###
df_iid  <- to_df(iid_thre_list, "IID")
df_pre  <- to_df(iid_thre_prewhiten_list, "IID Prewhiten")
df_arp  <- to_df(arp_thre_list, "ARP")

###
p1 <- plot_fun(df_iid, "FOCuS")
p2 <- plot_fun(df_pre, "FOCuS_prewhiten")
p3 <- plot_fun(df_arp, "AR.FOCuS")
#
p1 + p2 + p3

library(ggplot2)
library(patchwork)

combined_plot <- p1 + p2 + p3

ggsave("thre_box_plot.pdf", combined_plot, width = 15, height = 8)



# # lm fiting #
# df_full <- rbind(df_iid |> mutate(type = "iid"),
#       df_pre |> mutate(type = "pre"),
#       df_arp |> mutate(type = "arp"))
# 
# df_raw <- df_full |> 
#   group_by(n, group, type) |> 
#   ungroup()
# 
# df_summ <- df_full |> group_by(n, group, type) %>%
#   summarise(valuee = value, .groups = "drop")
# 
# summary(lm(value ~ log(n) * type, data = df_raw))



df_full <- rbind(df_iid |> mutate(type = "iid"),
                 df_pre |> mutate(type = "pre"),
                 df_arp |> mutate(type = "arp"))

df_summ <- df_full |> group_by(n, group, type) %>%
  summarise(mean = mean(value), .groups = "drop")



summary(lm(mean ~ log(n) * type, data = df_summ))




########################################
library(dplyr)
library(patchwork)
library(tidyverse)
#
to_df <- function(lst, label){
  tibble(
    value = unlist(lst),
    group = rep(c("1e3","1e4","1e5","1e6"), each = length(lst[[1]])),
    n = rep(c(1e3, 1e4, 1e5, 1e6), each = length(lst[[1]])),
    type = label
  )
}

#
plot_fun <- function(df, title){
  
  means <- df %>%
    group_by(n, group) %>%
    summarise(mean = mean(value), .groups = "drop")
  
  # fit
  fit <- lm(mean ~ log(n), data = means)
  slope <- coef(fit)[2]   # 🔥 slope
  
  pred_df <- data.frame(
    n = exp(seq(log(min(means$n)), log(max(means$n)), length.out = 200))
  )
  pred_df$mean_hat <- predict(fit, newdata = pred_df)
  
  
  # position
  offset <- 0.05 * diff(range(pred_df$mean_hat))
  idx <- round(0.375 * nrow(pred_df))
  x_pos <- pred_df$n[idx]
  y_pos <- pred_df$mean_hat[idx]
  
  
  ggplot(df, aes(x = n, y = value)) +
    
    geom_boxplot(aes(group = group), fill = "lightgray") +
    
    # delete mean point 
    geom_line(
      data = pred_df,
      aes(x = n, y = mean_hat),
      color = "red",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # 🔥 在图中标 slope
    annotate(
      "text",
      x = x_pos*6.5,
      y = y_pos*0.9 + offset,
      label = paste0("slope = ", round(slope, 3)),
      color = "red",
      size = 4
    ) +
    
    scale_x_log10(
      breaks = c(1e3, 1e4, 1e5, 1e6),
      labels = c("1e3", "1e4", "1e5", "1e6")
    ) +
    
    labs(title = title, x = "n", y = "threshold") +
    theme_minimal()
}













