library(vegan)
library(ggplot2)

# read in data
df_a <- readRDS("bird_observation_data_analysis/bird_observation_analysis.RDS")
df_a$WNV_circulation1 <- ceiling(df_a$WNV_circulation / 2)

# plot distributions
ggplot(df_a, aes(x = WNV_circulation)) +
  geom_histogram(binwidth = 1, color = "black", fill = "skyblue") +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5) +  # Add count labels
  scale_x_continuous(breaks = seq(1, 10, by = 1)) +
  labs(x = "WNV Circulation (Years of positivity)", y = "Number of observations") +
  ggtitle("(a)") +
  theme_minimal() +
  theme(panel.grid = element_blank()) 

# chao2 function, Chao2 and Chiu (2016)
calculate_chao2 <- function(subset_df) {
  observed_species <- sum(rowSums(subset_df) > 0) # number of recorded species
  t <- ncol(subset_df) # number of samples
  Q1 <- sum(rowSums(subset_df) == 1) # species only recorded once
  Q2 <- sum(rowSums(subset_df) == 2) # species only recorded twice
  
  if (Q2 > 0) {
    chao2 <- observed_species + ((t - 1) / t) * (Q1^2) / (2 * Q2)
  } else {
    chao2 <- observed_species + ((t - 1) / t) * Q1 * (Q1 - 1) / 2
  }
  return(chao2)
}

######--- exclusion based rarefaction ---######
exclusion_based_results <- data.frame()

# tested WNV circulation level
wnvl <- c(1,3,4,6,7,8,9,10)

# for reproducibility
set.seed(127)

# calculate rarefied biodiversity indices
for (n in wnvl) {  
  df_t <- subset(df_a, WNV_circulation == n)
  
  # store diversity indices from 1000 bootstraps
  test_shannon <- numeric(1000)
  test_simpson <- numeric(1000)
  test_chao2 <- numeric(1000)
  
  # 1000 bootstrapping with 31 sub samples for each WNV circulation level
  for (i in 1:1000) {  
    subset_i <- df_t[sample(nrow(df_t), size = 31, replace = FALSE), ] %>% 
      dplyr::select(-c(trap_code, WNV_circulation, WNV_circulation1, UNITA, DATA))
    
    # get the total abundance of each species within the 31 sub samples to calculate diversity indices
    subset_df <- colSums(subset_i)
    test_shannon[i] <- vegan::diversity(x = subset_df, index = 'shannon')
    test_simpson[i] <- vegan::diversity(x = subset_df, index = 'simpson')
    
    # transform to binary data to calculate Chao2 index
    subset_df1 <- subset_i %>%
      mutate(across(everything(), ~ ifelse(. > 0, 1, 0)))
    subset_df1 <- t(subset_df1)
    test_chao2[i] <- calculate_chao2(subset_df1)
    
  }
  
  # Create a data frame for WNV_circulation group
  exclusion_based_results <- rbind(exclusion_based_results, data.frame(
    WNV_circulation = n,
    # take the mean of values calculated from 1000 bootstraps as the rarefied biodiversity indices
    shannon = mean(test_shannon),
    simpson = mean(test_simpson),
    chao2 = mean(test_chao2)))
  
}


# simple linear regressions
summary(lm(WNV_circulation ~ shannon, data = exclusion_based_results))
summary(lm(WNV_circulation ~ simpson, data = exclusion_based_results))
summary(lm(WNV_circulation ~ chao2, data = exclusion_based_results))

# save datasets
#write.csv(exclusion_based_results, "C:/Users/yw121/Desktop/WNV_biodiversity_EM/bird_observation_data_analysis/exclusion_based_analysis.csv")

######--- combination based rarefaction ---######
combination_based_results <- data.frame()

# for reproducibility
set.seed(137)

# calculate rarefied biodiversity indices
for (n in 1:5) {  
  df_t <- subset(df_a, WNV_circulation1 == n)
  
  # store diversity indices from 1000 bootstraps
  test_shannon <- numeric(1000)
  test_simpson <- numeric(1000)
  test_chao2 <- numeric(1000)
  
  # 1000 bootstraps with 75 sub samples
  for (i in 1:1000) {  
    subset_i <- df_t[sample(nrow(df_t), size = 75, replace = FALSE), ] %>% 
      dplyr::select(-c(trap_code, WNV_circulation, WNV_circulation1, UNITA, DATA))
    
    # get the total abundance of each species within the 75 sub samples to calculate diversity indices
    subset_df <- colSums(subset_i)
    test_shannon[i] <- vegan::diversity(x = subset_df, index = 'shannon')
    test_simpson[i] <- vegan::diversity(x = subset_df, index = 'simpson')
    
    # transform to binary data to calculate Chao2 index
    subset_df1 <- subset_i %>%
      mutate(across(everything(), ~ ifelse(. > 0, 1, 0)))
    subset_df1 <- t(subset_df1)
    test_chao2[i] <- calculate_chao2(subset_df1)

  }
  
  # Create a data frame for WNV_circulation1 group
  combination_based_results <- rbind(combination_based_results, data.frame(
    WNV_circulation1 = 2*n-0.5, # average number of years with at least one wnv_positive pool
    # take the mean of values calculated from 1000 bootstraps as the rarefied biodiversity indices
    shannon = mean(test_shannon),
    simpson = mean(test_simpson),
    chao2 = mean(test_chao2)))
  
}

# simple linear regressions
summary(lm(WNV_circulation1 ~ shannon, data = combination_based_results))
summary(lm(WNV_circulation1 ~ simpson, data = combination_based_results))
summary(lm(WNV_circulation1 ~ chao2, data = combination_based_results))

# save results
#write.csv(combination_based_results, "bird_observation_data_analysis/combination_based_analysis.csv")

