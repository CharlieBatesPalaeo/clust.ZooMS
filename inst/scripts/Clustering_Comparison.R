##################
#####Packages#####
##################
library("tidyverse")

###################
#####Functions#####
###################
# combines Jaccard's distances to real classes for all tested clustering methods # 
.combine_jaccards_data <- function(path_to_jaccards) {
  #Get paths for csv files as well as names for plotting#
  files <- list.files(path_to_jaccards)
  names <- sapply(str_remove(files,".csv"),"[")
  names <- sapply(str_remove(names,"Jaccards_Summary_"),"[")
  
  df_combined <- bind_rows(lapply(seq_along(files), function(x) {
    df_new <- read.csv(paste0(path_to_jaccards, "\\", files[[x]]))
    df_new <- cbind(df_new, Clustering_Method = names[[x]])
  }))
}

# boxplot summarizing Jaccard's comparison to real classes # 
.plot_jaccards_data <- function(combined_jaccards_data) {
  plot <- ggplot(data = combined_jaccards_data, aes(x = Clustering_Method, y = Jaccards_to_real_class, colour = Clustering_Method)) + geom_boxplot(staplewidth = 0.5) + stat_summary(fun = "mean", geom = "point", colour = "purple", size = 4) +
    theme_classic() + xlab("Clustering Method") + ylab("Jaccard's Distance to Closest Real Taxon")
  print(plot)
}

# Statistical comparison of Clustering Methods #
.jaccards_ANOVA <- function(combined_jaccards_data) {
  anova <- aov(Jaccards_to_real_class ~ Clustering_Method, data = combined_jaccards_data)
}

# Master Function for comparing clustering Solutions # 
jaccards_comparison <- function(path_to_jaccards) {
  #formatting data#
  jaccards_all <- .combine_jaccards_data(path_to_jaccards = path_to_jaccards)
  
  #Plot#
  .plot_jaccards_data(combined_jaccards_data = jaccards_all)
  
  #ANOVA#
  stats <- .jaccards_ANOVA(combined_jaccards_data = jaccards_all)
}

######################
#####Running Code#####
######################
Jaccards_summary <- jaccards_comparison(path_to_jaccards = "...")
summary(Jaccards_summary) #View ANOVA results#
TukeyHSD(Jaccards_summary) #Post-hoc pairwise comparisons#

