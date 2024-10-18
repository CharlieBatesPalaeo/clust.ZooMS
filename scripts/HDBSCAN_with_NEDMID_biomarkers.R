####################
##### Packages #####
####################
library('fossil')
library('tidyverse')
library('dplyr')
library("ggpubr")
library('dbscan')
library('ggforce')
library('clusterSim')
library('fpc')
library('data.tree')
library('DiagrammeR')
library('gtools')
library('BBmisc')
library('vegan')
library("ggrepel")
library("dendextend")
library("mcclust", include.only = c("vi.dist"))


####################################################################################################
##### Functions modified from https://github.com/sgibb/bootstrap/tree/master for bootstrapping #####
####################################################################################################
.clust <- function(x, fun) {
  hc <- fun(x)
  return(.as.binary.matrix.hclust(hc))
}

.calculateMatches <- function(origin, current, nc=ncol(origin)) {
  ## both 1
  one <- tcrossprod(origin, current)
  ## both 0
  zero <- tcrossprod(1-origin, 1-current)
  
  ## calc matches
  return(rowSums(one + zero == nc))
}

.resample <- function(x, size=ncol(x)) {
  sel <- sample.int(ncol(x), size=size, replace=TRUE)
  return(x[, sel])
}

.text.coord.hclust <- function(x) {
  nr <- as.integer(nrow(x$merge))
  
  p <- matrix(c(rep(0L, nr), x$height), nrow=nr, ncol=2, byrow=FALSE,
              dimnames=list(c(), c("x", "y")))
  o <- order(x$order)
  tmp <- double(2)
  
  for (i in seq_len(nr)) {
    left <- x$merge[i, 1L]
    
    if (left < 0L) {
      ## negative values correspond to observations
      tmp[1L] <- o[-left]
    } else {
      ## positive values correspond to childcluster
      tmp[1L] <- p[left, 1L]
    }
    
    right <- x$merge[i, 2L]
    
    if (right < 0L) {
      ## negative values correspond to observations
      tmp[2L] <- o[-right]
    } else {
      ## positive values correspond to childcluster
      tmp[2L] <- p[right, 1L]
    }
    
    p[i, 1L] <- mean(tmp)
  }
  
  return(p)
}

.as.binary.matrix.hclust <- function(x) {
  nr <- as.integer(nrow(x$hc$merge))
  
  m <- matrix(0L, nrow=nr, ncol=nr+1L)
  
  for (i in seq_len(nr)) {
    left <- x$hc$merge[i, 1L]
    
    if (left < 0L) {
      ## negative values correspond to observations
      m[i, -left] <- 1L
    } else {
      ## positive values correspond to childcluster
      m[i, ] <- m[left, ]
    }
    
    right <- x$hc$merge[i, 2L]
    
    if (right < 0L) {
      ## negative values correspond to observations
      m[i, -right] <- 1L
    } else {
      ## positive values correspond to childcluster
      m[i, ] <- m[i,] | m[right, ]
    }
  }
  
  return(m)
}

.bootstrap <- function(x, fun, n=1000L) {
  fun <- match.fun(fun)
  
  origin <- .clust(x, fun=fun)
  
  v <- lapply(seq_len(n), function(y, origin, size, fun, nco) {
    current <- .clust(.resample(x, size=size), fun=fun)
    return(.calculateMatches(origin, current, nco))
  }, origin=origin, size=ncol(x), fun=fun, nco=ncol(origin))
  
  return(colSums(do.call(rbind, v))/n)
}

.bootlabels.hclust <- function(x, bootstrapValues, horiz=FALSE, ...) {
  p <- .text.coord.hclust(x)
  if (horiz) {
    p[, c(2,1)] <- p
  }
  labels <- sprintf("%.2f", bootstrapValues)
  text(p, labels=labels, ...)
  invisible(NULL)
}

############################
##### Custom Functions #####
############################

## Function for carrying out Hierarchical-DBSCAN ##
hierarchical_dbscan <- function(binary_data, distance_method, minPts, b, plot_hierarchy) {
  #Compute Distance Matrix#
  distances <- dist(binary_data[,2:(ncol(binary_data)-1)], method = distance_method)
  
  #hierarchical DBSCAN#
  clustMethod <- function(x) hdbscan(dist(x, method = distance_method), minPts = minPts)
  hierarchy <- clustMethod(x = binary_data[,2:(ncol(binary_data)-1)])
  
  #Bootstrapping for Cluster Stability#
  p_values <- .bootstrap(x = binary_data[,2:(ncol(binary_data)-1)], fun = clustMethod, n = b)
  
  #Plot#
  if (plot_hierarchy == TRUE) {
    plot(as.dendrogram(hierarchy$hc))
    .bootlabels.hclust(hierarchy$hc, p_values, col = "blue") 
  }
  
  return(list(hierarchy, distances)) #Outputs the hierarchy and distance matrix#
}


## Functions for Cutting HDBSCAN Hierarchy ##
# Perfroms a cut at a given eps #
.cut_tree <- function(hierachy, eps){
  return(unname(cutree(hierachy$hc, h=eps)))
} #Outputs a vector containing clustering assignments (e.g., 1,2,2,4.....)#

# Cuts hierarchy at 0.01 eps intervals # 
cut_tree_per_eps <- function(hierarchy, eps_range) { #eps_range = c(largest_eps, smallest_eps)#
  cuts_all <- lapply(seq(eps_range[1], eps_range[2], -0.01), function(x) {
    cut <- .cut_tree(hierachy = hierarchy, eps = x)
  })
  names(cuts_all) <- seq(eps_range[1], eps_range[2], -0.01)
  return(cuts_all)
} #Outputs named list of clustering assignments for all eps values#


## Functions for Determining Optimal Clustering Solutions via Silhouette Widths ##
# Function for bootstrapping (Sub-sampling with replacement, so that a sample can be included in the resultant dataset multiple times) the dataset #
.subset_dataset <- function(binary_data) {
  n <- sample(round(nrow(binary_data)/2):nrow(binary_data),1)
  subsampled_dataset <- binary_data[sample(nrow(binary_data), n),]
}

# Calculates the mean silhouette width for a given clustering solution #
.calculate_mean_sil_width <- function(classes, distances, plot_widths) { #plots_widths = TRUE/FALSE, plots graph displaying silhouette widths of all samples and clusters#
  #return 0 if all same class or all their own class#
  if (length(unique(classes)) == 1 | length(unique(classes)) == length(classes)) {
    return(0)
  } else { #else calculate mean sil width#
    sil <- silhouette(x = classes, distances)
    if (plot_widths == TRUE) { #Plot graph if plot_widths = TRUE#
      plot(sil)
    }
    return(mean(sil[,3])) #outputs mean silhouette width of all samples#
  }
}

# If enabled (see 'identify_optimal_eps_range' below), uses an additional HDBSCAN to select a group of clustering solutions with high average silhouette width #
.cluster_mean_sil_widths <- function(mean_widths, B, max_runs) {
  #clustering function#
  cluster_fun <- function(x,k) list(cluster = .cut_tree(hdbscan(x = dist(x, method = 'euclidean'), minPts = 2), eps = k/100))
  
  #bootstrapping to find optimal Eps no. via the gap statistic#
  optimal_all <- lapply(1:max_runs, function(x) {
    gap_stat <- clusGap(data.frame(mean_widths), FUN=cluster_fun, K.max= nrow(mean_widths)-1, B=B)
    optimal <- maxSE(f = gap_stat$Tab[, "gap"], SE.f = gap_stat$Tab[, "SE.sim"])
  })
  optimal_final <- as.numeric(names(sort(summary(as.factor(unlist(optimal_all))), decreasing=T)[1]))
  
  #getting clustering for optimal Eps#
  clustering <- unlist(cluster_fun(x = data.frame(mean_widths), k = optimal_final)) #Outputs #
}

# Plots the average silhouette widths of different clustering solutions against their eps value #
.plot_mean_sil_widths <- function(mean_sil_df) {
  cbPalette <- c('OPTIMAL' = 'red','SELECTED'= "#56B4E9",'UNSELECTED'='grey') #colour mapping for optimal and selected clustering solutions#
  
  plot <- ggplot(data = mean_sil_df, aes(x = Eps, y = Mean_Sil_Width, colour = Selected)) + geom_boxplot() +
    stat_summary(fun = "mean", geom = "point", colour = "purple", size = 2) +
    theme_classic() + scale_color_manual(values = cbPalette)
}

# Master function for calculating the average silhouette width for all clustering solutions and selecting the optimal clustering solutions # 
identify_optimal_eps_range <- function(binary_data, true_cuts, distance_method, eps_range, autoselect_levels, b) {
  #Run silhouette width calculations b times#
  mean_sil_widths_all <- bind_rows(lapply(1:b, function(x) {
    #subsample dataset#
    binary_subsampled <- .subset_dataset(binary_data)
    
    #Hierarchical-DBSCAN for bootstrapped dataset#
    hierarchy_subsampled <- hierarchical_dbscan(binary_data = binary_subsampled, distance_method = distance_method, minPts = 2, b = 1, plot_hierarchy = FALSE)
    #Get clustering solutions for all eps values#
    cuts_subsampled <- cut_tree_per_eps(hierarchy = hierarchy_subsampled[[1]], eps_range = eps_range)
    cuts_subsampled <- cuts_subsampled[names(cuts_subsampled) %in% names(true_cuts) == TRUE] #Filter to get clusterings at eps values matchng true dataset#
    
    #Calculating average eps for each cut#
    mean_sil_widths <- data.frame(Run = x, Eps = names(cuts_subsampled), Mean_Sil_Width = unlist(lapply(1:length(cuts_subsampled), function(x) {
      .calculate_mean_sil_width(classes = cuts_subsampled[[x]], distances = hierarchy_subsampled[[2]], plot_widths = FALSE)
    })), Selected = 'UNSELECTED')
  }))
  
  #Get means#
  mean_widths <- aggregate(mean_sil_widths_all$Mean_Sil_Width, list(mean_sil_widths_all$Eps), FUN=mean)
  mean_widths <- mean_widths[order(mean_widths[,1], decreasing = TRUE),]
  
  #Optimal Eps#
  mean_sil_widths_all[mean_sil_widths_all$Eps == mean_widths[mean_widths[,2] == max(mean_widths[,2]),1],4] <- 'OPTIMAL' #Optimal Eps#
  
  if (autoselect_levels == TRUE) { #Cluster average silhouette widths if Enabled#
    optimal <- .cluster_mean_sil_widths(mean_widths = data.frame(mean_widths[,2]), B = b/2, max_runs = 1)
    
    #get cluster containing highest silhouette widths#
    optimal_cluster <- unlist(optimal)[mean_widths[,2] == max(mean_widths[,2])]
    
    #Format for plotting#
    mean_sil_widths_all$Selected <- as.character(unlist(optimal))
    
    mean_sil_widths_all[mean_sil_widths_all$Selected != optimal_cluster,4] <- 'UNSELECTED' #Unselected Eps Values#
    mean_sil_widths_all[mean_sil_widths_all$Selected == optimal_cluster,4] <- 'SELECTED' #Selected Eps values#
    mean_sil_widths_all[mean_sil_widths_all$Eps == mean_widths[mean_widths[,2] == max(mean_widths[,2]),1],4] <- 'OPTIMAL' #Optimal Eps#
    
    
    #Filtering mean_widths to include only selected Eps values#
    selected_eps <- unique(mean_sil_widths_all[mean_sil_widths_all$Selected == 'SELECTED' | mean_sil_widths_all$Selected == 'OPTIMAL',2])
    mean_widths <- mean_widths[mean_widths[,1] %in% selected_eps,]
  }
  
  #return all mean silhouette widths#
  plot <- .plot_mean_sil_widths(mean_sil_df = mean_sil_widths_all)
  print(plot)
  
  colnames(mean_widths) <- c("Eps", "Mean_Sil_Width")
  
  if (autoselect_levels == TRUE) {
    return(mean_widths)
  } else {
    return(list(mean_widths, mean_sil_widths_all)) #Outputs average silhouette widths of ALL clustering solutions#
  }
}

# Allows user to manually select clustering solutions other than the optimal clustering solution #
manually_select_eps_range <- function(eps_true, eps_all, additional_eps_values) { #additional_eps_values = c(....)#
  #add additonal eps values#
  eps_all_new <- eps_all
  eps_all_new$Selected[eps_all_new$Eps %in% additional_eps_values] <- 'SELECTED' #Eps all#
  
  optimal_eps <- eps_true$Eps[eps_true$Mean_Sil_Width == max(eps_true$Mean_Sil_Width)]
  eps_true_new <- eps_true
  eps_true_new <- eps_true_new[eps_true_new$Eps == optimal_eps | eps_true_new$Eps %in% additional_eps_values,] #Eps True#
  
  #Plot#
  plot <- .plot_mean_sil_widths(mean_sil_df = eps_all_new)
  print(plot)
  
  return(eps_true_new)
}


## Functions for Isolating Relevant Clusters and Clustering Solutions ##
# Removes all unselected clustering solutions #
.get_relevant_treecuts <- function(optimal_eps_values, cuts_all) {
  cuts <- cuts_all[as.numeric(names(cuts_all)) %in% optimal_eps_values]
}

# Fills out the 'Class' column of the binary matrix with a clustering solution #
.add_classes <- function(binary_data, classes) {
  binary_with_classes <- binary_data
  binary_with_classes$Class <- classes
  return(binary_with_classes)
}

# Generates separate binary matrices for all clusters in a given clustering solution #
.isolate_clusters_per_eps <- function(binary_with_clusters) {
  #empty list#
  clusters_all <- list()
  
  #cycle through clusters#
  for (i in 1:max(unique(binary_with_clusters$Class))) {
    cluster <- binary_with_clusters[as.numeric(binary_with_clusters$Class) == i,(1:ncol(binary_with_clusters)-1)]
    clusters_all <- append(clusters_all, list(cluster))
  }
  return(clusters_all) #Returns list of binary matrices for each cluster in the clustering solution#
}

# Master function for producing a binary matrix for each selected clustering solution and individual binary matrices for each cluster in selected clustering solutions #  
isolate_clusters <- function(binary_data, optimal_eps_values, cuts_all) {
  #get optimal class assignments#
  optimal_clusterings <- .get_relevant_treecuts(optimal_eps_values = optimal_eps_values, cuts_all = cuts_all)
  
  #Fill Class attribute in binary matrices#
  binary_with_classes_all <- lapply(1:length(optimal_clusterings), function(x) {
    binary_with_classes <- .add_classes(binary_data = binary_data, classes = optimal_clusterings[[x]])
  })
  names(binary_with_classes_all) <- names(optimal_clusterings)
  
  #Isolate clusters at each relevant Eps#
  isolated_clusters_all <- list()
  
  for (i in 1:length(binary_with_classes_all)) {
    isolated_clusters <- .isolate_clusters_per_eps(binary_with_clusters = binary_with_classes_all[[i]])
    names <- lapply(1:length(isolated_clusters), function(y) {
      name <- paste0(names(binary_with_classes_all)[[i]]," - ",y)
    })
    names(isolated_clusters) <- names
    isolated_clusters_all <- append(isolated_clusters_all, isolated_clusters)
  }
  return(list(binary_with_classes_all, isolated_clusters_all))
}


## Function for plotting hierarchy of selected clusters ##
parent_clusters <- function(filtered_clusters) {
  #Duplicate to alter#
  clusters_nested <- list(name = 'All Samples', list())
  for (x in seq_along(names(filtered_clusters))) {
    clusters_nested[[2]] <- append(clusters_nested[[2]], list(list(name = names(filtered_clusters)[[x]])))
  }
  print(clusters_nested)
  
  #run from bottom to top#
  for (i in (length(filtered_clusters)):2) {
    #compare to above clusters from bottom to top#
    for (x in (i-1):1) {
      if (unique(unique(filtered_clusters[[i]][,1]) %in% filtered_clusters[[x]][,1]) == TRUE) {
        clusters_nested[[2]][[x]] <- append(clusters_nested[[2]][[x]], list(clusters_nested[[2]][[i]]))
        
        #get names#
        list_names <- list('name')
        for (y in 2:length(clusters_nested[[2]][[x]])) {
          list_names <- append(list_names, 'children')
        }
        
        names(clusters_nested[[2]][[x]]) <- list_names
        clusters_nested[[2]] <- clusters_nested[[2]][-i]
        break
      }
    }
  }
  return(clusters_nested[[2]]) #returns hierachy to be plotted#
}

##Functions for adding NEDMID biomarkers to NMDS (Optional)##
# Reads NEDMID Results from NEDMID Directory #
read_NEDMID_results <- function(main_dir) {
  #get folders for each eps value#
  dirs <- list.dirs(path = main_dir, full.names = FALSE, recursive = FALSE)
  dirs <- str_sort(dirs, numeric = TRUE, decreasing = TRUE)
  
  #Open folders sequentially#
  NEDMID_results_all <- lapply(dirs, function(x) {
    #Get csv files in folder#
    files <- list.files(path = paste0(main_dir,x), pattern = 'csv')
    #Remove 'Classifier' file#
    files <- files[-(length(files))]
    #Sort Numerically#
    files <- str_sort(files, numeric = TRUE)
    
    #Read files sequentially#
    NEDMID_results <- lapply(files, function(y) {
      path <- paste0(main_dir,x,'\\',y)
      results <- read.csv(path)
    })
    names(NEDMID_results) <- 1:length(files)
    return(NEDMID_results)
  })
  names(NEDMID_results_all) <- dirs
  return(NEDMID_results_all) #Outputs potential NEDMID biomarkers for selected clustering solutions#
}

# Filters potential biomarkers by a user-defined NodeGain threshold (0 is ideal) #
filter_NEDMID_Results <- function(raw_NEDMID, threshold) {
  #apply to all eps values#
  filtered_NEDMID_all <- lapply(raw_NEDMID, function(x) {
    #Apply to all clusters#
    filtered_NEDMID_per_eps <- lapply(seq_along(x), function(y) {
      #filter potential biomarkers by NodeGain threshold#
      filtered_NEDMID_per_cluster <- x[[y]][x[[y]]$NodeGain <= threshold,]
      #Check for cluster with 0 biomarkers#
      if (nrow(filtered_NEDMID_per_cluster > 0)) {
        #add cluster to biomarker#
        filtered_NEDMID_per_cluster <- cbind(filtered_NEDMID_per_cluster, Cluster = y)
      }
    })
    #Combine cluster#
    filtered_NEDMID_per_eps <- bind_rows(filtered_NEDMID_per_eps)
  })
  names(filtered_NEDMID_all) <- names(raw_NEDMID)
  return(filtered_NEDMID_all) #Returns ONLY potential biomarkers with a NodeGain below the threshold#
}

# Function for calculating the NMDS coordinates of NEDMID biomarkers with a NodeGain below a user-defined threshold #
.get_biomarkers_nmds_coords <- function(nmds, nmds_data, binary_with_clusters, NEDMID_biomarkers) {
  #get fit data#
  fit <- binary_with_clusters[,2:(ncol(binary_with_clusters)-1)] %>%
    mutate(across(everything(), as.character))
  fit <- envfit(nmds, fit, permutations = 999, na.rm = TRUE, p.max = 999)
  fit_coords <- as.data.frame(scores(fit, "factors"))
  row.names(fit_coords) <- sapply(str_remove_all(row.names(fit_coords),"X"), "[")
  
  #Round peak masses so can be compared with NEDMID data#
  rounded_peak_masses <- unlist(lapply(row.names(fit_coords), function(x) {
    peak <- as.numeric(x)
    rounded_peak <- round(x = peak, digits = 2)
  }))
  
  #Filter fit_coords by NEDMID#
  fit_coords <- fit_coords[rounded_peak_masses %in% NEDMID_biomarkers$Peak == TRUE,]
  
  #Remove NMDS point furthest away from cluster center for each biomarker#
  #centre of each cluster on NMDS#
  cluster_centroids <- aggregate(cbind(NMDS1, NMDS2) ~ Cluster, nmds_data, mean)
  sorting <- as.character(1:nrow(cluster_centroids))
  cluster_centroids <- cluster_centroids[order(factor(cluster_centroids$Cluster, levels = sorting)),]
  print(cluster_centroids)
  
  #filter rounded peak masses by NEDMID (as these are correctly formatted for comparison with NEDMID data)#
  rounded_peak_masses <- rounded_peak_masses[rounded_peak_masses %in% NEDMID_biomarkers$Peak == TRUE]
  
  #list to remove#
  remove <- unlist(lapply(seq(1, length(rounded_peak_masses), by = 2), function(x) {
    points <- c(x, x+1)
    
    #get row number of peak in NEDMID Data#
    row_n <- match(x = rounded_peak_masses[[x]], table = NEDMID_biomarkers$Peak)
    
    #get corresponding cluster#
    cluster <- NEDMID_biomarkers$Cluster[row_n]
    print(cluster)
    print(rounded_peak_masses[[x]])
    
    #distance to each point#
    dist1 <- sqrt(sum((cluster_centroids[cluster, c("NMDS1", "NMDS2")] - fit_coords[points[[1]], c("NMDS1", "NMDS2")])^2))
    dist2 <- sqrt(sum((cluster_centroids[cluster, c("NMDS1", "NMDS2")] - fit_coords[points[[2]], c("NMDS1", "NMDS2")])^2))
    print(dist1)
    print(dist2)
    
    ##return index matching point furthest away#
    if (dist1 < dist2) {
      return(points[[2]])
    } else {
      return(points[[1]])
    }
  }))
  
  #remove NMDS points#
  fit_coords <- fit_coords[-c(remove),]
  return(fit_coords) #Outputs the NMDS co-ordinates of biomarkers with NodeGain < threshold#
}

## Functions for producing NMDS plots for each selected clustering solution ##
# Calculates and returns the silhouette width of every sample in each selected clustering solution#
get_sil_individual <- function(cuts_selected, distances) {
  sil_all <- lapply(1:length(cuts_selected), function(x) {
    sil_per_eps <- silhouette(x = cuts_selected[[x]], distances)
    return(sil_per_eps[,3])
  })
}

# Calculates the best-fit NMDS co-ordinates for a given clustering solution # 
.get_NMDS_coordinates <- function(binary_with_clusters, distance_method, sil_widths, NEDMID_Data) { #method should match HDBSCAN method#
  #get data for NMDS plot#
  set.seed(123)
  nmds <- metaMDS(binary_with_clusters[,2:(ncol(binary_with_clusters)-1)], distance = distance_method, trymax = 200)
  nmds_data <- data.frame(Sample = binary_with_clusters[,1] ,scores(nmds)$sites)
  nmds_data <- cbind(nmds_data, Cluster = as.character(binary_with_clusters[,ncol(binary_with_clusters)]), Swidth = sil_widths)

  if (is.null(NEDMID_Data) == TRUE) {
    return(nmds_data) #Outputs dataframe with NMDS coordinates and silhouette widths of each sample#
    
  } else { #Get NMDS coodinates for the centres of NEDMID biomarkers#
    biomarkers_coords <- .get_biomarkers_nmds_coords(nmds = nmds, nmds_data = nmds_data, binary_with_clusters = binary_with_clusters, NEDMID_biomarkers = NEDMID_Data)
    return(list(nmds_data, biomarkers_coords)) #Outputs NMDS coodinates of samples as well as selected NEDMID biomarkers#
  }
}

# Produces NMDS plot for a given clustering colution#
.plot_NMDS <- function(nmds, title, NEDMID_Data) {
  cbPalette <-  c("#1D91C0", "#67001F", "#CB181D", "#78C679", "#F46D43", 
                  "#DF65B0", "#ffd724", "#003C30", "#063970", "#6A51A3", 
                  "grey", "#FD8D3C", "#000000", "blue", "green", "purple","red","orange","yellow", "cyan")
  
  plot <- ggplot(data = nmds, aes(x = NMDS1, y = NMDS2, colour = Cluster, fill = Cluster)) + geom_point(size = normalize(nmds$Swidth, method = "range", range = c(1.5,4.5))) +
    stat_ellipse(geom = 'polygon', alpha = 0.4) + 
    theme_classic() + scale_colour_manual(values=cbPalette) + scale_fill_manual(values=cbPalette) + 
    ggtitle(title) + theme(plot.title = element_text(hjust = 0.5, size = 14))
  
  if (is.null(NEDMID_Data) ==  FALSE) { #Add NEDMID biomarkers if present#
    plot <- plot + geom_point(inherit.aes = FALSE, data = NEDMID_Data, aes(x = NMDS1, y = NMDS2), shape = "diamond", size = 4, alpha = 0.6, colour = "navy")
  }
  return(plot)
}

# Master function for producing NMDS plots for each selected clustering solution #
plot_NMDS_all <- function(binary_with_clusters_all, distance_method, sil_widths, NEDMID_Data) {
  #get coordinates for all levels#
  nmds_coords_all <- lapply(1:length(binary_with_clusters_all), function(x) {
    nmds <- .get_NMDS_coordinates(binary_with_clusters = binary_with_clusters_all[[x]], distance_method = distance_method, sil_widths = sil_widths[[x]], NEDMID_Data = NEDMID_Data[[x]])
    })
  names(nmds_coords_all) <- names(binary_with_clusters_all)
  
  #Separate sample and biomarker co-ords#
  if (is.null(NEDMID_Data) == TRUE) { #If not including NEDMID biomarkers#
    sample_coords <- nmds_coords_all
    biomarker_coords <- NULL
  } else { #if including NEDMID biomarkers#
    sample_coords <- lapply(1:length(nmds_coords_all), function(x) {return(nmds_coords_all[[x]][[1]])})
    biomarker_coords <-  lapply(1:length(nmds_coords_all), function(x) {return(nmds_coords_all[[x]][[2]])})
  }
  
  #NMDS Plots#
  plots_all <- lapply(1:length(nmds_coords_all), function(x) {
    plot <- .plot_NMDS(nmds = sample_coords[[x]], title = paste0('Eps = ', names(binary_with_clusters_all)[[x]]), NEDMID_Data = biomarker_coords[[x]])
    print(plot)
  })
  return(nmds_coords_all) #Outputs NMDS data (same as outputted by 'get_NMDS_coordinates' function) for each selected clustering solution#
}

## Functions for removing samples with low peak counts over 2000 m/z ##
# Identifies samples with anomalously low peak counts over 2000 m/z in a given cluster #
.identify_low_peaks_over_2000 <- function(cluster, threshold) {
  #get cols over 2000#
  cols_over_2000 <- colnames(cluster)[which(as.numeric(colnames(cluster)) > 2000)]
  first_col <- which(colnames(cluster) == cols_over_2000[1])
  
  #Calculating no of peaks > 2000#
  cluster_with_counts <- cbind(cluster, Peaks_Over_2000 = rowSums(cluster[,first_col:ncol(cluster)]))
  
  #Identify samples below lower bound#
  lower_bound <- quantile(cluster_with_counts$Peaks_Over_2000, threshold)
  samples_to_remove <- cluster_with_counts[cluster_with_counts$Peaks_Over_2000 < lower_bound,1]
}

# Master function for removing samples with an anomalously low number of peaks over 2000 m/z any selected clusters #
identify_low_peaks_over_2000_all <- function(binary_data, isolated_clusters, threshold) {
  samples_to_remove <- unname(unlist(lapply(isolated_clusters, function(x) {
    .identify_low_peaks_over_2000(cluster = x, threshold = threshold)
  })))
  
  binary_new <- binary_data[!binary_data[,1] %in% samples_to_remove,]
}

## Functions for Saving Clustering Data##
# Saves mzXML files into folders for each selected cluster for viewing in Mmass #
save_cluster_mzXML <- function(filtered_clusters, directory, folder_name) {
  #Create Directory if needed#
  if (file.exists(paste0(directory,folder_name))){
    setwd(paste0(directory,folder_name))
  } else {
    dir.create(paste0(directory,folder_name))
    setwd(paste0(directory,folder_name))
  }
  #Apply to all clusters#
  lapply(1:length(filtered_clusters), function(x) {
    #get directories of mzXML files#
    directories <- filtered_clusters[[x]][,1]
    
    #Create folder for each cluster#
    if (file.exists(paste0(directory,folder_name,"\\",names(filtered_clusters)[[x]]))){
      setwd(paste0(directory,folder_name,"\\",names(filtered_clusters)[[x]]))
    } else {
      dir.create(paste0(directory,folder_name,"\\",names(filtered_clusters)[[x]]))
      setwd(paste0(directory,folder_name,"\\",names(filtered_clusters)[[x]]))
    }
    #copy files into new folder#
    for (y in 1:length(directories)) {
      file.copy(from = directories[y], to = paste0(directory,folder_name,"\\",names(filtered_clusters)[[x]]), overwrite = TRUE)
    }
  })
}

# Saves binary matrices for each selected cluster #
save_matrices_with_clusters <- function(matrices_list, directory) {
  #apply to all matrices#
  lapply(seq_along(matrices_list), function(x) {
    matrix <- matrices_list[[x]]
    write.csv(x = matrix, file = paste0(directory,names(matrices_list)[[x]],".csv"), row.names = FALSE)
  })
}

########## The Following Functions are Only Needed if comparing Clustering Solutions to Real Sample Identities ##########
# gets identities of samples from data structure (see running code for correct formatting) #
get_sample_identites <- function(sample_identities_directory, binary_matrix) {
  #get unique sample identities#
  unique_identities <- list.dirs(path = sample_identities_directory, full.names = FALSE, recursive = FALSE)
  
  #Apply to all Samples#
  identities_all <- lapply(binary_matrix[,1], function(x) {
    #Apply to all unique identities#
    for (i in unique_identities) {
      #check for match#
      if (grepl(i, x)) {
        #return identity then break#
        return(i)
        break
      }
    }
  })
  return(identities_all)
}

## Modified Plotting Functions for NMDS ##
.get_NMDS_coordinates_with_identities <- function(binary_with_clusters, distance_method, sil_widths, NEDMID_Data, real_identities) { #method should match HDBSCAN method#
  #get data for NMDS plot#
  set.seed(123)
  nmds <- metaMDS(binary_with_clusters[,2:(ncol(binary_with_clusters)-1)], distance = distance_method, trymax = 200)
  nmds_data <- data.frame(Sample = binary_with_clusters[,1] ,scores(nmds)$sites)
  nmds_data <- cbind(nmds_data, Cluster = as.character(binary_with_clusters[,ncol(binary_with_clusters)]), Swidth = sil_widths, Class = unlist(real_identities))

  if (is.null(NEDMID_Data) == TRUE) {
    return(nmds_data) #Outputs dataframe with NMDS coordinates and silhouette widths of each sample#
    
  } else { #Get NMDS coodinates for the centres of NEDMID biomarkers#
    biomarkers_coords <- get_biomarkers_nmds_coords(nmds = nmds, nmds_data = nmds_data, binary_with_clusters = binary_with_clusters, NEDMID_biomarkers = NEDMID_Data)
    return(list(nmds_data, biomarkers_coords)) #Outputs NMDS coodinates of samples as well as selected NEDMID biomarkers#
  }
}

# Plots NMDS with real identity as a shape axis#
.plot_NMDS_real_identities <- function(nmds, title, NEDMID_Data, real_identities) {
  cbPalette <-  c("#1D91C0", "#67001F", "#CB181D", "#78C679", "#F46D43", 
                  "#DF65B0", "#ffd724", "#003C30", "#063970", "#6A51A3", 
                  "grey", "#FD8D3C", "#000000", "blue", "green", "purple","red","orange","yellow", "cyan")
  
  plot <- ggplot(data = nmds, aes(x = NMDS1, y = NMDS2, colour = Cluster, fill = Cluster)) + geom_point(aes(shape = Class), size = normalize(nmds$Swidth, method = "range", range = c(1.5,4.5))) +
    stat_ellipse(geom = 'polygon', alpha = 0.4) + 
    theme_classic() + scale_colour_manual(values=cbPalette) + scale_fill_manual(values=cbPalette) + 
    scale_shape_manual(values = c(1:length(unique(real_identities)))) +
    ggtitle(title) + theme(plot.title = element_text(hjust = 0.5, size = 14))
  
  if (is.null(NEDMID_Data) ==  FALSE) { #Add NEDMID biomarkers if present#
    plot <- plot + geom_point(inherit.aes = FALSE, data = NEDMID_Data, aes(x = NMDS1, y = NMDS2), shape = "diamond", size = 4, alpha = 0.6, colour = "navy")
  }
  return(plot)
}

# Master function for NMDS plots with real identities #
plot_NMDS_all_real_identities <- function(binary_with_clusters_all, distance_method, sil_widths, NEDMID_Data, real_identities) {
  #get coordinates for all levels#
  nmds_coords_all <- lapply(1:length(binary_with_clusters_all), function(x) {
    nmds <- .get_NMDS_coordinates_with_identities(binary_with_clusters = binary_with_clusters_all[[x]], distance_method = distance_method, sil_widths = sil_widths[[x]], NEDMID_Data = NEDMID_Data[[x]], real_identities = real_identities)
  })
  names(nmds_coords_all) <- names(binary_with_clusters_all)
  
  #Separate sample and biomarker co-ords#
  if (is.null(NEDMID_Data) == TRUE) { #If not including NEDMID biomarkers#
    sample_coords <- nmds_coords_all
    biomarker_coords <- NULL
  } else { #if including NEDMID biomarkers#
    sample_coords <- lapply(1:length(nmds_coords_all), function(x) {return(nmds_coords_all[[x]][[1]])})
    biomarker_coords <-  lapply(1:length(nmds_coords_all), function(x) {return(nmds_coords_all[[x]][[2]])})
  }
  
  #NMDS Plots#
  plots_all <- lapply(1:length(nmds_coords_all), function(x) {
    plot <- .plot_NMDS_real_identities(nmds = sample_coords[[x]], title = paste0('Eps = ', names(binary_with_clusters_all)[[x]]), NEDMID_Data = biomarker_coords[[x]], real_identities = unlist(real_identities))
    print(plot)
  })
  return(nmds_coords_all) #Outputs NMDS data (same as outputted by 'get_NMDS_coordinates' function) for each selected clustering solution#
}


## Functions for Plotting a detailed Hierarchy with real classes as a colour variable ##
# Plots hierarchy for a given clustering solution#
.hierarchy_with_real_classes <- function(hierarchy, real_classes, cut, cut_name) {
  #Convert hc to dendogram object#
  dend_obj <- as.dendrogram(hierarchy$hc)
  
  #Colour-Blind Pallet#
  cbPalette <-  c("#1D91C0", "#67001F", "#CB181D", "#78C679", "#F46D43", 
                  "#DF65B0", "#ffd724", "#003C30", "#063970", "#6A51A3", 
                  "grey", "#FD8D3C", "#000000", "blue", "green", "purple","red","orange","yellow", "cyan")
  
  #Colour Mapping for clusters#
  cut_ordered <- cut[order.dendrogram(dend_obj)]
  dend_obj <- color_branches(dend_obj, clusters = cut_ordered, col = cbPalette)
  
  #Labeling of samples by real class#
  real_classes_ordered <- unlist(real_classes)[order.dendrogram(dend_obj)]
  labels(dend_obj) <- unlist(real_classes_ordered)
  
  #Plot Hierarchy#
  dend_obj %>% plot(main=paste0("Eps = ", cut_name))
}

# Plots hierarchies for all selected clustering solutions #
hierarchy_with_real_classes_all <- function(hierarchy, real_classes, cuts, cut_selection) {
  cuts_new <- Cuts[names(Cuts) %in% cut_selection == TRUE]

  lapply(1:length(cuts), function(x) {
    .hierarchy_with_real_classes(hierarchy = hierarchy, real_classes = real_classes, cut = cuts_new[[x]], cut_name = names(cuts_new)[[x]])
  })
}


## Function for calculating 'variation of information' (see Meila. 2007) ## (Not necessarily ideal as only compares to single-level biological groupings (i.e., clusters that represent a higher-level taxon will score a poor (high) score)) 
variation_of_information <- function(cuts, real_classes, cut_selection) {
  #Filter Cuts by selection#
  cuts_new <- Cuts[names(Cuts) %in% cut_selection == TRUE]
  
  #Apply to all clustering solutions#
  VI_all <- lapply(cuts_new, function(x) {
    VI <- vi.dist(x, unlist(real_classes), parts = TRUE)
  })
  names(VI_all) <- names(cuts_new)
  return(VI_all) #Outputs VI distance of all clustering solutions to real_classes#
}


## Functions for comparing individual clusters to real classes ##
# Creates a binary matrix for each real class #
.separate_real_classes <- function(binary_data, real_classes) {
  # Apply to all real classes #
  taxa_all <- lapply(unique(real_classes), function(x) {
    taxon <- binary_data[unlist(real_classes) == x,]
  })
  names(taxa_all) <- unique(real_classes)
  return(taxa_all)
}

# Merges classes into higher-level taxa #
.additional_real_classes <- function(binary_data, new_taxa_list, real_classes) { #format as list("additional_taxon1" <- c("existing_class1", "existing_class2"), "additional_taxon2" = c("existing_class3", "existing_class4")...)# #Existing classes can be part of multiple additional taxa#
  
  #apply to all additional taxon#
  taxa_all <- lapply(new_taxa_list, function(x) {
    taxon <- binary_data[unlist(real_classes) %in% unlist(x) == TRUE,]
  })
  names(taxa_all) <- names(new_taxa_list)
  return(taxa_all)
}

# Calculates the Jaccards distance between a given cluster all classes #
.cluster_vs_real_classes <- function(binary_data, isolated_cluster, isolated_classes) {
  #Create binary dataframe for presence of sample in class/cluster#
  binary_samples <- data.frame(matrix(ncol = nrow(binary_data), nrow = length(isolated_classes)+1))
  colnames(binary_samples) <- binary_data[,1]
  
  #For all samples#
  for (i in 1:ncol(binary_samples)) {
    #Check for sample in cluster#
    if (colnames(binary_samples)[[i]] %in% isolated_cluster[,1] == TRUE) { #1 if present#
      binary_samples[1,i] <- 1
    } else { #O if not#
      binary_samples[1,i] <- 0
    }
    
    #For all classes#
    for (x in 1:length(isolated_classes)) {
      #Check for sample in class#
      if (colnames(binary_samples)[[i]] %in% isolated_classes[[x]][,1] == TRUE) { #1 if present#
        binary_samples[x+1,i] <- 1
      } else { #O if not#
        binary_samples[x+1,i] <- 0
      }
    }
  }
  #Compute Distance Matrix#
  dist_matrix <- as.matrix(dist(x = binary_samples, method = "binary"))
  #Remove class - class distances#
  dist_matrix <- dist_matrix[2:nrow(dist_matrix),1]
  names(dist_matrix) <- names(isolated_classes)
  
  best_match <- dist_matrix[which(dist_matrix == min(dist_matrix))]
}

# Master function for comparison of clusters to real taxa #
compare_cluster_to_real_classes <- function(binary_data, real_classes, isolated_clusters, new_taxa_list) { #set new_taxa_list to NULL if not adding taxa#
  #Isolate binary matrices for existing taxa#
  isolated_classes <- .separate_real_classes(binary_data = binary_data, real_classes = real_classes)
  
  #Get binary matrices for additional taxa#
  if (is.null(new_taxa_list) == FALSE) {
    additional_classes <- .additional_real_classes(binary_data = binary_data, new_taxa_list = new_taxa_list, real_classes = real_classes)
    isolated_classes <- c(isolated_classes, additional_classes)
  }
  
  #Compare all clusters to all classes#
  best_fit_class_all <- lapply(isolated_clusters, function(x) {
    .cluster_vs_real_classes(binary_data = binary_data, isolated_cluster = x, isolated_classes = isolated_classes)
  })
  names(best_fit_class_all) <- names(isolated_clusters)
  return(best_fit_class_all) #Outputs the best-match real class and the Jaccard's for each cluster, as well as the Jaccard's distance between the two (0 = perfect match)#
}

 
######################################################
#################### Running Code #################### 
######################################################

##########################################
##### Part 1: Clustering of Raw Data #####
##########################################

## Read in Binary Matrix (generated with Andy's data preparation script) ##
setwd('...') #change to directory of binary matrix#
binary_data <- read.csv(".csv")
names(binary_data)<-sapply(str_remove_all(colnames(binary_data),"X"),"[") #remove "X" from column names (check to see if needed)#

## Carry Out Hierarchical DBSCAN ##
hierarchy <- hierarchical_dbscan(binary_data = binary_data, distance_method = "binary", minPts = 2, b = 1000, plot_hierarchy = TRUE)

## Get all Unique Clustering Solutions ##
Cuts <- cut_tree_per_eps(hierarchy = hierarchy[[1]], eps_range = c(1,0)) #Get clustering solutions for all eps values#
Cuts <- Cuts[!duplicated(Cuts)] #Filter out identical clustering solutions# 

## Identify/Select Optimal Clustering Solutions ##
Optimal_Eps <- identify_optimal_eps_range(binary_data = binary_data, true_cuts = Cuts, distance_method = "binary", eps_range = c(1,0), autoselect_levels = FALSE, b = 1000) #autoselect_levels = TRUE for automatic selection of clustering solutions# 
View(Optimal_Eps[[1]])
Optimal_Eps <- manually_select_eps_range(eps_true = Optimal_Eps[[1]], eps_all = Optimal_Eps[[2]], additional_eps_values = c(0.59,0.53)) #Manual Seection, ONLY RUN if autoselect_levels = FALSE#


## Isolating Individual Clusters for Selected Clustering Solutions (Also outputs an overall bniary matrix for each clustering solution) ##
Isolated_Clusters <- isolate_clusters(binary_data = binary_data, optimal_eps_values = Optimal_Eps[,1], cuts_all = Cuts)
Isolated_Clusters[[2]] <- Isolated_Clusters[[2]][!duplicated(Isolated_Clusters[[2]])] #Filter out clusters that don't change in subsequent clustering solutions#

## Plotting Hierachy of Selected Clusters ##
Parented_Clusters <- parent_clusters(filtered_clusters = Isolated_Clusters[[2]])
plot(FromListSimple(Parented_Clusters, nodeName = 'All Samples'))

## Calculation of Silhouette Widths for Each Sample in Selected Clustering Solutions ##
sil_widths <- get_sil_individual(cuts_selected = Cuts[names(Cuts) %in% names(Isolated_Clusters[[1]])], distances = hierarchy[[2]])

## NMDS Plots for Each Selected Clustering Solution ##
NMDS_Data <- plot_NMDS_all(binary_with_clusters_all = Isolated_Clusters[[1]], distance_method = 'jaccard', sil_widths = sil_widths, NEDMID_Data = NULL)

## Removing samples with anomalously low peak counts > 2000 m/z ##
binary_data <- identify_low_peaks_over_2000_all(binary_data = binary_data, isolated_clusters = Isolated_Clusters[[2]], threshold = 0.1) #threshold should be set to 0.1 (samples with peak counts < 10th percentile within a cluster)#

## Saving of mzXLM files into clusters for viewing in Mmass ##
save_cluster_mzXML(filtered_clusters = Isolated_Clusters[[2]], directory = '...', folder_name = '...')


#################################################
##### Part 2: Addition of NEDMID Biomarkers #####
#################################################

## Saving Binary Matrices with Cluster Assignments for Each Selected Clustering Solution##
save_matrices_with_clusters(matrices_list = Isolated_Clusters[[1]], directory = "...") #Directory for storing binary matrices#

## Now Run Each Binary Matrix through 'MarkerID.jar', Saving Results into Folders Named with each Clustering Solution's Eps-Value ##
## e.g., NEDMID_Results -> 0.52 -> supplementary ##
##                              -> 1.csv         ##
##                              -> 2.csv         ##
##                              -> 3.csv         ##
##                                               ##
##                      -> 0.57 -> supplementary ##
##                              -> 1.csv         ##
##                              -> 2.csv         ##

## Reading NEDMID Biomarker Results ##
Raw_NEDMID <- read_NEDMID_results(main_dir = "...") #Directory to folder containing NEDMID results, structures as above# 

## Filtering Biomarkers by NodeGain Threshold ##
Filtered_NEDMID <- filter_NEDMID_Results(raw_NEDMID = Raw_NEDMID, threshold = 0) #Usually, threshold = 0#

## NMDS Plots with NEDMID Biomarker Results ##
NMDS_Data <- plot_NMDS_all(binary_with_clusters_all = Isolated_Clusters[[1]], distance_method = 'jaccard', sil_widths = sil_widths, NEDMID_Data = Filtered_NEDMID)


########################################################################
##### Part 3 (If Applicable): Comparison to Real Sample Identities #####
########################################################################

## Firstly, Ensure your mzXML files are sorted into folders for each taxa/classification ##
## e.g., Raw_mzXML -> Bovine -> O_C12.mzXML ##
##                           -> O_D14.mzXML ##
##                                          ##
##                 -> Cervid -> O_C10.mzXML ##

## Reading Real Sample Identities ##
real_classes <- get_sample_identites(sample_identities_directory = "...", binary_matrix = binary_data)

## NMDS Plots with Real Identities ##
NMDS_Data <- plot_NMDS_all_real_identities(binary_with_clusters_all = Isolated_Clusters[[1]], distance_method = 'jaccard', sil_widths = sil_widths, NEDMID_Data = NULL, real_identities = real_classes)

## Plotting of Hierarchy with Real Classes ##
hierarchy_with_real_classes_all(hierarchy = hierarchy[[1]], real_classes = real_classes, cuts = Cuts, cut_selection = names(Isolated_Clusters[[1]]))

## Variation Index Distance Calculations ##
VI_Summary <- variation_of_information(cuts = Cuts, real_classes = real_classes, cut_selection = names(Isolated_Clusters[[1]]))

## Per-Cluster Jaccard's Distances (0 = perfect match between cluster and real class) ##
Jaccards_Summary <- compare_cluster_to_real_classes(binary_data = binary_data, real_classes = real_classes, isolated_clusters = Isolated_Clusters[[2]], new_taxa_list = list("Cervidae" = c("Cervid", "Rangifer")))

## Saving Jaccards Summary ##
write.csv(x = data.frame(Cluster = names(Jaccards_Summary), Jaccards_to_real_class = unlist(Jaccards_Summary)), file = ".csv")


