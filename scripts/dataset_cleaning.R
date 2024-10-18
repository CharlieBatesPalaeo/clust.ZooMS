####Functions####
remove_samples <- function(binary_data, remove_list) {
  binary_new <- binary_data
  for (i in 1:length(remove_list)) {
    binary_new <- binary_new[!grepl(remove_list[[i]], binary_new[,1], fixed = TRUE),]
  }
  return(binary_new)
}

remove_low_peak_count_samples <- function(binary_data, cut_off) {
  #get all peak counts#
  peak_counts <- lapply(1:nrow(binary_data), function(x) {
    peak_count <- sum(binary_data[x,2:(ncol(binary_data)-1)])
  })
  binary_data <- cbind(binary_data, Peak_No = unlist(peak_counts))
  
  #Get Mean Peak Count#
  av_peak_count <- mean(unlist(peak_counts))
  
  #Get cut_off point#
  min_allowed_peak_count <- av_peak_count*cut_off
  
  #Remove Samples#
  binary_data <- binary_data[binary_data$Peak_No > min_allowed_peak_count,]
  return(binary_data[,1:(ncol(binary_data)-1)])
}

remove_ubiquitous_peaks <- function(binary_data) {
  #get list of ubiquitous peaks#
  ubiquitous <- lapply(2:(ncol(binary_data)-1), function(x) {
    if (length(unique(binary_data[,x])) == 1) {
      return(colnames(binary_data)[x])
    }
  })
  print(ubiquitous)
  #Remove NULL Values#
  ubiquitous <- ubiquitous[!sapply(ubiquitous, is.null)]
  
  #Remove Ubiquitous Peaks#
  binary_new <- binary_data[,!(names(binary_data) %in% ubiquitous)]
}

export_binary <- function(binary_data, destination, filetype, dataset_name) {
  desintation <- destination
  filetype <- filetype
  
  filestring<-paste(destination,"\\",dataset_name,'_cleaned',filetype,sep='')
  write.csv(binary_data,filestring, row.names=FALSE)
}

####Running Code####
##Reading Data##
setwd('')
binary_data <- read.csv('....csv')
names(binary_data)<-sapply(str_remove_all(colnames(binary_data),"X"),"[")

#Removing samples with too few peaks#
binary_cleaned <- remove_low_peak_count_samples(binary_data = binary_data, cut_off = 0.6) #cut_off usually 0.6 (samples with <60% of mean peak count are removed)#

#Removing ubiquitous peaks from the dataset#
binary_cleaned <- remove_ubiquitous_peaks(binary_data = binary_cleaned)

#Removing samples by manual selection#
binary_cleaned <- remove_samples(binary_data = binary_data, remove_list = list(''))

#Exporting cleaned binary matrix#
export_binary(binary_data = binary_cleaned, destination = '...', filetype = '.csv', dataset_name = '...')