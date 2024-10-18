####Packages####
library(cluster)
library(mclust)
library(dplyr)
library(plyr)
library(permute)
library(vegan)
library("stringr")
library("MALDIquantForeign")
library("MALDIquant")

#############################################################
#         SET FUNCTIONS                                     #
#Some of my own design, some muxins                         #
#monoisotopic- only use as written, dont play around        #
#ViewSpectra-my design- view multiple spectra from mass list#
#           using the first number (second number is 0), or #
#           view any single spectra by putting its number   #
#           in the second slot                              #
#confirmIsotopes-after relativeIntensity, use original peaks#
#               from MALDIQuant detectPeaks to find true    #
#               isotopes                                    #
#relativeIntensity-self explanatory                         #
#trimSpectra-set cutoff for min/max mass detection range    #
#############################################################


monoisotopic <- function(x, y, size=3L:10L, ...) {
  if (length(x) && length(x) == length(y)) {
    pattern <- lapply(sort.int(size, decreasing=TRUE),
                      function(s).monoisotopicPattern(x=x, y=y, size=s, ...))
    upattern <- .unlist(pattern)
    upattern[duplicated(upattern)] <- NA_real_
    upattern <- relist(upattern, pattern)
    sort.int(.unlist(lapply(upattern,
                            function(p)p[1L, !is.na(colSums(p))])))
  }
  else {
    double()
  }
}


viewSpectra<-function(spectraList,x,y){
  if(y>0){
    plot (spectraList [[y]] @mass, spectraList [[y]] @intensity, type ="n", , xlab="Mass", ylab="Intensity")
    lines (spectraList [[y]] @mass, spectraList [[y]] @intensity, type="l", col= "red" )

  }
  if(y==0){
    n <- c(1:x)
    l <- length (spectraList)
    plot (spectraList [[1]] @mass, spectraList [[1]] @intensity, type ="n", , xlab="Mass", ylab="Intensity")
    for (i in 1:x) {lines (spectraList [[i]] @mass, spectraList [[i]] @intensity, type="l", col= rainbow (l) [i] )}
  }

}

confirmIsotopes<-function(relativeMono,originalPeakList, dcmlPlcs,tolerance){
  for (i in 1:length(relativeMono)){
    MassList<-lapply(relativeMono[[i]]@mass,round,digits=dcmlPlcs)
    CheckList<-lapply(originalPeakList[[i]]@mass,round,digits=dcmlPlcs)
    if (length(MassList)>0){
      for (p in 1:length(MassList)){
        Mass<-MassList[[p]][1]
        CheckMax<-Mass-tolerance
        CheckMin<-Mass-tolerance
        y=0;
        actual=0;
        for(x in 1:length(CheckList)){
          if(x>CheckMin&&x<CheckMax){y=y+1}
        }
      }
      if(y>0){relativeMono[[i]]@mass[p]<-actual}
      else{relativeMono[[i]]@mass[p]<-Mass}

    }

  }
  return(relativeMono)
}

trimSpectra <- function(msList, minBound, maxBound) {
  #Apply to all Samples#
  newList <- lapply(1:length(msList), function(x) {
    #Get mass values to remove#
    remove <- msList[[x]]@mass[msList[[x]]@mass < minBound | msList[[x]]@mass > maxBound]
    print(remove)

    #Create New Spectra with #
    trimmedSpectra <- msList[[x]][!msList[[x]]@mass %in% remove]
    return(trimmedSpectra)
  })
  return(newList)
}

relativeIntensity<- function(x){
  intensity (x)<-intensity (x)/ max(intensity(x))
  return(x)
}


#############################################################
#         READING IN DATA                                   #
# Preferably in mzXML format- if raw data, change the method#
# 'importMzXML' to 'importBrukerFlex'. Be warned, this will #
# mess up your file retrieval/ID later                      #
#############################################################

####Location of mzXML files
fileLocation = "..."

######IF MATRIX ALREADSY PREPPED, INPUT FILEPATH IN read.csv METHOD BELOW##################
#dataset=read.csv("D://ZooMS_ML//PinHole//Sols_Sorted//Fam//pinhole_fam_dataset_100822.csv")

####Destination for CSV matrix file
destination<-"..."

####Include folder containing averagine table for monoisotopic method- RUN ALL
include_dir ="...\\Hierachical_Clustering_For_ZooMS\\include"
lapply(list.files(include_dir, pattern="^.*\\.R$", full.names=TRUE), source)
load(file.path(include_dir,"\\averagineTable.RData"))

####Run both of these to read in mzXML files and create back up
#### to avoid having to start from scratch
Data1<-importMzXml(fileLocation)
DataSafe<-Data1

####Extract info from the metadata
nn<- length(Data1)
DataNames<- data.frame(0,0)
for (i in 1:nn){DataNames[i,]<-Data1[[i]]@metaData[["file"]]}
ClassNames<- data.frame(0,0)
for (i in 1:nn){
  title<-strsplit(Data1[[i]]@metaData[["file"]],"\\\\")
  title<-as.list(title[[1]])
  identifier<-length(title)
  ID<-identifier-1
  class<-title[[length(title)-4]]
  class<-"Unknown"
  ClassNames[i,]<-class
  full<-paste(class,"_",title[[3]],"_",i,sep="")
}

#############################################################
#         PROCESSING SPECTRA PART 1-RAW TO PEAK DETECTION   #
# These methods and variables work for me, but can be       #
#tweaked if neccessary. Use plot function to visualise(opt) #
# Any spectra can be chosen to visualise                    #
#############################################################

######## Square root transformation
Data1<-transformIntensity(Data1, method="sqrt")
plot(Data1[[10]])
######## Smooth Data
####from here just remove additional arguments
####for 'clean matrix' (default settings used)- NOT RECOMMENDED
Data1 <- smoothIntensity (Data1,method="SavitzkyGolay",halfWindowSize=10)
plot(Data1[[10]])

############## Baseline Data  #####################
####Estimate for A1 first (should be calibrant) and visualise (runn all three lines)
####Should show that it is working fine before actually executing removeBasline command
baseline=estimateBaseline(Data1[[1]],method="SNIP",iterations=100)
plot(Data1[[10]])
lines(baseline,col="red",lwd=2)

Data1 <- removeBaseline(Data1, method="SNIP",iterations=100)
plot(Data1[[10]])



############## Align Spectra and Detect Peaks #########################
####Best to just not mess about with these lines- plotting optional
Data1<-calibrateIntensity(Data1,method="TIC")
plot(Data1[[10]])
Data1 <-alignSpectra(Data1, halfWindowSize = 20,SNR=2,tolerance=0.002,warpingMethod = "lowess")
plot(Data1[[10]])

####Visualise noise using any spectra
####First lines command plots basic SNR of 1- after that change the number
#### after the '*' to visualise different SNR values before detecting peaks
noise <- estimateNoise(Data1[[10]])
plot(Data1[[10]])
lines(noise, col="red")
lines(noise[,1], noise[, 2]*5, col="blue")


####Detect peaks using  SNR determined above
Data1Peaks<-detectPeaks(Data1,method="MAD",halfWindowSize=20,SNR=4)
plot(Data1Peaks[[10]])


####Monoisotopic peaks and relative intensity commands SHOULD NOT BE TOUCHED
monoPeaks<-monoisotopic(Data1Peaks,chargeState=1.3, tolerance=1,intensityTolerance=1.0,referenceTable=averagineTable)
plot(monoPeaks[[10]])
relativeMonoPeaks <-lapply(monoPeaks, relativeIntensity)
plot(relativeMonoPeaks[[10]])


####Check for '-1 peak'
confirmedMono<-confirmIsotopes(relativeMonoPeaks,Data1Peaks,2,1.1)
plot(confirmedMono[[10]])

####Set upper and lower bounds to view a specific mass range (normally 800-3200)
trimmedMono<-trimSpectra(confirmedMono,800,3200)
plot(trimmedMono[[10]])
plot(trimmedMono[[6]])
plot(trimmedMono[[17]])

#############################################################
#         PROCESSING SPECTRA PART 2-MATRIX GENERATION       #
#############################################################

####Peak binning- relaxed allows peaks from same spectra to be binned together
Data2<-binPeaks(trimmedMono,tolerance=0.003,method="relaxed")
plot(Data2[[10]])

####Quality control step- remove false positives by setting a minimum
#### occurence level for peak inclusion. Be warned, this can exclude important
#### peaks if you're not careful
Data2<-filterPeaks(Data2,minFrequency = 0.025)
plot(Data2[[10]])
plot(Data2[[80]])
plot(Data2[[81]])
plot(Data2[[82]])
plot(Data2[[83]])
plot(Data2[[84]])
plot(Data2[[85]])









####Create matrix and convert Matrix to binary (1/0 present/abesnt)
Data2Matrix<-intensityMatrix(Data2)
dataset<-Data2Matrix/Data2Matrix
dataset[is.na(dataset)] <- 0
dataset<-as.data.frame(dataset)

###### Apply metadata extracted at beginning
row.names(dataset)<-DataNames$X0
dataset$Class<-ClassNames$X0
View (dataset)



##################EXPORTING###################
#### Do not change filetype frm=om csv
#### This put the name for the actual file after the '\\'
#### Check using print(filestring) that everything is okay before exporting
filetype<-'.csv'
filestring<-paste(destination,"\\","Raw_Binary_Matrix",filetype,sep='')
print (filestring)

write.csv(dataset,filestring)



#############################################################
#         QUALITY CONTROL                                   #
#Designed around NEDMID/ML but applicable in lots of ways & #
#Can be carried out before exporting csv file if neccessary #
#############################################################


####Peak number thresholding- Noisy spectra produce too few peaks
####Can be seen as a shoulder hump on a density graph of 'number of peaks per spectra'
####This should be done experimentally every time you read in new spectra
totalNumber<-c()
for (i in 1:length(Data2)){
  size<-length(Data2[[i]]@mass)
  totalNumber<-c(totalNumber,size)

}
m<-mean (totalNumber)

####Change the second number to change the hypothetical threshold cutoff
####IE, if 60, any spectra with less than 60% of the mean number of peaks would be removed
#### This can be visualised easily below
m.find<-m/100*60

####Run all three to visualise
dens <- density(totalNumber)
plot(dens)
polygon(c(m.find, dens$x[dens$x>-1000 & dens$x < m.find], m.find), c(0, dens$y[dens$x>=-1000 & dens$x <=m.find], 0),col="tan")
