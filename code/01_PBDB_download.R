setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
#################################################################################################
#library(chronosphere)
#the first part of the code was used to download the data from chronosphere
#If the analysis needs to be performed from new data, this code should be run
#pbdb <- fetch("pbdb")
#attributes(pbdb)$chronosphere$API


# keep only relevant fields 
#sel <- c("occurrence_no", "collection_no", "collection_name", "cc", "identified_rank", "identified_name",  
          #"accepted_rank", "accepted_name", "accepted_rank", 
          #"early_interval", "late_interval", "max_ma", "min_ma", "reference_no", 
          #"phylum", "class", "order", "family", "genus", 
          #"lng", "lat", "geogscale", "cc", "paleomodel", "paleolng", "paleolat", "localsection",
          # "formation", "zone", "lithology1", "lithification1", "environment",
          #"ecospace_comments", "composition", "motility","motility_basis", "life_habit","life_habit_basis", "diet",
          #"diet_basis","abund_value", "abund_unit", "taxon_environment", "environment_basis", "ecospace_comments","taphonomy_basis")
  
  
#dat <- subset(pbdb, select=sel)
#save(dat, file="data/pdbd_Sep2026.RData")  
# Consider to also remove questionable classification
#apply the code that filters the data into marine and terrestrial realms
#we need marine_env, terr_env, and terr_plant_algae datasets as occurrence datasets
###################################################################################################  
#for running the analysis on data from Sept 5th 2026 run this code
#load the data here again (If doing the analysis for the first time, use the code on top)
load("data/pdbd_Sep2026.RData")
# assign stages
  library(divDyn)
  data(stages)
  data(tens)
  data(keys)
  
  # the 'stg' entries (lookup)
  #try to see if you can define a function with 'dat' as a variable
  stgMin <- categorize(dat[ ,"early_interval"], keys$stgInt)
  stgMax <- categorize(dat[ ,"late_interval"], keys$stgInt)
  # convert to numeric
  stgMin <- as.numeric(stgMin)
  stgMax <- as.numeric(stgMax)
  
  # empty container
  dat$stg <- rep(NA, nrow(dat)) 
  
  # select entries, where
  stgCondition <- c(
    # the early and late interval fields indicate the same stg
    which(stgMax==stgMin),
    # or the late_intervar field is empty
    which(stgMax==-1))
  # in these entries, use the stg indicated by the early_interval
  dat$stg[stgCondition] <- stgMin[stgCondition] 
  
  load(url(
    "https://github.com/divDyn/ddPhanero/raw/master/data/Stratigraphy/2018-08-31/cambStrat.RData"))
  
  source(
    "https://github.com/divDyn/ddPhanero/raw/master/scripts/strat/2018-08-31/cambProcess.R")
  
  load(url(
    "https://github.com/divDyn/ddPhanero/raw/master/data/Stratigraphy/2018-08-31/ordStrat.RData"))
  
  source(
    "https://github.com/divDyn/ddPhanero/raw/master/scripts/strat/2019-05-31/ordProcess.R")
  
### do the ten million year resolution here ######################################################
##################################################################################################  
  # names of the bins
  colnames(tens)[colnames(tens)=="X10"]<-"name"
  data(stratkeys) 
  data(keys) 
  
  # Assign bins
  tenMin<-categorize(dat[,"early_interval"],keys$tenInt)
  tenMax<-categorize(dat[,"late_interval"],keys$tenInt) 
  
  tenMin<-as.numeric(tenMin)
  tenMax<-as.numeric(tenMax) 
  
  dat$ten <- rep(NA, nrow(dat)) 
  # select entries, where
  tenCondition <- c(
    # the early and late interval fields indicate the same stg
    which(tenMax==tenMin),
    # or the late_intervar field is empty
    which(tenMax==-1))
  # in these entries, use the ten indicated by the early_interval
  dat$ten[tenCondition] <- tenMin[tenCondition]
#################################################################################################
#remove entries which span more than one geological stage (stg = NA)
dat <- dat[!is.na(dat$stg),]
#################################################################################################

source("code/01A_Filter_environment.R")
table(marine_env$ten)
table(marine_env$stg)

table(non_marine_env$stg)
#has occurrences from the 4th stage. check and move to marine
#actually check after the abundance data check

table(plants_algae$stg)
#also has occurrences from the 4th stage but algae also present so for now- pass
#maybe also remove the plankton for the same reason as removing plants
#for now have decided to keep all marine taxa together. Unlike the non marine ones which will get
#added to separate categories later
######   Save the output #########################################################################

write.csv(marine_env, file = "data/marine_occ.csv", row.names = FALSE)
write.csv(non_marine_env, file = "data/non_marine_occ.csv", row.names = FALSE)
write.csv(plants_algae, file = "data/plant_algae_occ.csv", row.names = FALSE)
################################################################################################## 

