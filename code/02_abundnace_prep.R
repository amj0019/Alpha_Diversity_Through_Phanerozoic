remove(list = ls())
#setting up working directory
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")

marine <- read.csv("data/marine_occ.csv")
terrestrial <- read.csv("data/non_marine_occ.csv")

# Consider to also remove questionable classification
######################################################################
# filter to known abundance units
marine_abun <- subset(marine, abund_unit!="")
 
terr_abun <- subset(terrestrial, abund_unit!="")

#check the abundance units
table(marine_abun$abund_unit)
table(terr_abun$abund_unit)

# filter to only count data     
marine_abun <- subset(marine_abun, abund_unit=="individuals" | abund_unit=="specimens")
marine_abun <- marine_abun[which(marine_abun$abund_value != ""),]
 
terr_abun <- subset(terr_abun, abund_unit=="individuals" | abund_unit=="specimens")
terr_abun <- terr_abun[which(terr_abun$abund_value != ""),]
 
# transform abundances to numeric and round to integers
abund.m <- round(as.numeric(marine_abun$abund_value))
abund.t <- round(as.numeric(terr_abun$abund_value))
 
# merge with original data (for later checking)
marine_abun <- data.frame(marine_abun, abund.m)
terr_abun <- data.frame(terr_abun, abund.t)

# check sum of counts by collection
sums.m <- tapply(marine_abun$abund.m, marine_abun$collection_no, sum)
sums.t <- tapply(terr_abun$abund.t, terr_abun$collection_no, sum)
 
# maintain only those collections where the sum of specimens is at least 30
s.cols.m <- names(sums.m[sums.m>29])
s.cols.t <- names(sums.t[sums.t>29])

#subsetting with collections having at least 30 individuals 
marine_abun_1 <- subset(marine_abun, collection_no %in% s.cols.m)
 
terr_abun_1 <- subset(terr_abun, collection_no %in% s.cols.t)
 
# maintain only collections with more than 2 species
specs.m <- table(marine_abun_1$collection_no)
 
specs.t <- table(terr_abun_1$collection_no)

#filter for having at least 3 species in the collection to consider it as an ecological communities 
species.m <- names(specs.m[specs.m>2])
species.t <- names(specs.t[specs.t>2])

#subsetting data so that each collection has more than 2 species 
marine_abun_2 <- subset(marine_abun_1, collection_no %in% species.m)
 
terr_abun_2 <- subset(terr_abun_1, collection_no %in% species.t)

#check that data
#stages present
sort(unique(marine_abun_2$stg))
sort(unique(terr_abun_2$stg))

#terrestrial record has Cambrian - Silurian records
#just to make sure non of those are marine- another last sanity check
levels(factor(terr_abun_2$order))

#exclusively marine orders
marine_orders <- c(
  "Agnostida",
  "Alepocephaliformes",
  "Anabaritida",
  "Anachronistiformes",
  "Araripchthyiformes",
  "Archinacellida",
  "Argentiniformes",
  "Aulopiformes",
  "Caproiformes",
  "Cardiolariatida",
  "Cephalaspidea",
  "Clavulina",
  "Copodontiformes",
  "Crossognathiformes",
  "Cryptodontia",
  "Debeeriiformes",
  "Endothyrida",
  "Euomphalina",
  "Fortiforcipida",
  "Fuxianhuiida",
  "Galeommatida",
  "Helmetiida",
  "Hymenocarina",
  "Hymenostraca",
  "Hyolithelminthida",
  "Ionoscopiformes",
  "Kiringellida",
  "Kyphosichthyiformes",
  "Labriformes",
  "Leanchoiliida",
  "Loganelliiformes",
  "Louwoichthyiformes",
  "Lucinida",
  "Luganoiiformes",
  "Luolishaniida",
  "Marrellida",
  "Miskoiida",
  "Nowakiida",
  "Nuculanida",
  "Odaraiida",
  "Parasemionotiformes",
  "Peltopleuriformes",
  "Phlebolepidiformes",
  "Phosphatocopida",
  "Placopleuriformes",
  "Pollicipomorpha",
  "Pristiophoriformes",
  "Ptycholepidiformes",
  "Rajiformes",
  "Ribeirioida",
  "Sachitida",
  "Shieliiformes",
  "Solemyida",
  "Stomatopoda",
  "Strabopida",
  "Symmoriiformes",
  "Trachichthyiformes",
  "Verrucomorpha",
  "Waptiida",
  "Yohoiida"
)

marine_in_terr <- terr_abun_2[terr_abun_2$order %in% marine_orders,]
terr_abun_2 <- terr_abun_2[!terr_abun_2$order %in% marine_orders,]
#these are only 1068 occurrences so for now decided to not add them in the marine data 
#it will require a lot of data restructuring

#some of the Cambrian entires were ones are also present. Decided to check if they are actually non marine
#make another subset for cambrian
Cambrian <- c(5:10)

sub_cambrian <- terr_abun_2[which(terr_abun_2$stg %in% Cambrian),]
levels(factor(sub_cambrian$genus))
#just to make sure that the marine data does not hold any terrestrial records-a last sanity check
levels(factor(marine_abun_2$order))
terr_abun_2 <- terr_abun_2[!terr_abun_2$stg %in% Cambrian,]
#all of these are marine
#now both the newly filtered excluively marine can be cound together and the added to marine
marine_in_terr <- rbind(marine_in_terr, sub_cambrian)
names(marine_in_terr)[names(marine_in_terr) == "abund.t"] <- "abund.m"

#combine with marine data
marine_abun_2 <- rbind(marine_abun_2, marine_in_terr)
#remove birds from marine (marine class)

################################################################################
#export for analyses

write.csv(marine_abun_2, "data/marine_abu.csv", row.names=F)
 
write.csv(terr_abun_2, "data/terr_abu.csv", row.names=F)
