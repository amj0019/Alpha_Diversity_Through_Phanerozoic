remove(list = ls())
#checking the data
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
################################################################################

#################################################################################
remove(list = ls())
#assesing the number of individuals per collection through time for all groups
#load the libraries
library(divDyn)
library(viridis)


#load in the data
marine <- read.csv("data/marine_abu.csv")
tetrapods <- read.csv("data/tetrapod_abu.csv")
arthropod <- read.csv("data/arthropod_abu.csv")
plant <- read.csv("data/plant_abu.csv")

data("stages")

#assign age values
#marine age attributions
marine$age <- (marine$max_ma + marine$min_ma)/2
marine <- subset(marine, age < 538)

#tetrapod age attributes
tetrapods$age <- (tetrapods$max_ma + tetrapods$min_ma)/2

#arthropod age attributes
arthropod$age <- (arthropod$max_ma + arthropod$min_ma)/2

#tetrapod age attributes
plant$age <- (plant$max_ma + plant$min_ma)/2

#abundnace values
marine$abund <- marine$abund.m
tetrapods$abund <- tetrapods$abund.tet
arthropod$abund <- arthropod$abund.art
plant$abund <- plant$abund.p
################################################################################
#assign ages to collections
#marine
age.m <- tapply(marine$age, marine$collection_no, mean, na.rm = TRUE)

age.m <- data.frame(
  collection_no = names(age.m),
  age_mean = as.numeric(age.m)
)

marine$age_mean <- age.m$age_mean[match(marine$collection_no, age.m$collection_no)]

#tetrapods
age.t <- tapply(tetrapods$age, tetrapods$collection_no, mean, na.rm = TRUE)

age.t <- data.frame(
  collection_no = names(age.t),
  age_mean = as.numeric(age.t)
)

tetrapods$age_mean <- age.t$age_mean[match(tetrapods$collection_no, age.t$collection_no)]

#arthropods
age.a <- tapply(arthropod$age, arthropod$collection_no, mean, na.rm = TRUE)

age.a <- data.frame(
  collection_no = names(age.a),
  age_mean = as.numeric(age.a)
)

arthropod$age_mean <- age.a$age_mean[match(arthropod$collection_no, age.a$collection_no)]

#plant
age.p <- tapply(plant$age, plant$collection_no, mean, na.rm = TRUE)

age.p <- data.frame(
  collection_no = names(age.p),
  age_mean = as.numeric(age.p)
)

plant$age_mean <- age.p$age_mean[match(plant$collection_no, age.p$collection_no)]

################################################################################
marine_ind <- aggregate(abund ~ age + collection_no + stg, sum, data = marine)
tetrapod_ind <- aggregate(abund ~ age + collection_no + stg, sum, data = tetrapods)
arthropod_ind <- aggregate(abund ~ age + collection_no + stg, sum, data = arthropod)
plant_ind <- aggregate(abund ~ age + collection_no + stg, sum, data = plant)

###########get stages###########################################################
#convert the abund values over log scale to get a better visualisation
marine_ind$abund <- log(marine_ind$abund)
tetrapod_ind$abund <- log(tetrapod_ind$abund)
arthropod_ind$abund <- log(arthropod_ind$abund)
plant_ind$abund <- log(plant_ind$abund)

#also get the median values
#marine
marine_ind_median <- tapply(marine_ind$abund, marine_ind$stg, median)
marine_ind_median <- data.frame(
  stg = names(marine_ind_median),
  ind_median = as.numeric(marine_ind_median)
)

marine_ind_median$age <- stages$mid[stages$stg %in% marine_ind_median$stg]

#tetrapod
tetrapod_ind_median <- tapply(tetrapod_ind$abund, tetrapod_ind$stg, median)
tetrapod_ind_median <- data.frame(
  stg = names(tetrapod_ind_median),
  ind_median = as.numeric(tetrapod_ind_median)
)

tetrapod_ind_median$age <- stages$mid[stages$stg %in% tetrapod_ind_median$stg]

#arthropod
arthropod_ind_median <- tapply(arthropod_ind$abund, arthropod_ind$stg, median)
arthropod_ind_median <- data.frame(
  stg = names(arthropod_ind_median),
  ind_median = as.numeric(arthropod_ind_median)
)

arthropod_ind_median$age <- stages$mid[stages$stg %in% arthropod_ind_median$stg]

#plant
plant_ind_median <- tapply(plant_ind$abund, plant_ind$stg, median)
plant_ind_median <- data.frame(
  stg = names(plant_ind_median),
  ind_median = as.numeric(plant_ind_median)
)

plant_ind_median$age <- stages$mid[stages$stg %in% plant_ind_median$stg]
################################################################################
#plot
#plot
#for plotting
# Open plotting window
x11(width = 10, height = 8)

# Set up 2 x 2 layout
par(
  mfrow = c(2, 2),
  mar = c(2.5, 3.5, 2.5, 1),
  oma = c(4, 4, 3, 1)
)
# Grab the colors at your desired positions (1 to 100)
turbo_colors <- turbo(100)
turbo_1       <- turbo_colors[90] #marine

viridis_colors <- viridis(100)
viridis_1 <- viridis_colors[90] # tetrapods
viridis_2 <- viridis_colors[50] #arthropod
viridis_3 <- viridis_colors[70] #plants

################################################################################
#Marine
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(3.3, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Marine")
)

points(
  marine_ind$age,
  marine_ind$abund,
  lwd = 2,
  pch = 16,
  col = adjustcolor(turbo_1, alpha.f = 0.15)
)

lines(marine_ind_median$age, marine_ind_median$ind_median, lwd = 2, lty = 3, col = "black")

#-------------------------------------------------------------------------------
#tetrapod
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(3.3, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Terrestrial Tetrapods")
)
points(
  tetrapod_ind$age,
  tetrapod_ind$abund,
  lwd = 2,
  pch = 16,
  col = adjustcolor(viridis_1, alpha.f = 0.2)
)

lines(tetrapod_ind_median$age, tetrapod_ind_median$ind_median, lwd = 2, lty = 3, col = "black")
#-------------------------------------------------------------------------------
#arthropod
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(3.3, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Terrestrial Arthropods")
)
points(
  arthropod_ind$age,
  arthropod_ind$abund,
  lwd = 2,
  pch = 16,
  col = adjustcolor(viridis_2, alpha.f = 0.2)
)

lines(arthropod_ind_median$age, arthropod_ind_median$ind_median, lwd = 2,lty = 3, col = "black")
#-------------------------------------------------------------------------------
#plant
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(3.3, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Terrestrial Plants")
)
points(
  plant_ind$age,
  plant_ind$abund,
  lwd = 2,
  pch = 16,
  col = adjustcolor(viridis_3, alpha.f = 0.2)
)

lines(plant_ind_median$age, plant_ind_median$ind_median, lwd = 2, lty = 3, col = "black")
############################################################
# SHARED AXIS LABELS
############################################################

mtext(
  "Age (Ma)",
  side = 1,
  outer = TRUE,
  line = 2.2
)

mtext(
  "Natural Log of Number of Individuals per Collection",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Distribution of Number of Individuals per Collection (Log-Transformed)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
#################################################################################
#################################################################################
