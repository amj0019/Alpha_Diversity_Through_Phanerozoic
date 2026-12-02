remove(list = ls())
#terrestrial alpha diversity (Hill - q=0,1,2)

#set the working directory
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
library(iNEXT) # iNext from Hsieh et al.
library(mgcv)
library(gratia)
library(divDyn)
library(viridis)

#load the functions

################################################################################
#function for calculating the alpha diversity
#purposefully sorted by stage so it can later be used for binning
alpha_diversity <- function(df){
  
  ###########################################################
  # Calculate age for each assemblage
  ###########################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  ###########################################################
  # Keep only variables needed for diversity calculation
  ###########################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, genus, abund))
  
  ###########################################################
  # Split data by geological stage
  ###########################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ###########################################################
  # Convert each stage into a Genus x Collection matrix
  ###########################################################
  
  alpha_data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ genus + collection_no, data = x))
    as.data.frame.matrix(tab)
  })
  
  ###########################################################
  # Run iNEXT for each geological stage
  ###########################################################
  #later try running this at nboot 50, 100 but first check exactly what it does
  alpha_inext_results <- list()
  
  for (stg_name in names(alpha_data_by_stg)){
    message("Processing stage: ", stg_name)
    
    mat <- alpha_data_by_stg[[stg_name]]
    
    # Filter out collections with too few specimens
    mat <- mat[, colSums(mat) > 1, drop = FALSE]
    
    if (ncol(mat) > 0) {
      alpha_inext_results[[stg_name]] <- iNEXT(
        mat, 
        q = c(0,1,2), 
        datatype = "abundance", 
        nboot = 0
      )
    }
  }
  ###########################################################
  # Combine results from all stages
  ###########################################################
  
  alpha_df <- do.call(rbind, lapply(names(alpha_inext_results), function(stg) {
    if (is.null(alpha_inext_results[[stg]])) return(NULL)
    x <- alpha_inext_results[[stg]]$AsyEst
    x$stg <- stg
    x
  }))
  ###########################################################
  # Split into q = 0, q = 1 and q = 2
  ###########################################################
  
  alpha_q0 <- alpha_df[
    alpha_df$Diversity == "Species richness",
  ]
  
  alpha_q1 <- alpha_df[
    alpha_df$Diversity == "Shannon diversity",
  ]
  
  alpha_q2 <- alpha_df[
    alpha_df$Diversity == "Simpson diversity",
  ]
  
  ###########################################################
  # Add assemblage ages
  ###########################################################
  alpha_q0 <- merge(
    age,
    alpha_q0,
    by = "Assemblage"
  )
  
  alpha_q1 <- merge(
    age,
    alpha_q1,
    by = "Assemblage"
  )
  
  alpha_q2 <- merge(
    age,
    alpha_q2,
    by = "Assemblage"
  )
  
  ###########################################################
  # Return all three data frames
  ###########################################################
  return(list(
    alpha_q0 = alpha_q0,
    alpha_q1 = alpha_q1,
    alpha_q2 = alpha_q2
  ))
}
################################################################################
################################################################################
#sampling standardisation
sqs_diversity <- function(df){
  
  ###########################################################
  # Calculate age for each assemblage
  ###########################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  ###########################################################
  # Keep only variables needed for diversity calculation
  ###########################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, genus, abund))
  
  ###########################################################
  # Split data by geological stage
  ###########################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ###########################################################
  # Convert each stage into a Genus x Collection matrix
  ###########################################################
  
  data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ genus + collection_no, data = x))
    as.data.frame.matrix(tab)
  })
  
  sqs_inext_results <- list()
  # 1. Coverage-based standardization for q = 0, 1, 2
  for (stg_name in names(data_by_stg)){
    message("Processing stage: ", stg_name)
    
    mat <- data_by_stg[[stg_name]]
    
    # Filter out collections with too few specimens
    mat <- mat[, colSums(mat) > 1, drop = FALSE]
    sqs_inext_results[[stg_name]] <- estimateD(
      mat, 
      datatype = "abundance",   
      base = "coverage",        
      level = 0.7,             
      q = c(0, 1, 2)            # Hill numbers: 0 = Richness, 1 = Shannon, 2 = Simpson
    )}
  ###########################################################
  # Combine results from all stages
  ###########################################################
  
  sqs_df <- do.call(rbind, lapply(names(sqs_inext_results), function(stg) {
    if (is.null(sqs_inext_results[[stg]])) return(NULL)
    x <- sqs_inext_results[[stg]]
    x$stg <- stg
    x
  }))
  ###########################################################
  # Split into q = 0, q = 1 and q = 2
  ###########################################################
  
  sqs_q0 <- sqs_df[
    sqs_df$Order.q == "0",
  ]
  
  sqs_q1 <- sqs_df[
    sqs_df$Order.q == "1",
  ]
  
  sqs_q2 <- sqs_df[
    sqs_df$Order.q == "2",
  ]
  
  ###########################################################
  #  Add assemblage ages
  ###########################################################
  sqs_q0 <- merge(
    age,
    sqs_q0,
    by = "Assemblage"
  )
  
  sqs_q1 <- merge(
    age,
    sqs_q1,
    by = "Assemblage"
  )
  
  sqs_q2 <- merge(
    age,
    sqs_q2,
    by = "Assemblage"
  )
  
  ###########################################################
  # Return all three data frames
  ###########################################################
  return(list(
    sqs_q0 = sqs_q0,
    sqs_q1 = sqs_q1,
    sqs_q2 = sqs_q2
  ))
}
################################################################################
################################################################################
#function for GAM fit

#Gam
GAM_fit <- function(df){
  
  fit <- gam(Estimator ~ s(age),#change to qD for subsampling (Estimator)
             data = df,
             family = Gamma(link = "log"),
             method = "REML")
  newdat <- data.frame(age = seq(min(df$age), max(df$age), length.out = 300))
  pred <- predict(fit, newdata = newdat, type = "link", se.fit = TRUE)
  
  # Calculate 95% CIs on link scale and transform back via inverse link
  ilink <- fit$family$linkinv
  newdat$fit   <- ilink(pred$fit)
  newdat$upper <- ilink(pred$fit + 1.96 * pred$se.fit)
  newdat$lower <- ilink(pred$fit - 1.96 * pred$se.fit)
  
  return(list(
    GAM = fit,
    newdata = newdat,
    prediction = pred
  ))
  
}

################################################################################

#load files for tetrapods and arthropods

tetrapods <- read.csv("data/tetrapod_abu.csv")
arthropod <- read.csv("data/arthropod_abu.csv")

#age attributions
tetrapods$age <- (tetrapods$max_ma + tetrapods$min_ma)/2
arthropod$age <- (arthropod$max_ma + arthropod$min_ma)/2

#abundnace data
tetrapods$abund <- tetrapods$abund.tet
arthropod$abund <- arthropod$abund.art

#age data
data(stages)

################################################################################

#get the results
tet_alpha <- alpha_diversity(tetrapods)
#read in the file from now on
#tet_alpha <- read.csv("data/tetrapod_alpha_div.csv")
# Hill q= 0
#tet_alpha_q0 <- tet_alpha$alpha_q0
# Hill q=1
tet_alpha_q1 <- tet_alpha$alpha_q1
# Hill q=2
#tet_alpha_q2 <- tet_alpha$alpha_q2
################################################################################
#save the diversity files
tet_alpha <- do.call(rbind, tet_alpha)
write.csv(tet_alpha, "data/tetrapod_alpha_div.csv", row.names = F)
################################################################################
#get subsampled data for q=0
subsampled.t <- sqs_diversity(tetrapods)

#read in the file from now on
#subsampled.t <- read.csv("data/tetrapod_alpha_subsampled_div.csv")

# q=0
#subsampled_q0 <- subsampled.t$sqs_q0
# q=1
subsampled_q1 <- subsampled.t$sqs_q1
################################################################################
#save the diversity files
tet_alpha <- do.call(rbind, tet_alpha)
write.csv(tet_alpha, "data/tetrapod_alpha_subsampled_div.csv", row.names = F)
################################################################################
#GAM results
#GAM fit
#get q0 data
#alphaq0.t_plot <- GAM_fit(tet_alpha_q0)
#alphaq0.t_GAM <- alphaq0.t_plot$GAM
#alphaq0.t_newdat <- alphaq0.t_plot$newdata
#alphaq0.t_pred <- alphaq0.t_plot$prediction
#summary(alphaq0.t_GAM)

#get q1 data
alphaq1.t_plot <- GAM_fit(tet_alpha_q1)
alphaq1.t_GAM <- alphaq1.t_plot$GAM
alphaq1.t_newdat <- alphaq1.t_plot$newdata
alphaq1.t_pred <- alphaq1.t_plot$prediction
summary(alphaq1.t_GAM)


#rH_tetrapod <- lm(Estimator ~ age, data = tet_alpha_q1)
#summary(rH_tetrapod)

#get q2 data
#alphaq2.t_plot <- GAM_fit(tet_alpha_q2)
#alphaq2.t_GAM <- alphaq2.m_plot$GAM
#alphaq2.t_newdat <- alphaq2.m_plot$newdata
#alphaq2.t_pred <- alphaq2.m_plot$prediction
#summary(alphaq2.t_GAM)

#get q0 data for subsampling
#sub.t_plot <- GAM_fit(subsampled_q0)
#sub.t_GAM <- sub.t_plot$GAM
#sub.t_newdat <- sub.t_plot$newdata
#sub.t_pred <- sub.t_plot$prediction
#summary(sub.t_GAM)


#get q1 data for subsampling
sub.t_plot <- GAM_fit(subsampled_q1)
sub.t_GAM <- sub.t_plot$GAM
sub.t_newdat <- sub.t_plot$newdata
sub.t_pred <- sub.t_plot$prediction
summary(sub.t_GAM)
rH_subtetrapod <- lm(qD ~ age, data = subsampled_q1)
summary(rH_subtetrapod)
################################################################################
################################################################################
#get the point of inflections for both
#get predictions for GAM fits
#take the derivatives to check minima and maxima 
#do it for q1
derivativeq1 <- derivatives(alphaq1.t_GAM, data = alphaq1.t_newdat)

age.der <- vector()
der.der <- vector()
der <- derivativeq1$.derivative

for (i in 1:(length(der) - 1)){
  point <- der[i]
  point1 <- der[i+1]
  if(sign(point) != sign(point1)){
    age.der <- c(age.der, derivativeq1$age[i])
  }
}
#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.der <- c(age.der, min(alphaq1.t_newdat$age))

#subset for increase and decrease
newddatq1_sub <- alphaq1.t_newdat[alphaq1.t_newdat$age %in% age.der,]
newddatq1_sub$deriv <- derivativeq1$.derivative[derivativeq1$age %in% age.der]
#note due to geological time scale derivative signs work opposite (+ is decreasing slope and vice versa)

#save this for analysis later
write.csv(newddatq1_sub, "data/tetrapod_inc.csv", row.names = F)
################################################################################
derivativesq1 <- derivatives(sub.t_GAM, data = sub.t_newdat)

age.sder <- vector()
der.s <- derivativesq1$.derivative

for (i in 1:(length(der.s) - 1)){
  point <- der.s[i]
  point1 <- der.s[i+1]
  if(sign(point) != sign(point1)){
    age.sder <- c(age.sder, derivativesq1$age[i])
  }
}
#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.sder <- c(age.sder, min(sub.t_newdat$age))

#subset for increase and decrease
newddatq1sqs_sub <- sub.t_newdat[sub.t_newdat$age %in% age.sder,]
newddatq1sqs_sub$deriv <- derivativesq1$.derivative[derivativesq1$age %in% age.sder]
#save this for analysis later
write.csv(newddatq1sqs_sub, "data/tetrapod_subsampled_inc.csv", row.names = F)
################################################################################
#get intervals of significant increase and decreases from derivatives
derivativeq1$Hill <- "Q1"
derivativesq1$Hill <- "subQ1"

all_tetrapod_derivative <- rbind(derivativeq1, derivativesq1) 

all_tetrapod_derivative$significance <- NA

for (i in 1:nrow(all_tetrapod_derivative)) {
  if (all_tetrapod_derivative$.lower_ci[i] > 0 || all_tetrapod_derivative$.upper_ci[i] < 0) {
    all_tetrapod_derivative$significance[i] <- "Significant"
  } else {
    all_tetrapod_derivative$significance[i] <- "Non-Significant"
  }
}
################################################################################
#add these points of significance to the respective GAM fits
#q1
q1_signi <- subset(all_tetrapod_derivative, Hill == "Q1", c(age, significance))
alphaq1.t_newdat <- merge(q1_signi, alphaq1.t_newdat, by = "age")
# Make sure the data is sorted by age after merge()
alphaq1.t_newdat <- alphaq1.t_newdat[order(alphaq1.t_newdat$age), ]

#subq1
subq1_signi <- subset(all_tetrapod_derivative, Hill == "subQ1", c(age, significance))
sub.t_newdat <- merge(subq1_signi, sub.t_newdat, by = "age")
# Make sure the data is sorted by age after merge()
sub.t_newdat <- sub.t_newdat[order(sub.t_newdat$age), ]

################################################################################
#for plots
#also get a density distribution of data
density <-density(tet_alpha_q1$age)
plot(density$x, density$y, main = "Density of Collections (Samples) through time"
     ,xlab= "Age (Ma)", ylab = "Density")
################################################################################
################################################################################
#plot
#for plotting
# Open plotting window
x11(width = 10, height = 8)

# Set up 2 x 2 layout
par(
  mfrow = c(1, 2),
  mar = c(4, 4, 2.5, 1),
  oma = c(4, 4, 3, 0)
)
# Grab the colors at your desired positions (1 to 100)
viridis_colors <- viridis(100)
viridis_1       <- viridis_colors[90] #tetrapods
viridis_2        <- viridis_colors[5]
################################################################################
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(320, 0), #390 for arthropod
  ylim = c(0, 15),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(tet_alpha_q1$age, tet_alpha_q1$Estimator, col = adjustcolor(viridis_1, alpha.f = 0.3), lwd = 1, pch = 16)

# Confidence interval
polygon(
  c(
    alphaq1.t_newdat$age,
    rev(alphaq1.t_newdat$age)
  ),
  c(
    alphaq1.t_newdat$upper,
    rev(alphaq1.t_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig1 <- alphaq1.t_newdat$significance != "Non-Significant"
s1   <- which(sig1[-length(sig1)] & sig1[-1])

if (length(s1) > 0) {
  px1 <- c(rbind(alphaq1.t_newdat$age[s1],   alphaq1.t_newdat$age[s1 + 1],
                 alphaq1.t_newdat$age[s1 + 1], alphaq1.t_newdat$age[s1], NA))
  py1 <- c(rbind(alphaq1.t_newdat$upper[s1], alphaq1.t_newdat$upper[s1 + 1],
                 alphaq1.t_newdat$lower[s1 + 1], alphaq1.t_newdat$lower[s1], NA))
  polygon(px1, py1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  alphaq1.t_newdat$age,
  alphaq1.t_newdat$fit,
  col = viridis_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q1 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(320, 0),
  ylim = c(0, 10), #80 for arthropods
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Subsampled diversity (q = 1)")
)
#points
points(subsampled_q1$age, subsampled_q1$qD, col = adjustcolor(viridis_1, alpha.f = 0.3), lwd = 1, pch = 16)

# Confidence interval
polygon(
  c(
    sub.t_newdat$age,
    rev(sub.t_newdat$age)
  ),
  c(
    sub.t_newdat$upper,
    rev(sub.t_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sigsub1 <- sub.t_newdat$significance != "Non-Significant"
s1sub   <- which(sigsub1[-length(sigsub1)] & sigsub1[-1])

if (length(s1sub) > 0) {
  pxsub1 <- c(rbind(sub.t_newdat$age[s1sub],   sub.t_newdat$age[s1sub + 1],
                 sub.t_newdat$age[s1sub + 1], sub.t_newdat$age[s1sub], NA))
  pysub1 <- c(rbind(sub.t_newdat$upper[s1sub], sub.t_newdat$upper[s1sub + 1],
                 sub.t_newdat$lower[s1sub + 1], sub.t_newdat$lower[s1sub], NA))
  polygon(pxsub1, pysub1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  sub.t_newdat$age,
  sub.t_newdat$fit,
  col = viridis_2,
  lwd = 2
)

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
  "Alpha Diversity (Hill (q = 1))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Terrestrial Tetrapods",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
################################################################################

#removing the basin level and local area collections
#first check what type of collection and stage distribution is present
tapply(tetrapods$collection_no, tetrapods$stg, function(x){length(unique(x))})
#very uneven distribution with till the Santonian - Upper Cretaceous having collections
#in the range of 1 - 8. Suddenly in the Campanian the number of collections rises
#This is also around where the diversity trend shows a sudden rise
#It should be checked what type of collections are there
recent <- c(80:95)
Campanian_onwards <- tetrapods[tetrapods$stg %in% recent, ]

table(Campanian_onwards$geogscale)
tapply(Campanian_onwards$collection_no, Campanian_onwards$geogscale, function(x){length(unique(x))})
#there are 57 collections at basin level and hold 1150 occurrences

before_Campanian <- tetrapods[!tetrapods$stg %in% recent, ]
before_Campanian <- before_Campanian[!is.na(before_Campanian$stg),]
table(before_Campanian$geogscale)
tapply(before_Campanian$collection_no, before_Campanian$geogscale, function(x){length(unique(x))})
#there are no basin level collections, 13 local area collections which hold 176 occurrences

#let's do the analysis for terrestrial tetrapods by removing the local area and basin collections

large_geo <- c("local area", "basin")
small_geo_tetrapod <- tetrapods[!tetrapods$geogscale %in% large_geo,] # about 3000 entries get retracted

################################################################################
#now get the alpha diversity
alpha_small <- alpha_diversity(small_geo_tetrapod)
# Hill q= 0
#tet_alpha_q0 <- tet_alpha$alpha_q0
# Hill q=1
tet.small_alpha_q1 <- alpha_small$alpha_q1
# Hill q=2
#tet_alpha_q2 <- tet_alpha$alpha_q2

################################################################################

################################################################################
#GAM results
#get q1 data
alphaq1.t_plot <- GAM_fit(tet.small_alpha_q1)
alphaq1.t_GAM <- alphaq1.t_plot$GAM
alphaq1.t_newdat <- alphaq1.t_plot$newdata
alphaq1.t_pred <- alphaq1.t_plot$prediction
################################################################################
#plot
#for plotting
# Open plotting window
x11(width = 10, height = 8)

# Set up 2 x 2 layout
par(
  mfrow = c(1, 1),
  mar = c(4, 4, 2.5, 1),
  oma = c(0, 0, 3, 0)
)
# Grab the colors at your desired positions (1 to 100)
viridis_colors <- viridis(100)
viridis_1       <- viridis_colors[90] 
viridis_2        <- viridis_colors[5]
################################################################################
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(320, 0), #390 for arthropod
  ylim = c(0, 15),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q --> 1)")
)
#points
points(tet.small_alpha_q1$age, tet.small_alpha_q1$Estimator, col = adjustcolor(viridis_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1.t_newdat$age,
    rev(alphaq1.t_newdat$age)
  ),
  c(
    alphaq1.t_newdat$upper,
    rev(alphaq1.t_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq1.t_newdat$age,
  alphaq1.t_newdat$fit,
  col = viridis_2,
  lwd = 2
)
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
  "Alpha Diversity (Hill (q = 1))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Terrestrial Tetrapods (small collections)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
#does not change the trend much
##################################################################################################
##################################################################################################

#Arthropods
#get the results
art_alpha <- alpha_diversity(arthropod)

#read in the values from now on
#art_alpha <- read.csv("data/arthropod_alpha_div.csv")
# Hill q= 0
#art_alpha_q0 <- art_alpha$alpha_q0
# Hill q=1
art_alpha_q1 <- art_alpha$alpha_q1
# Hill q=2
#art_alpha_q2 <- art_alpha$alpha_q2

################################################################################
#save the diversity files
art_alpha <- do.call(rbind, art_alpha)
write.csv(art_alpha, "data/arthropod_alpha_div.csv", row.names = F)
################################################################################
#get subsampled data for q=1

subsampled.a <- sqs_diversity(arthropod)

#read in the file from now on
#subsampled.a <- read.csv("data/arthropod_subsampled_alpha_div.csv")
# q=0
#subsampled.a_q0 <- subsampled.a$sqs_q0
# q=1
subsampled.a_q1 <- subsampled.a$sqs_q1
################################################################################
#save the diversity files
subsampled.a <- do.call(rbind, subsampled.a)
write.csv(subsampled.a, "data/arthropod_subsampled_alpha_div.csv", row.names = F)
################################################################################
#GAM results
#GAM fit
#get q0 data
#alphaq0.a_plot <- GAM_fit(art_alpha_q0)
#alphaq0.a_GAM <- alphaq0.a_plot$GAM
#alphaq0.a_newdat <- alphaq0.a_plot$newdata
#alphaq0.a_pred <- alphaq0.a_plot$prediction
#summary(alphaq0.a_GAM)

#get q1 data
alphaq1.a_plot <- GAM_fit(art_alpha_q1)
alphaq1.a_GAM <- alphaq1.a_plot$GAM
alphaq1.a_newdat <- alphaq1.a_plot$newdata
alphaq1.a_pred <- alphaq1.a_plot$prediction
summary(alphaq1.a_GAM)
rH_arthropod <- lm(Estimator ~ age, data=art_alpha_q1)
summary(rH_arthropod)

#get q2 data
#alphaq2.a_plot <- GAM_fit(art_alpha_q2)
#alphaq2.a_GAM <- alphaq2.a_plot$GAM
#alphaq2.a_newdat <- alphaq2.a_plot$newdata
#alphaq2.a_pred <- alphaq2.a_plot$prediction
#summary(alphaq2.a_GAM)

#get q0 data for subsampling
#sub.a_plot <- GAM_fit(subsampled.a_q0)
#sub.a_GAM <- sub.a_plot$GAM
#sub.a_newdat <- sub.a_plot$newdata
#sub.a_pred <- sub.a_plot$prediction
#summary(sub.a_GAM)

#get q1 data for subsampling
sub.a_plot <- GAM_fit(subsampled.a_q1)
sub.a_GAM <- sub.a_plot$GAM
sub.a_newdat <- sub.a_plot$newdata
sub.a_pred <- sub.a_plot$prediction
summary(sub.a_GAM)
#rH_subarthropod <- lm(qD ~ age, data=subsampled.a_q1)
#summary(rH_subarthropod)

################################################################################
#get the point of inflections for both
#get predictions for GAM fits
#take the derivatives to check minima and maxima 
#do it for q1
derivativeq1 <- derivatives(alphaq1.a_GAM, data = alphaq1.a_newdat)

age.der <- vector()
der.der <- vector()
der <- derivativeq1$.derivative

for (i in 1:(length(der) - 1)){
  point <- der[i]
  point1 <- der[i+1]
  if(sign(point) != sign(point1)){
    age.der <- c(age.der, derivativeq1$age[i])
  }
}
#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.der <- c(age.der, min(alphaq1.a_newdat$age))

#subset for increase and decrease
newddatq1_sub <- alphaq1.a_newdat[alphaq1.a_newdat$age %in% age.der,]
newddatq1_sub$deriv <- derivativeq1$.derivative[derivativeq1$age %in% age.der]
#note due to geological time scale derivative signs work opposite (+ is decreasing slope and vice versa)

#save this for analysis later
write.csv(newddatq1_sub, "data/arthropod_inc.csv", row.names = F)
################################################################################
derivativesq1 <- derivatives(sub.a_GAM, data = sub.a_newdat)

age.sder <- vector()
der.s <- derivativesq1$.derivative

for (i in 1:(length(der.s) - 1)){
  point <- der.s[i]
  point1 <- der.s[i+1]
  if(sign(point) != sign(point1)){
    age.sder <- c(age.sder, derivativesq1$age[i])
  }
}
#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.sder <- c(age.sder, min(sub.a_newdat$age))

#subset for increase and decrease
newddatq1sqs_sub <- sub.a_newdat[sub.a_newdat$age %in% age.sder,]
newddatq1sqs_sub$deriv <- derivativesq1$.derivative[derivativesq1$age %in% age.sder]
#save this for analysis later
write.csv(newddatq1sqs_sub, "data/arthropod_subsampled_inc.csv", row.names = F)
################################################################################
#get intervals of significant increase and decreases from derivatives
derivativeq1$Hill <- "Q1"
derivativesq1$Hill <- "subQ1"

all_arthropod_derivative <- rbind(derivativeq1, derivativesq1) 

all_arthropod_derivative$significance <- NA

for (i in 1:nrow(all_arthropod_derivative)) {
  if (all_arthropod_derivative$.lower_ci[i] > 0 || all_arthropod_derivative$.upper_ci[i] < 0) {
    all_arthropod_derivative$significance[i] <- "Significant"
  } else {
    all_arthropod_derivative$significance[i] <- "Non-Significant"
  }
}
################################################################################
#add these points of significance to the respective GAM fits
#q1
q1_signi <- subset(all_arthropod_derivative, Hill == "Q1", c(age, significance))
alphaq1.a_newdat <- merge(q1_signi, alphaq1.a_newdat, by = "age")
# Make sure the data is sorted by age after merge()
alphaq1.a_newdat <- alphaq1.a_newdat[order(alphaq1.a_newdat$age), ]

#subq1
subq1_signi <- subset(all_arthropod_derivative, Hill == "subQ1", c(age, significance))
sub.a_newdat <- merge(subq1_signi, sub.a_newdat, by = "age")
# Make sure the data is sorted by age after merge()
sub.a_newdat <- sub.a_newdat[order(sub.a_newdat$age), ]

################################################################################
#for plots
#also get a density distribution of data
density <-density(art_alpha_q1$age)
plot(density$x, density$y, main = "Density of Collections (Samples) through time"
     ,xlab= "Age (Ma)", ylab = "Density")
################################################################################
################################################################################
#plot
#for plotting
# Open plotting window
x11(width = 10, height = 8)

# Set up 2 x 2 layout
par(
  mfrow = c(1, 2),
  mar = c(4, 4, 2.5, 1),
  oma = c(4, 4, 3, 0)
)
# Grab the colors at your desired positions (1 to 100)
viridis_colors <- viridis(100)
viridis_1       <- viridis_colors[50] 
viridis_2        <- viridis_colors[5]
################################################################################
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(390, 0), #390 for arthropod
  ylim = c(0, 120),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(art_alpha_q1$age, art_alpha_q1$Estimator, col = adjustcolor(viridis_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1.a_newdat$age,
    rev(alphaq1.a_newdat$age)
  ),
  c(
    alphaq1.a_newdat$upper,
    rev(alphaq1.a_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig1 <- alphaq1.a_newdat$significance != "Non-Significant"
s1   <- which(sig1[-length(sig1)] & sig1[-1])

if (length(s1) > 0) {
  px1 <- c(rbind(alphaq1.a_newdat$age[s1],   alphaq1.a_newdat$age[s1 + 1],
                 alphaq1.a_newdat$age[s1 + 1], alphaq1.a_newdat$age[s1], NA))
  py1 <- c(rbind(alphaq1.a_newdat$upper[s1], alphaq1.a_newdat$upper[s1 + 1],
                 alphaq1.a_newdat$lower[s1 + 1], alphaq1.a_newdat$lower[s1], NA))
  polygon(px1, py1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  alphaq1.a_newdat$age,
  alphaq1.a_newdat$fit,
  col = viridis_2,
  lwd = 2
)
################################################################################
#Q1 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(390, 0),
  ylim = c(0, 80), #80 for arthropods
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Subsampled diversity (q = 1)")
)
#points
points(subsampled.a_q1$age, subsampled.a_q1$qD, col = adjustcolor(viridis_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    sub.a_newdat$age,
    rev(sub.a_newdat$age)
  ),
  c(
    sub.a_newdat$upper,
    rev(sub.a_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sigsub1 <- sub.a_newdat$significance != "Non-Significant"
s1sub   <- which(sigsub1[-length(sigsub1)] & sigsub1[-1])

if (length(s1sub) > 0) {
  pxsub1 <- c(rbind(sub.a_newdat$age[s1sub],   sub.a_newdat$age[s1sub + 1],
                    sub.a_newdat$age[s1sub + 1], sub.a_newdat$age[s1sub], NA))
  pysub1 <- c(rbind(sub.a_newdat$upper[s1sub], sub.a_newdat$upper[s1sub + 1],
                    sub.a_newdat$lower[s1sub + 1], sub.a_newdat$lower[s1sub], NA))
  polygon(pxsub1, pysub1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  sub.a_newdat$age,
  sub.a_newdat$fit,
  col = viridis_2,
  lwd = 2
)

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
  "Alpha Diversity (Hill (q = 1))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Terrestrial Arthropods",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
################################################################################
################################################################################
#check the recent stages for proportion of lithified fossils in the recent years for arthropods
recent_art <- arthropod[which(arthropod$stg > 85),]
levels(factor(recent_art$lithology1))
levels(factor(recent_art$lithification1))

lithified <- recent_art[which(recent_art$lithification1 == "lithified"),]
unique(lithified$stg)
table(lithified$stg)
################################################################################