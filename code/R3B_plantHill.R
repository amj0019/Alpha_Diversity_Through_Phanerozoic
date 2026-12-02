#code for plant diversity in teh terrestrial realm

#load packages and functions
#set the working directory
setwd("C:/Users/amjos/OneDrive/Desktop/Thesis")
library(iNEXT) # iNext from Hsieh et al.
library(mgcv)
library(gratia)
library(divDyn)
library(viridis)

#load the functions

#-------------------------------------------------------------------------------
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
  #  Run iNEXT for each geological stage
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
  #############################################################
  # Combine results from all stages
  #############################################################
  
  alpha_df <- do.call(rbind, lapply(names(alpha_inext_results), function(stg) {
    if (is.null(alpha_inext_results[[stg]])) return(NULL)
    x <- alpha_inext_results[[stg]]$AsyEst
    x$stg <- stg
    x
  }))
  ##############################################################
  # Split into q = 0, q = 1 and q = 2
  ##############################################################
  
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
#sampling standardisation
sqs_diversity <- function(df){
  
  ############################################################
  # Calculate age for each assemblage
  ###########################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  ############################################################
  # Keep only variables needed for diversity calculation
  ###########################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, genus, abund))
  
  ############################################################
  # Split data by geological stage
  ############################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ############################################################
  # Convert each stage into a Genus x Collection matrix
  ############################################################
  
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
  ############################################################
  # Combine results from all stages
  ############################################################
  
  sqs_df <- do.call(rbind, lapply(names(sqs_inext_results), function(stg) {
    if (is.null(sqs_inext_results[[stg]])) return(NULL)
    x <- sqs_inext_results[[stg]]
    x$stg <- stg
    x
  }))
  ############################################################
  # Split into q = 0, q = 1 and q = 2
  ############################################################
  
  sqs_q0 <- sqs_df[
    sqs_df$Order.q == "0",
  ]
  
  sqs_q1 <- sqs_df[
    sqs_df$Order.q == "1",
  ]
  
  sqs_q2 <- sqs_df[
    sqs_df$Order.q == "2",
  ]
  
  ############################################################
  # Add assemblage ages
  ############################################################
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
  
  ############################################################
  #Return all three data frames
  ############################################################
  return(list(
    sqs_q0 = sqs_q0,
    sqs_q1 = sqs_q1,
    sqs_q2 = sqs_q2
  ))
}

################################################################################
#function for GAM fit

#Gam
GAM_fit <- function(df){
  
  fit <- gam(Estimator ~ s(age),#change to qD for subsampled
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

#read in data and filter only for terrestrial plants

plant <- read.csv("data/plant_abu.csv")
sort(unique(plant$stg))

################################################################################

#age attributions
plant$age <- (plant$max_ma + plant$min_ma)/2

#age
data("stages")
#abundnace data
plant$abund <- plant$abund.p
################################################################################

#get the results
plant_alpha <- alpha_diversity(plant)

#from now on read in the files
#plant_alpha <- read.csv("data/plant_alpha_div.csv")
# Hill q= 0
#plant_alpha_q0 <- plant_alpha$alpha_q0
# Hill q=1
plant_alpha_q1 <- plant_alpha$alpha_q1
# Hill q=2
#plant_alpha_q2 <- plant_alpha$alpha_q2
################################################################################
#save the diversity files
plant_alpha <- do.call(rbind, plant_alpha)
write.csv(plant_alpha, "data/plant_alpha_div.csv", row.names = F)
################################################################################
#get subsampled data for q=1
subsampled.p <- sqs_diversity(plant)

#read in the file from now on
#subsampled.p <- read.csv("data/plant_subsampled_alpha_div.csv")

# q=0
#subsampled_q0 <- subsampled.p$sqs_q0

# q=1
subsampled_q1 <- subsampled.p$sqs_q1

################################################################################
#save the diversity files
subsampled.p <- do.call(rbind, subsampled.p)
write.csv(subsampled.p, "data/plant_subsampled_alpha_div.csv", row.names = F)

################################################################################
#GAM results
#GAM fit
#get q0 data
#alphaq0.p_plot <- GAM_fit(plant_alpha_q0)
#alphaq0.p_GAM <- alphaq0.p_plot$GAM
#alphaq0.p_newdat <- alphaq0.p_plot$newdata
#alphaq0.p_pred <- alphaq0.p_plot$prediction
#summary(alphaq0.p_GAM)

#get q1 data
alphaq1.p_plot <- GAM_fit(plant_alpha_q1)
alphaq1.p_GAM <- alphaq1.p_plot$GAM
alphaq1.p_newdat <- alphaq1.p_plot$newdata
alphaq1.p_pred <- alphaq1.p_plot$prediction
summary(alphaq1.p_GAM)
#rH_plant <- lm(Estimator ~ age, data = plant_alpha_q1)
#summary(rH_plant)

#get q2 data
#alphaq2.p_plot <- GAM_fit(plant_alpha_q2)
#alphaq2.p_GAM <- alphaq2.p_plot$GAM
#alphaq2.p_newdat <- alphaq2.p_plot$newdata
#alphaq2.p_pred <- alphaq2.p_plot$prediction
#summary(alphaq2.p_GAM)

#get q0 data for subsampling
#sub.p_plot <- GAM_fit(subsampled_q0)
#sub.p_GAM <- sub.p_plot$GAM
#sub.p_newdat <- sub.p_plot$newdata
#sub.p_pred <- sub.p_plot$prediction
#summary(sub.p_GAM)

#get q1 data for subsampling
sub.p_plot <- GAM_fit(subsampled_q1)
sub.p_GAM <- sub.p_plot$GAM
sub.p_newdat <- sub.p_plot$newdata
sub.p_pred <- sub.p_plot$prediction
summary(sub.p_GAM)
#rH_subplant <- lm(qD~age, data=subsampled_q1)
#summary(rH_subplant)
################################################################################
################################################################################
#get the point of inflections for both
#get predictions for GAM fits
#take the derivatives to check minima and maxima 
#do it for q1
derivativeq1 <- derivatives(alphaq1.p_GAM, data = alphaq1.p_newdat)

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
age.der <- c(age.der, min(alphaq1.p_newdat$age))
age.der <- c(age.der, max(alphaq1.p_newdat$age))

#subset for increase and decrease
newddatq1_sub <- alphaq1.p_newdat[alphaq1.p_newdat$age %in% age.der,]
newddatq1_sub$deriv <- derivativeq1$.derivative[derivativeq1$age %in% age.der]
#note due to geological time scale derivative signs work opposite (+ is decreasing slope and vice versa)

#save this for analysis later
write.csv(newddatq1_sub, "data/plant_inc.csv", row.names = F)
################################################################################
derivativesq1 <- derivatives(sub.p_GAM, data = sub.p_newdat)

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
age.sder <- c(age.sder, min(sub.p_newdat$age))
age.sder <- c(age.sder, max(sub.p_newdat$age))
#subset for increase and decrease
newddatq1sqs_sub <- sub.p_newdat[sub.p_newdat$age %in% age.sder,]
newddatq1sqs_sub$deriv <- derivativesq1$.derivative[derivativesq1$age %in% age.sder]
#save this for analysis later
write.csv(newddatq1sqs_sub, "data/plant_subsampled_inc.csv", row.names = F)
################################################################################
#get intervals of significant increase and decreases from derivatives
derivativeq1$Hill <- "Q1"
derivativesq1$Hill <- "subQ1"

all_plant_derivative <- rbind(derivativeq1, derivativesq1) 

all_plant_derivative$significance <- NA

for (i in 1:nrow(all_plant_derivative)) {
  if (all_plant_derivative$.lower_ci[i] > 0 || all_plant_derivative$.upper_ci[i] < 0) {
    all_plant_derivative$significance[i] <- "Significant"
  } else {
    all_plant_derivative$significance[i] <- "Non-Significant"
  }
}
################################################################################
#add these points of significance to the respective GAM fits
#q1
q1_signi <- subset(all_plant_derivative, Hill == "Q1", c(age, significance))
alphaq1.p_newdat <- merge(q1_signi, alphaq1.p_newdat, by = "age")
# Make sure the data is sorted by age after merge()
alphaq1.p_newdat <- alphaq1.p_newdat[order(alphaq1.p_newdat$age), ]

#subq1
subq1_signi <- subset(all_plant_derivative, Hill == "subQ1", c(age, significance))
sub.p_newdat <- merge(subq1_signi, sub.p_newdat, by = "age")
# Make sure the data is sorted by age after merge()
sub.p_newdat <- sub.p_newdat[order(sub.p_newdat$age), ]

################################################################################
#for plots
#also get a density distribution of data
density <-density(plant_alpha_q1$age)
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
viridis_1       <- viridis_colors[70] 
viridis_2        <- viridis_colors[5]
################################################################################
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(430, 0), 
  ylim = c(0, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(plant_alpha_q1$age, plant_alpha_q1$Estimator, col = adjustcolor(viridis_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1.p_newdat$age,
    rev(alphaq1.p_newdat$age)
  ),
  c(
    alphaq1.p_newdat$upper,
    rev(alphaq1.p_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig1 <- alphaq1.p_newdat$significance != "Non-Significant"
s1   <- which(sig1[-length(sig1)] & sig1[-1])

if (length(s1) > 0) {
  px1 <- c(rbind(alphaq1.p_newdat$age[s1],   alphaq1.p_newdat$age[s1 + 1],
                 alphaq1.p_newdat$age[s1 + 1], alphaq1.p_newdat$age[s1], NA))
  py1 <- c(rbind(alphaq1.p_newdat$upper[s1], alphaq1.p_newdat$upper[s1 + 1],
                 alphaq1.p_newdat$lower[s1 + 1], alphaq1.p_newdat$lower[s1], NA))
  polygon(px1, py1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  alphaq1.p_newdat$age,
  alphaq1.p_newdat$fit,
  col = viridis_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q1 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(430, 0),
  ylim = c(0, 6), 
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
    sub.p_newdat$age,
    rev(sub.p_newdat$age)
  ),
  c(
    sub.p_newdat$upper,
    rev(sub.p_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sigsub1 <- sub.p_newdat$significance != "Non-Significant"
s1sub   <- which(sigsub1[-length(sigsub1)] & sigsub1[-1])

if (length(s1sub) > 0) {
  pxsub1 <- c(rbind(sub.p_newdat$age[s1sub],   sub.p_newdat$age[s1sub + 1],
                    sub.p_newdat$age[s1sub + 1], sub.p_newdat$age[s1sub], NA))
  pysub1 <- c(rbind(sub.p_newdat$upper[s1sub], sub.p_newdat$upper[s1sub + 1],
                    sub.p_newdat$lower[s1sub + 1], sub.p_newdat$lower[s1sub], NA))
  polygon(pxsub1, pysub1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}


# GAM trend
lines(
  sub.p_newdat$age,
  sub.p_newdat$fit,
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
  "Alpha Diversity: Terrestrial Plants",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
################################################################################
#Compare the flowering and non flowering plants