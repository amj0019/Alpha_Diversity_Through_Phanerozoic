#marine alpha diversity (Hill - q=0,1,2)

#set the working directory
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
library(iNEXT) # iNext from Hsieh et al.
library(mgcv)
library(gratia)
library(divDyn)
library(viridis)

################################################################################
#load in the functions

#-------------------------------------------------------------------------------
#function for calculating the alpha diversity
#purposefully sorted by stage so it can later be used for binning
alpha_diversity <- function(df){
  
  ###########################################################
  #Calculate age for each assemblage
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
  #Add assemblage ages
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
  
  ###########################################################
  #  Calculate age for each assemblage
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
  #  Combine results from all stages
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
#upload the dataset
#marine
marine <- read.csv("data/marine_abu.csv")

#marine age attributions
marine$age <- (marine$max_ma + marine$min_ma)/2
marine <- subset(marine, age < 538)

#abundance data
marine$abund <- marine$abund.m
#age data
data(stages)

################################################################################
#get the results
marine_alpha <- alpha_diversity(marine)

#read in the data 
#marine_alpha <- read.csv("data/marine_alpha_div.csv")


# Hill q= 0
marine_alpha_q0 <- marine_alpha$alpha_q0
# Hill q=1
marine_alpha_q1 <- marine_alpha$alpha_q1
# Hill q=2
marine_alpha_q2 <- marine_alpha$alpha_q2

################################################################################
#save this diversity metrics
marine_alpha <- do.call(rbind, marine_alpha)
write.csv(marine_alpha, "data/marine_alpha_div.csv", row.names = F)
################################################################################

#get subsampled data for q=0

subsampled.m <- sqs_diversity(marine)
#read in the file
#subsampled.m <- read.csv("data/marine_subsampled_alpha_div.csv")
# q=0, 1
subsampled_q0 <- subsampled.m$sqs_q0
subsampled_q1 <- subsampled.m$sqs_q1
################################################################################
#save this diversity metrics
subsampled.m <- do.call(rbind, subsampled.m)
write.csv(subsampled.m, "data/marine_subsampled_alpha_div.csv", row.names = F)
################################################################################
#GAM results
#GAM fit
#get q0 data
alphaq0.m_plot <- GAM_fit(marine_alpha_q0)
alphaq0.m_GAM <- alphaq0.m_plot$GAM
alphaq0.m_newdat <- alphaq0.m_plot$newdata
alphaq0.m_pred <- alphaq0.m_plot$prediction
summary(alphaq0.m_GAM)

#get q1 data
alphaq1.m_plot <- GAM_fit(marine_alpha_q1)
alphaq1.m_GAM <- alphaq1.m_plot$GAM
alphaq1.m_newdat <- alphaq1.m_plot$newdata
alphaq1.m_pred <- alphaq1.m_plot$prediction
summary(alphaq1.m_GAM)

#get q2 data
alphaq2.m_plot <- GAM_fit(marine_alpha_q2)
alphaq2.m_GAM <- alphaq2.m_plot$GAM
alphaq2.m_newdat <- alphaq2.m_plot$newdata
alphaq2.m_pred <- alphaq2.m_plot$prediction
summary(alphaq2.m_GAM)

################################################################################
#get predictions for GAM fits
#take the first derivatives to check minima and maxima and the statistical significance of their change
#do it for q0
derivativeq0 <- derivatives(alphaq0.m_GAM, data = alphaq0.m_newdat, interval = "simultaneous")

age.der <- vector()
#der.der <- vector()
der <- derivativeq0$.derivative

for (i in 1:(length(der) - 1)){
  point <- der[i]
  point1 <- der[i+1]
  if(sign(point) != sign(point1)){
    age.der <- c(age.der, derivativeq0$age[i])
  }
}

#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.der <- c(age.der, min(alphaq0.m_newdat$age))
age.der <- c(age.der, max(alphaq0.m_newdat$age))
#subset for increase and decrease
newddatq0_sub <- alphaq0.m_newdat[alphaq0.m_newdat$age %in% age.der,]
newddatq0_sub$deriv <- derivativeq0$.derivative[derivativeq0$age %in% age.der]
newddatq0_sub$Hill <- "Q0"
#note due to geological time scale derivative signs work opposite (+ is decreasing slope and vice versa)

################################################################################
#do it for q1
derivativeq1 <- derivatives(alphaq1.m_GAM, data = alphaq1.m_newdat, interval = "simultaneous")

age.der <- vector()
#der.der <- vector()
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
age.der <- c(age.der, min(alphaq1.m_newdat$age))
age.der <- c(age.der, max(alphaq1.m_newdat$age))
#subset for increase and decrease
newddatq1_sub <- alphaq1.m_newdat[alphaq1.m_newdat$age %in% age.der,]
newddatq1_sub$deriv <- derivativeq1$.derivative[derivativeq1$age %in% age.der]
newddatq1_sub$Hill <- "Q1"
#note due to geological time scale derivative signs work opposite (+ is decreasing slope and vice versa)

#save this for analysis later
#write.csv(newddatq1_sub, "data/marine_incq1.csv", row.names = F)
################################################################################
#do it for q1
derivativeq2 <- derivatives(alphaq2.m_GAM, data = alphaq2.m_newdat, interval = "simultaneous")

age.der <- vector()
#der.der <- vector()
der <- derivativeq2$.derivative

for (i in 1:(length(der) - 1)){
  point <- der[i]
  point1 <- der[i+1]
  if(sign(point) != sign(point1)){
    age.der <- c(age.der, derivativeq2$age[i])
  }
}

#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.der <- c(age.der, min(alphaq2.m_newdat$age))
age.der <- c(age.der, max(alphaq2.m_newdat$age))
#subset for increase and decrease
newddatq2_sub <- alphaq2.m_newdat[alphaq2.m_newdat$age %in% age.der,]
newddatq2_sub$deriv <- derivativeq2$.derivative[derivativeq2$age %in% age.der]
newddatq2_sub$Hill <- "Q2"
#note due to geological time scale derivative signs work opposite (+ is decreasing slope and vice versa)

################################################################################
#get q0 data for subsampling
sub.m_plot <- GAM_fit(subsampled_q0)
sub.m_GAM <- sub.m_plot$GAM
sub.m_newdat <- sub.m_plot$newdata
sub.m_pred <- sub.m_plot$prediction
summary(sub.m_GAM)

#get q1 data for subsampling
sub.m1_plot <- GAM_fit(subsampled_q1)
sub.m1_GAM <- sub.m1_plot$GAM
sub.m1_newdat <- sub.m1_plot$newdata
sub.m1_pred <- sub.m1_plot$prediction
summary(sub.m1_GAM)
################################################################################
#again get the increase decrease for this
#get predictions for GAM fits
#take the derivatives to check minima and maxima 
#do fir q0
derivativesq0 <- derivatives(sub.m_GAM, data = sub.m_newdat)

age.sder <- vector()
der.s <- derivativesq0$.derivative

for (i in 1:(length(der.s) - 1)){
  point <- der.s[i]
  point1 <- der.s[i+1]
  if(sign(point) != sign(point1)){
    age.sder <- c(age.sder, derivativesq0$age[i])
  }
}
#we need age values for all these ages plus one at the most recent
#get the most recent age 
age.sder <- c(age.sder, min(sub.m_newdat$age))
age.sder <- c(age.sder, max(sub.m_newdat$age))
#subset for increase and decrease
newddatq0sqs_sub <- sub.m_newdat[sub.m_newdat$age %in% age.sder,]
newddatq0sqs_sub$deriv <- derivativesq0$.derivative[derivativesq0$age %in% age.sder]
newddatq0sqs_sub$Hill <- "subQ0"
################################################################################
#combine these data together for later analysis of comparison of increases, timing and durations
all_marine_inc <- rbind(newddatq0_sub, newddatq0sqs_sub, newddatq1_sub, newddatq2_sub)

#save the file
write.csv(all_marine_inc, "data/marine_increases_analysis.csv", row.names = F)
################################################################################
#do it for q1
derivativesq1 <- derivatives(sub.m1_GAM, data = sub.m1_newdat)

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
age.sder <- c(age.sder, min(sub.m1_newdat$age))
age.sder <- c(age.sder, max(sub.m1_newdat$age))
#subset for increase and decrease
newddatq1sqs_sub <- sub.m1_newdat[sub.m1_newdat$age %in% age.sder,]
newddatq1sqs_sub$deriv <- derivativesq1$.derivative[derivativesq1$age %in% age.sder]
#save this for analysis later
write.csv(newddatq1sqs_sub, "data/marine_subsampled_inc.csv", row.names = F)
################################################################################
#get intervals of significant increase and decreases from derivatives
derivativeq0$Hill <- "Q0"
derivativesq0$Hill <- "subQ0"
derivativeq1$Hill <- "Q1"
derivativeq2$Hill <- "Q2"

all_marine_derivative <- rbind(derivativeq0, derivativesq0, derivativeq1, derivativeq2) 

all_marine_derivative$significance <- NA

for (i in 1:nrow(all_marine_derivative)) {
  if (all_marine_derivative$.lower_ci[i] > 0 || all_marine_derivative$.upper_ci[i] < 0) {
    all_marine_derivative$significance[i] <- "Significant"
  } else {
    all_marine_derivative$significance[i] <- "Non-Significant"
  }
}
################################################################################
#add these points of significance to the respective GAM fits
#q0
q0_signi <- subset(all_marine_derivative, Hill == "Q0", c(age, significance))
alphaq0.m_newdat <- merge(q0_signi, alphaq0.m_newdat, by = "age")
# Make sure the data is sorted by age after merge()
alphaq0.m_newdat <- alphaq0.m_newdat[order(alphaq0.m_newdat$age), ]

#subq0
subq0_signi <- subset(all_marine_derivative, Hill == "subQ0", c(age, significance))
sub.m_newdat <- merge(subq0_signi, sub.m_newdat, by = "age")
# Make sure the data is sorted by age after merge()
sub.m_newdat <- sub.m_newdat[order(sub.m_newdat$age), ]

#q1
q1_signi <- subset(all_marine_derivative, Hill == "Q1", c(age, significance))
alphaq1.m_newdat <- merge(q1_signi, alphaq1.m_newdat, by = "age")
# Make sure the data is sorted by age after merge()
alphaq1.m_newdat <- alphaq1.m_newdat[order(alphaq1.m_newdat$age), ]

#q2
q2_signi <- subset(all_marine_derivative, Hill == "Q2", c(age, significance))
alphaq2.m_newdat <- merge(q2_signi, alphaq2.m_newdat, by = "age")
# Make sure the data is sorted by age after merge()
alphaq2.m_newdat <- alphaq2.m_newdat[order(alphaq2.m_newdat$age), ]
################################################################################
#for plots
#also get a density distribution of data
density <-density(marine_alpha_q1$age)
plot(density$x, density$y, main = "Density of Collections (Samples) through time"
     ,xlab= "Age (Ma)", ylab = "Density")
################################################################################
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
turbo_1       <- turbo_colors[90] 
turbo_2        <- turbo_colors[15]
################################################################################
#Q0 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(0, 35),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 0)")
)

#points
points(marine_alpha_q0$age, marine_alpha_q0$Estimator, col = adjustcolor(turbo_1, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq0.m_newdat$age,
    rev(alphaq0.m_newdat$age)
  ),
  c(
    alphaq0.m_newdat$upper,
    rev(alphaq0.m_newdat$lower)
  ),
  col = adjustcolor(turbo_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig0 <- alphaq0.m_newdat$significance != "Non-Significant"
s0   <- which(sig0[-length(sig0)] & sig0[-1])

if (length(s0) > 0) {
  px0 <- c(rbind(alphaq0.m_newdat$age[s0],   alphaq0.m_newdat$age[s0 + 1],
                alphaq0.m_newdat$age[s0 + 1], alphaq0.m_newdat$age[s0], NA))
  py0 <- c(rbind(alphaq0.m_newdat$upper[s0], alphaq0.m_newdat$upper[s0 + 1],
                alphaq0.m_newdat$lower[s0 + 1], alphaq0.m_newdat$lower[s0], NA))
  polygon(px0, py0, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  alphaq0.m_newdat$age,
  alphaq0.m_newdat$fit,
  col = turbo_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q0 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(0, 10),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Subsampled diversity (q = 0)")
)
#points
points(subsampled_q0$age, subsampled_q0$qD, col = adjustcolor(turbo_1, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    sub.m_newdat$age,
    rev(sub.m_newdat$age)
  ),
  c(
    sub.m_newdat$upper,
    rev(sub.m_newdat$lower)
  ),
  col = adjustcolor(turbo_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig_sub0 <- sub.m_newdat$significance != "Non-Significant"
s_sub0   <- which(sig_sub0[-length(sig_sub0)] & sig_sub0[-1])

if (length(s_sub0) > 0) {
  px_sub0 <- c(rbind(sub.m_newdat$age[s_sub0],   sub.m_newdat$age[s_sub0 + 1],
                sub.m_newdat$age[s_sub0 + 1], sub.m_newdat$age[s_sub0], NA))
  py_sub0 <- c(rbind(sub.m_newdat$upper[s_sub0], sub.m_newdat$upper[s_sub0 + 1],
                sub.m_newdat$lower[s_sub0 + 1], sub.m_newdat$lower[s_sub0], NA))
  polygon(px_sub0, py_sub0, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  sub.m_newdat$age,
  sub.m_newdat$fit,
  col = turbo_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(0, 12),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(marine_alpha_q1$age, marine_alpha_q1$Estimator, col = adjustcolor(turbo_1, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1.m_newdat$age,
    rev(alphaq1.m_newdat$age)
  ),
  c(
    alphaq1.m_newdat$upper,
    rev(alphaq1.m_newdat$lower)
  ),
  col = adjustcolor(turbo_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig1 <- alphaq1.m_newdat$significance != "Non-Significant"
s1   <- which(sig1[-length(sig1)] & sig1[-1])

if (length(s1) > 0) {
  px1 <- c(rbind(alphaq1.m_newdat$age[s1],   alphaq1.m_newdat$age[s1 + 1],
                alphaq1.m_newdat$age[s1 + 1], alphaq1.m_newdat$age[s1], NA))
  py1 <- c(rbind(alphaq1.m_newdat$upper[s1], alphaq1.m_newdat$upper[s1 + 1],
                alphaq1.m_newdat$lower[s1 + 1], alphaq1.m_newdat$lower[s1], NA))
  polygon(px1, py1, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  alphaq1.m_newdat$age,
  alphaq1.m_newdat$fit,
  col = turbo_2,
  lwd = 2
)

#-------------------------------------------------------------------------------
#Q2 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(0, 8),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 2)")
)
#points
points(marine_alpha_q2$age, marine_alpha_q2$Estimator, col = adjustcolor(turbo_1, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq2.m_newdat$age,
    rev(alphaq2.m_newdat$age)
  ),
  c(
    alphaq2.m_newdat$upper,
    rev(alphaq2.m_newdat$lower)
  ),
  col = adjustcolor(turbo_2, alpha.f = 0.3),
  border = NA
)

# Color the significant 95% CI sections black
sig2 <- alphaq2.m_newdat$significance != "Non-Significant"
s2   <- which(sig2[-length(sig2)] & sig2[-1])

if (length(s2) > 0) {
  px2 <- c(rbind(alphaq2.m_newdat$age[s2],   alphaq2.m_newdat$age[s2 + 1],
                alphaq2.m_newdat$age[s2 + 1], alphaq2.m_newdat$age[s2], NA))
  py2 <- c(rbind(alphaq2.m_newdat$upper[s2], alphaq2.m_newdat$upper[s2 + 1],
                alphaq2.m_newdat$lower[s2 + 1], alphaq2.m_newdat$lower[s2], NA))
  polygon(px2, py2, col = adjustcolor("black", alpha.f = 0.45), border = NA)
}

# GAM trend
lines(
  alphaq2.m_newdat$age,
  alphaq2.m_newdat$fit,
  col = turbo_2,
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
  "Alpha Diversity (Hill (q = 0, 1, 2))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Marine Realm",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
#############################################################

################################################################################
################################################################################

