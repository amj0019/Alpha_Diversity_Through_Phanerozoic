#effects of different taphonomic factors
remove(list = ls())
#terrestrial alpha diversity (Hill - q=0,1,2)

#set the working directory
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
library(iNEXT) # iNext from Hsieh et al.
library(mgcv)
library(divDyn)
library(viridis)

#read in required functions
################################################################################
#-------------------------------------------------------------------------------
#function for calculating the alpha diversity
#purposefully sorted by stage so it can later be used for binning
alpha_diversity <- function(df){
  
  ############################################################
  # Calculate age for each assemblage
  #############################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  #############################################################
  # Keep only variables needed for diversity calculation
  #############################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, genus, abund))
  
  #############################################################
  # Split data by geological stage
  #############################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  #############################################################
  # Convert each stage into a Genus x Collection matrix
  #############################################################
  
  alpha_data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ genus + collection_no, data = x))
    as.data.frame.matrix(tab)
  })
  
  #############################################################
  # Run iNEXT for each geological stage
  #############################################################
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
  #############################################################
  #  Split into q = 0, q = 1 and q = 2
  #############################################################
  
  alpha_q0 <- alpha_df[
    alpha_df$Diversity == "Species richness",
  ]
  
  alpha_q1 <- alpha_df[
    alpha_df$Diversity == "Shannon diversity",
  ]
  
  alpha_q2 <- alpha_df[
    alpha_df$Diversity == "Simpson diversity",
  ]
  
  # ############################################################
  #  Add assemblage ages
  # ############################################################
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
  
  #############################################################
  #  Return all three data frames
  # ############################################################
  return(list(
    alpha_q0 = alpha_q0,
    alpha_q1 = alpha_q1,
    alpha_q2 = alpha_q2
  ))
}
################################################################################
#function for GAM fit

#Gam
GAM_fit <- function(df){
  
  fit <- gam(Estimator ~ s(age),#change to qD for subsampled. k=5 for unlithified and poorly lithified of arhtropods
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
#geological age data
data("stages")
################################################################################
#part 1: Analysis of lithified, unlithified, poorly lithified trends

#load in the marine and terrestrial tetrapod datasets
marine <- read.csv("data/marine_abu.csv")
tetrapod <- read.csv("data/tetrapod_abu.csv")

#age assignments
#marine
marine$age <- (marine$max_ma + marine$min_ma)/2
marine <- subset(marine, age < 538) 

#tetrapod
tetrapod$age <- (tetrapod$max_ma + tetrapod$min_ma)/2

#abunace data
marine$abund <- marine$abund.m
tetrapod$abund <- tetrapod$abund.tet

################################################################################
#group into lithified, poorly lithified, and unlithified, other_lithology

#marine
lithified.m <- marine[which(marine$lithification1 == "lithified"),]
poorly_lithified.m <- marine[which(marine$lithification1 == "poorly lithified"),]
unlithified.m <- marine[which(marine$lithification1 == "unlithified"),]
other_lithification.m <- marine[!marine$lithification1 %in% c("lithified","unlithified","poorly lithified"),]

#terrestrial tetrapod
lithified.t <- tetrapod[which(tetrapod$lithification1 == "lithified"),]
poorly_lithified.t <- tetrapod[which(tetrapod$lithification1 == "poorly lithified"),]
unlithified.t <- tetrapod[which(tetrapod$lithification1 == "unlithified"),]
other_lithification.t <- tetrapod[!tetrapod$lithification1 %in% c("lithified","unlithified","poorly lithified"),]
################################################################################

#now get the alpha diversity results
#marine
lithified.m_results <- alpha_diversity(lithified.m)
poorly_lithified.m_results <- alpha_diversity(poorly_lithified.m)
unlithified.m_results <- alpha_diversity(unlithified.m)
other_lithification.m_results <- alpha_diversity(other_lithification.m)

#terrestrial tetrapods
lithified.t_results <- alpha_diversity(lithified.t)
poorly_lithified.t_results <- alpha_diversity(poorly_lithified.t)
unlithified.t_results <- alpha_diversity(unlithified.t)
other_lithification.t_results <- alpha_diversity(other_lithification.t)
################################################################################
# Hill number (q=1)
#marine
lithified.m.q1 <- lithified.m_results$alpha_q1
poorly_lithified.m.q1 <- poorly_lithified.m_results$alpha_q1
unlithified.m.q1 <- unlithified.m_results$alpha_q1
other_lithi.m_q1 <- other_lithification.m_results$alpha_q1

#tetrapods
lithified.t.q1 <- lithified.t_results$alpha_q1
poorly_lithified.t.q1 <- poorly_lithified.t_results$alpha_q1
unlithified.t.q1 <- unlithified.t_results$alpha_q1
other_lithi.t_q1 <- other_lithification.t_results$alpha_q1
################################################################################
#GAM fit
#get lithified data
lithified.m_plot <- GAM_fit(lithified.m.q1)
lithified.m_GAM <- lithified.m_plot$GAM
lithified.m_newdat <- lithified.m_plot$newdata
lithified.m_pred <- lithified.m_plot$prediction

#get poorly lithified data
poorly_lithified.m_plot <- GAM_fit(poorly_lithified.m.q1)
poorly_lithified.m_GAM <- poorly_lithified.m_plot$GAM
poorly_lithified.m_newdat <- poorly_lithified.m_plot$newdata
poorly_lithified.m_pred <- poorly_lithified.m_plot$prediction

#get unlithified data
unlithified.m_plot <- GAM_fit(unlithified.m.q1)
unlithified.m_GAM <- unlithified.m_plot$GAM
unlithified.m_newdat <- unlithified.m_plot$newdata
unlithified.m_pred <- unlithified.m_plot$prediction

#get unlithified data
other_lithi.m_plot <- GAM_fit(other_lithi.m_q1)
other_lithi.m_GAM <- other_lithi.m_plot$GAM
other_lithi.m_newdat <- other_lithi.m_plot$newdata
other_lithi.m_pred <- other_lithi.m_plot$prediction

################################################################################
#GAM fit
#get lithified data
#terrestrial tetrapods
lithified.t_plot <- GAM_fit(lithified.t.q1)
lithified.t_GAM <- lithified.t_plot$GAM
lithified.t_newdat <- lithified.t_plot$newdata
lithified.t_pred <- lithified.t_plot$prediction

#get poorly lithified data
poorly_lithified.t_plot <- GAM_fit(poorly_lithified.t.q1)
poorly_lithified.t_GAM <- poorly_lithified.t_plot$GAM
poorly_lithified.t_newdat <- poorly_lithified.t_plot$newdata
poorly_lithified.t_pred <- poorly_lithified.t_plot$prediction

#get unlithified data
unlithified.t_plot <- GAM_fit(unlithified.t.q1)
unlithified.t_GAM <- unlithified.t_plot$GAM
unlithified.t_newdat <- unlithified.t_plot$newdata
unlithified.t_pred <- unlithified.t_plot$prediction

#get unlithified data
other_lithi.t_plot <- GAM_fit(other_lithi.t_q1)
other_lithi.t_GAM <- other_lithi.t_plot$GAM
other_lithi.t_newdat <- other_lithi.t_plot$newdata
other_lithi.t_pred <- other_lithi.t_plot$prediction

################################################################################
#plot
############################################################
# 2 x 2 GAM TREND FIGURE
# Alpha Diversity (Hill q = 1)
############################################################

# Open plotting window
x11(width = 10, height = 8)

# Set up 2 x 2 layout
par(
  mfrow = c(2, 2),
  mar = c(2.5, 3.5, 2.5, 1),
  oma = c(4, 4, 3, 1)
)


############################################################
# COLOURS
############################################################

viridis <- viridis(100)

viridis_1 <- viridis[10]   # Lithified
viridis_2 <- viridis[50]   # Unlithified
viridis_3 <- viridis[80]   # Poorly Lithified
viridis_4 <- viridis[95]   # Other Lithification


############################################################
# 1. LITHIFIED
############################################################
#changge the .m to .t for tetrapods for all plots
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #330 for tetrapods, 538 for marine
  ylim = c(0, 20),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Lithified")
)

# Confidence interval
polygon(
  c(
    lithified.m_newdat$age,
    rev(lithified.m_newdat$age) 
  ),
  c(
    lithified.m_newdat$upper,
    rev(lithified.m_newdat$lower)
  ),
  col = adjustcolor(viridis_1, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  lithified.m_newdat$age,
  lithified.m_newdat$fit,
  col = viridis_1,
  lwd = 2
)


############################################################
# 2. POORLY LITHIFIED
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #330 for tetrapods, 538 for marine
  ylim = c(0, 20),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Poorly Lithified")
)

# Confidence interval
polygon(
  c(
    poorly_lithified.m_newdat$age,
    rev(poorly_lithified.m_newdat$age)
  ),
  c(
    poorly_lithified.m_newdat$upper,
    rev(poorly_lithified.m_newdat$lower)
  ),
  col = adjustcolor(viridis_3, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  poorly_lithified.m_newdat$age,
  poorly_lithified.m_newdat$fit,
  col = viridis_3,
  lwd = 2
)


############################################################
# 3. UNLITHIFIED
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #330 for tetrapods, 538 for marine
  ylim = c(0, 20),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Unlithified")
)

# Confidence interval
polygon(
  c(
    unlithified.m_newdat$age,
    rev(unlithified.m_newdat$age)
  ),
  c(
    unlithified.m_newdat$upper,
    rev(unlithified.m_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  unlithified.m_newdat$age,
  unlithified.m_newdat$fit,
  col = viridis_2,
  lwd = 2
)


############################################################
# 4. OTHER LITHIFICATION
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #330 for tetrapods, 538 for marine
  ylim = c(0, 20),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Other Lithification")
)

# Confidence interval
polygon(
  c(
    other_lithi.m_newdat$age,
    rev(other_lithi.m_newdat$age)
  ),
  c(
    other_lithi.m_newdat$upper,
    rev(other_lithi.m_newdat$lower)
  ),
  col = adjustcolor(viridis_4, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  other_lithi.m_newdat$age,
  other_lithi.m_newdat$fit,
  col = viridis_4,
  lwd = 2
)


############################################################
# LEGEND
############################################################

legend(
  "topright",
  legend = c(
    "Lithified",
    "Poorly Lithified",
    "Unlithified",
    "Other Lithification"
  ),
  col = c(
    viridis_1,
    viridis_3,
    viridis_2,
    viridis_4
  ),
  lwd = 2,
  bty = "n",
  cex = 0.8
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
  "Alpha Diversity (Hill q = 1)",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Diversity trends for different lithification (Marine)", #change to terrestrial tetrapods
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)

################################################################################
################################################################################

#now test if lithification actually affects the diversity trends

#marine
unlithified.m.q1$lithification <- rep("unlithified", nrow(unlithified.m.q1))
poorly_lithified.m.q1$lithification <- rep("poorly lithified", nrow(poorly_lithified.m.q1))
lithified.m.q1$lithification <- rep("lithified", nrow(lithified.m.q1))
other_lithi.m_q1$lithification <- rep("other lithification", nrow(other_lithi.m_q1))

#terrestrial tetrapods
unlithified.t.q1$lithification <- rep("unlithified", nrow(unlithified.t.q1))
poorly_lithified.t.q1$lithification <- rep("poorly lithified", nrow(poorly_lithified.t.q1))
lithified.t.q1$lithification <- rep("lithified", nrow(lithified.t.q1))
other_lithi.t_q1$lithification <- rep("other lithification", nrow(other_lithi.t_q1))

################################################################################
#now prepare two datasets based on emergence of ulithified lithification
#this is done to avoid the temporal structure of the lithification itself
min(unlithified.m.q1$stg) #56 Upper Triassic- Carnian

combined.m <- rbind(poorly_lithified.m.q1, lithified.m.q1, other_lithi.m_q1)
before_Carnian <- subset(combined.m, stg < 56)
after_Carnian <- subset(combined.m, stg >= 56)
after_Carnian <- rbind(after_Carnian, unlithified.m.q1)

#convert the categories into factors
#before Carnian
before_Carnian$lithification <- factor(
  before_Carnian$lithification, 
  levels = c("lithified", "poorly lithified","other lithification") # explicitly set order / baseline
)
after_Carnian$lithification <- factor(
  after_Carnian$lithification, 
  levels = c("lithified", "poorly lithified", "unlithified", "other lithification") # explicitly set order / baseline
)
################################################################################
#now model GAMs to see if lithification affects the diversity trends
#before Carnian
#Null model
# 1. Null model
m0 <- gam(
  Estimator ~ 1,
  family = Gamma(link = "log"),
  data = before_Carnian,
  method = "ML"
)
#Diversity just with time

m_time <- gam(
  Estimator ~ s(age, k = 20),
  family = Gamma(link = "log"),
  data = before_Carnian,
  method = "ML"
)
#Diversity just with lithification

m_lithification <- gam(
  Estimator ~ lithification,
  family = Gamma(link = "log"),
  data = before_Carnian,
  method = "ML"
)

#both time and lithology
m_both_1 <- gam(
  Estimator ~ lithification + s(age, k = 20),
  family = Gamma(link = "log"),
  data = before_Carnian,
  method = "ML"
)

#both time and lithology
m_both_2 <- gam(
  Estimator ~ lithification + s(age, by= lithification),
  family = Gamma(link = "log"),
  data = before_Carnian,
  method = "ML"
)

################################################################################
#check the AIC values
AIC(m0, m_time, m_lithification, m_both_1, m_both_2)

# m_time has the lowest AIC value 24596.51
#ANOVA tests
#does adding lithology add anything
anova(m_time, m_both_1, test = "F")
anova(m_time, m_both_2, test = "F")

#p = 0.32 adding lithification does not significantly improve the fit

#does adding time add anything
anova(m_lithification, m_both_1, test = "F")


#p < 2.2e-16 adding time does significantly improve the fit
summary(m_time)
summary(m_lithification)
summary(m_both_1)
summary(m_both_2)
summary(m0)
################################################################################
#now for after Carnian when unlithified comes into picture
#after Carnian
#Null model
# 1. Null model
m0 <- gam(
  Estimator ~ 1,
  data = after_Carnian,
  family = Gamma(link = "log"),
  method = "ML"
)
#Diversity just with time

m_time <- gam(
  Estimator ~ s(age, k = 20),
  data = after_Carnian,
  family = Gamma(link = "log"),
  method = "ML"
)
#Diversity just with lithification

m_lithification <- gam(
  Estimator ~ lithification,
  data = after_Carnian,
  family = Gamma(link = "log"),
  method = "ML"
)

#both time and lithology
m_both_1 <- gam(
  Estimator ~ lithification + s(age),
  data = after_Carnian,
  family = Gamma(link = "log"),
  method = "ML"
)

#both time and lithology
m_both_2 <- gam(
  Estimator ~ lithification + s(age, by= lithification),
  data = after_Carnian,
  family = Gamma(link = "log"),
  method = "ML"
)

################################################################################
#check the AIC values
AIC(m0, m_time, m_lithification, m_both_1, m_both_2)

# m_time has the lowest AIC value 24596.51
#ANOVA tests
#does adding lithology add anything
anova(m_time, m_both_1, test = "F")

#p = 0.32 adding lithification does not significantly improve the fit

#does adding time add anything
anova(m_lithification, m_both_1, test = "F")

#p < 2.2e-16 adding time does significantly improve the fit
summary(m0)
summary(m_lithification)
summary(m_time)
summary(m_both_1)
summary(m_both_2)
################################################################################
#same process for terrestrial tetrapods
min(unlithified.t.q1$stg) #65 Middle Jurassic Bathonian stage

combined.t <- rbind(poorly_lithified.t.q1, lithified.t.q1, other_lithi.t_q1)
before_Bathonian <- subset(combined.t, stg < 65)
after_Bathonian <- subset(combined.t, stg >= 65)
after_Bathonian <- rbind(after_Bathonian, unlithified.t.q1)

#convert the categories into factors
#before Carnian
before_Bathonian$lithification <- factor(
  before_Bathonian$lithification, 
  levels = c("lithified", "poorly lithified","other lithification") # explicitly set order / baseline
)
after_Bathonian$lithification <- factor(
  after_Bathonian$lithification, 
  levels = c("lithified", "poorly lithified", "unlithified", "other lithification") # explicitly set order / baseline
)
################################################################################
#now model GAMs to see if lithification affects the diversity trends
#before Carnian
#Null model
# 1. Null model
m0 <- gam(
  Estimator ~ 1,
  family = Gamma(link = "log"),
  data = before_Bathonian,
  method = "ML"
)
#Diversity just with time

m_time <- gam(
  Estimator ~ s(age, k = 20),
  family = Gamma(link = "log"),
  data = before_Bathonian,
  method = "ML"
)
#Diversity just with lithification

m_lithification <- gam(
  Estimator ~ lithification,
  family = Gamma(link = "log"),
  data = before_Bathonian,
  method = "ML"
)

#both time and lithology
m_both_1 <- gam(
  Estimator ~ lithification + s(age, k = 20),
  family = Gamma(link = "log"),
  data = before_Bathonian,
  method = "ML"
)

#both time and lithology
m_both_2 <- gam(
  Estimator ~ lithification + s(age, by=lithification),
  family = Gamma(link = "log"),
  data = before_Bathonian,
  method = "ML"
)

################################################################################
#check the AIC values
AIC(m0, m_time, m_lithification, m_both_1, m_both_2)

# m_time has the lowest AIC value 24596.51
#ANOVA tests
#does adding lithology add anything
anova(m_time, m_both_1, test = "F")

#p = 0.32 adding lithification does not significantly improve the fit

#does adding time add anything
anova(m_lithification, m_both_1, test = "F")

#p < 2.2e-16 adding time does significantly improve the fit

summary(m0)
summary(m_time)
summary(m_lithification)
summary(m_both_1)
summary(m_both_2)
################################################################################
#now for after Bathonian when unlithified comes into picture
#after Bathonian
#Null model
# 1. Null model
m0 <- gam(
  Estimator ~ 1,
  data = after_Bathonian,
  family = Gamma(link = "log"),
  method = "ML"
)
#Diversity just with time

m_time <- gam(
  Estimator ~ s(age, k = 20),
  family = Gamma(link = "log"),
  data = after_Bathonian,
  method = "ML"
)
#Diversity just with lithification

m_lithification <- gam(
  Estimator ~ lithification,
  family = Gamma(link = "log"),
  data = after_Bathonian,
  method = "ML"
)

#both time and lithology
m_both_1 <- gam(
  Estimator ~ lithification + s(age, k = 20),
  family = Gamma(link = "log"),
  data = after_Bathonian,
  method = "ML"
)

#both time and lithology
m_both_2 <- gam(
  Estimator ~ lithification + s(age, by = lithification),
  family = Gamma(link = "log"),
  data = after_Bathonian,
  method = "ML"
)
################################################################################
#check the AIC values
AIC(m0, m_time, m_lithification, m_both_1, m_both_2)

# m_time has the lowest AIC value 24596.51
#ANOVA tests
#does adding lithology add anything
anova(m_time, m_both_1, test = "F")

#p = 0.32 adding lithification does not significantly improve the fit

#does adding time add anything
anova(m_lithification, m_both_1, test = "F")

#p < 2.2e-16 adding time does significantly improve the fit
summary(m0)
summary(m_lithification)
summary(m_time)
summary(m_both_1)
summary(m_both_2)

################################################################################
###now analysis for insects - based on preservation amber vs non amber##########
#remove the previous data and then add the arthropods. Run the functions again
#remove(list = ls())

#stage data
data("stages")
################################################################################
#prpare data
#load the arthropod data
arthropod <- read.csv("data/arthropod_abu.csv")

#age assignment
arthropod$age <- (arthropod$max_ma + arthropod$min_ma)/2

#abundance data
arthropod$abund <- arthropod$abund.art

## create two groups based on lithology (preservation)
amber <- arthropod[which(arthropod$lithology1 == "amber"),]
non_amber <- arthropod[which(arthropod$lithology1 != "amber"),]

################################################################################
#result of alpha calculation
#amber

amber_results <- alpha_diversity(amber)
#hill numbers
#for now only need q1
#amber_alpha_q0 <- amber_results$alpha_q0
amber_alpha_q1 <- amber_results$alpha_q1
#amber_alpha_q2 <- amber_results$alpha_q2

#-------------------------------------------------------------------------------
#alpha results for non amber
non_amber_results <- alpha_diversity(non_amber)

#Hill numbers
#for now only need q1
#non_amber_alpha_q0 <- amber_results$alpha_q0
non_amber_alpha_q1 <- non_amber_results$alpha_q1
#non_amber_alpha_q2 <- amber_results$alpha_q2

################################################################################
#GAM fit
#plot
#separate fit for GAM

#get amber data
amber_plot <- GAM_fit(amber_alpha_q1)
amber_GAM <- amber_plot$GAM
amber_newdat <- amber_plot$newdata
amber_pred <- amber_plot$prediction

####################################
#non amber
non_amber_plot <- GAM_fit(non_amber_alpha_q1)
non_amber_GAM <- non_amber_plot$GAM
non_amber_newdat <- non_amber_plot$newdata
non_amber_pred <- non_amber_plot$prediction

###################################
#plot

# Open plotting window
x11(width = 10, height = 5.5)

# Set up 1 x 2 layout
par(
  mfrow = c(1, 2),
  mar = c(3.5, 4, 3, 1),  # bottom, left, top, right
  oma = c(4, 4, 3, 0)
)


############################################################
# COLOURS
############################################################

viridis <- magma(100)

viridis_1 <- viridis[30]   # amber
viridis_2 <- viridis[70]   # non amber


############################################################
# 1. AMBER
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(390, 0),
  ylim = c(0, 150),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Amber")
)

# Confidence interval
polygon(
  c(
    amber_newdat$age,
    rev(amber_newdat$age)
  ),
  c(
    amber_newdat$upper,
    rev(amber_newdat$lower)
  ),
  col = adjustcolor(viridis_1, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  amber_newdat$age,
  amber_newdat$fit,
  col = viridis_1,
  lwd = 2
)


############################################################
# 2. NON AMBER
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(390, 0),
  ylim = c(0, 150),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Non Amber")
)

# Confidence interval
polygon(
  c(
    non_amber_newdat$age,
    rev(non_amber_newdat$age)
  ),
  c(
    non_amber_newdat$upper,
    rev(non_amber_newdat$lower)
  ),
  col = adjustcolor(viridis_2, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  non_amber_newdat$age,
  non_amber_newdat$fit,
  col = viridis_2,
  lwd = 2
)
############################################################
# LEGEND
############################################################

legend(
  "topright",
  legend = c(
    "Amber",
    "Non Amber"
  ),
  col = c(
    viridis_1,
    viridis_2
  ),
  lwd = 2,
  bty = "n",
  cex = 0.8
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
  "Alpha Diversity (Hill q = 1)",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Diversity trends for different lithologies (Amber and Non Amber)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
#test if the three curves differ overall
#combine all three
#before that add a column in each for lithology
amber_alpha_q1$lithology <- rep("amber", nrow(amber_alpha_q1))
non_amber_alpha_q1$lithology <- rep("non_amber", nrow(non_amber_alpha_q1))

#check when amber appears
min(amber_alpha_q1$stg) #73 Lower Cretaceous Barremian

#make two groups (before and after Barremian)

before_Barremian <- subset(non_amber_alpha_q1, stg < 73)
after_Barremian <- subset(non_amber_alpha_q1, stg >= 73)
after_Barremian <- rbind(after_Barremian, amber_alpha_q1)

#treat the lithology as factors
#before Carnian
before_Barremian$lithology <- factor(
  before_Barremian$lithology
)
after_Barremian$lithology <- factor(
  after_Barremian$lithology, 
  levels = c("non_amber", "amber")
)

################################################################################
#test the GAM fits
#checking only for after Barremian makes sense because before there is only one lithology present
# Model 0 (Null)
m0 <- gam(Estimator ~ 1, 
              data = after_Barremian,
              family = Gamma(link = "log"),
              method = "ML")
#time only
m_time <- gam(Estimator ~ s(age, k = 20),
              family = Gamma(link = "log"),
              data = after_Barremian,
              method = "ML")
#lithology only
m_lithology <- gam(Estimator ~ lithology,
                   family = Gamma(link = "log"),
                   data = after_Barremian,
                   method = "ML")
#lithology and time together
m_both_1 <- gam(Estimator ~ lithology + s(age, k=20),
              data = after_Barremian,
              family = Gamma(link = "log"),
              method = "ML")
#lithology and time together
m_both_2 <- gam(Estimator ~ lithology + s(age, by=lithology),
                data = after_Barremian,
                family = Gamma(link = "log"),
                method = "ML")

# Compare models

AIC(m0, m_time, m_lithology, m_both_1, m_both_2)
####################
anova(m_both_1, m_lithology, test = "F") #check if adding time changes

anova(m_both_1, m_time, test = "F") #check if adding lithology changes

summary(m0)
summary(m_time)
summary(m_lithology)
summary(m_both_1)
summary(m_both_2)
################################################################################
################################################################################
#do the lithification bias analysis on the arthropod alpha diversity in Neogene
################################################################################
#group into lithified, poorly lithified, and unlithified, other_lithology
arthropod_recent <- arthropod[which(arthropod$stg >= 90),]
#arthropod
lithified.a <- arthropod_recent[which(arthropod_recent$lithification1 == "lithified"),]
poorly_lithified.a <- arthropod_recent[which(arthropod_recent$lithification1 == "poorly lithified"),]
unlithified.a <- arthropod_recent[which(arthropod_recent$lithification1 == "unlithified"),]
other_lithification.a <- arthropod_recent[!arthropod_recent$lithification1 %in% c("lithified","unlithified","poorly lithified"),]

#now get the alpha diversity results
lithified.a_results <- alpha_diversity(lithified.a)
poorly_lithified.a_results <- alpha_diversity(poorly_lithified.a)
unlithified.a_results <- alpha_diversity(unlithified.a)
other_lithification.a_results <- alpha_diversity(other_lithification.a)

################################################################################
# Hill number (q=1)
lithified.a.q1 <- lithified.a_results$alpha_q1
poorly_lithified.a.q1 <- poorly_lithified.a_results$alpha_q1
unlithified.a.q1 <- unlithified.a_results$alpha_q1
other_lithi.a_q1 <- other_lithification.a_results$alpha_q1
################################################################################
#get boxplot for unlithified, lithified, poorly lithified and other for Paleogene - Neogene after peak
################################################################################
# Colors
################################################################################

viridis_colors <- viridis(100)

viridis_1 <- viridis_colors[10]   # Lithified
viridis_2 <- viridis_colors[50]   # Unlithified
viridis_3 <- viridis_colors[80]   # Poorly Lithified
viridis_4 <- viridis_colors[95]   # Other Lithification

box_cols <- c(
  viridis_1,
  viridis_2,
  viridis_3,
  viridis_4
)

################################################################################
# Combine data
################################################################################

alpha_q1_combined <- list(
  Lithified = lithified.a.q1$Estimator,
  Unlithified = unlithified.a.q1$Estimator,
  `Poorly lithified` = poorly_lithified.a.q1$Estimator,
  `Other lithification` = other_lithi.a_q1$Estimator
)

################################################################################
# Boxplot
################################################################################

x11(width = 8, height = 6)

boxplot(
  alpha_q1_combined,
  col = box_cols,
  ylab = "Alpha Diversity (Hill q = 1)",
  xlab = "Lithification",
  main = "Alpha Diversity of Arthropods by Lithification Neogene Onwards",
  cex.lab = 1.4,
  cex.axis = 1.2,
  cex.main = 1.4,
  border = "black",
  medcol = "black",
  lwd = 1.2,
  outline = F # outline = T graph in Supplementary
)
################################################################################
#since lithified and unilithied are the only two categories which have considerable data
#these distributions will be tested for statistical significance in their difference
wilcox.test(
  lithified.a.q1$Estimator,
  unlithified.a.q1$Estimator,
  alternative = "two.sided",
  paired = FALSE
)

# Lithified
median(lithified.a.q1$Estimator, na.rm = TRUE)
quantile(lithified.a.q1$Estimator, c(0.25, 0.75), na.rm = TRUE)

# Unlithified
median(unlithified.a.q1$Estimator, na.rm = TRUE)
quantile(unlithified.a.q1$Estimator, c(0.25, 0.75), na.rm = TRUE)
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
#check the effect of latitudinal diversity gradients

#check the paleo lat long entries entered as NA
#let us set a thresshold of stage number 93 till when the paleo lat-longs are valid
#we need to assign the 95th and 94th stage occurrences their recent lat

last_two_stages <- c("94", "95")

ninety_four_five <- marine[marine$stg %in% last_two_stages,]
marine <- marine[!marine$stg %in% last_two_stages,]

ninety_four_five$paleolat <- ninety_four_five$lat

#this might assign some incorrect latitudes but that won't affect our analysis because it is in smaller decimals

marine <- rbind(marine, ninety_four_five)
################################################################################
#repeat this process for tetrapods and arthropods
#terrestrial tetrapods
ninety_four_five <- tetrapod[tetrapod$stg %in% last_two_stages,]
tetrapod <- tetrapod[!tetrapod$stg %in% last_two_stages,]
ninety_four_five$paleolat <- ninety_four_five$lat
tetrapod <- rbind(tetrapod, ninety_four_five)

#terrestrial arthropod
ninety_four_five <- arthropod[arthropod$stg %in% last_two_stages,]
arthropod <- arthropod[!arthropod$stg %in% last_two_stages,]
ninety_four_five$paleolat <- ninety_four_five$lat
arthropod <- rbind(arthropod, ninety_four_five)

################################################################################
#now do the ldg analysis
#tropics considered as +- 20
tropical <- function(df){subset <-df[which(df$paleolat >= -30 & df$paleolat <= 30),]
             subset$paleolat  
             }
#marine

tropical.marine <- marine[marine$paleolat %in% tropical(marine),]
non_tropical.marine <- marine[!marine$paleolat %in% tropical(marine),]

#get the alpha diversities
################################################################################
#result of alpha calculation
#tropical marine

tropical.m_results <- alpha_diversity(tropical.marine)
#hill numbers
#for now only need q1
#amber_alpha_q0 <- amber_results$alpha_q0
tropical.m_alpha_q1 <- tropical.m_results$alpha_q1
#amber_alpha_q2 <- amber_results$alpha_q2

#-------------------------------------------------------------------------------
#alpha results for non amber
non_tropical.m_results <- alpha_diversity(non_tropical.marine)

#Hill numbers
#for now only need q1
#non_amber_alpha_q0 <- amber_results$alpha_q0
non_tropical.m_alpha_q1 <- non_tropical.m_results$alpha_q1
#non_amber_alpha_q2 <- amber_results$alpha_q2

################################################################################
#GAM fit
#plot
#separate fit for GAM

#get tropical data
tropical.m_plot <- GAM_fit(tropical.m_alpha_q1)
tropical.m_GAM <- tropical.m_plot$GAM
tropical.m_newdat <- tropical.m_plot$newdata
tropical.m_pred <- tropical.m_plot$prediction

####################################
#non tropical
non_tropical.m_plot <- GAM_fit(non_tropical.m_alpha_q1)
non_tropical.m_GAM <- non_tropical.m_plot$GAM
non_tropical.m_newdat <- non_tropical.m_plot$newdata
non_tropical.m_pred <- non_tropical.m_plot$prediction

###################################
#plot

# Open plotting window
x11(width = 10, height = 5.5)

# Set up 1 x 2 layout
par(
  mfrow = c(1, 2),
  mar = c(3.5, 4, 3, 1),  # bottom, left, top, right
  oma = c(4, 4, 3, 1)
)


############################################################
# COLOURS
############################################################

inferno <- inferno(100)

inferno_1 <- inferno[30]   # non tropical
inferno_2 <- inferno[70]   # tropical
inferno_3 <- inferno[10]   #non tropical
inferno_4 <- inferno[80]   #tropical

############################################################
# 1. Non Tropical
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(0, 20),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Non Tropical")
)
points(non_tropical.m_alpha_q1$age, non_tropical.m_alpha_q1$Estimator, col = adjustcolor(inferno_3, alpha.f = 0.1), lwd = 1, pch = 16)

# Confidence interval
polygon(
  c(
    non_tropical.m_newdat$age,
    rev(non_tropical.m_newdat$age)
  ),
  c(
    non_tropical.m_newdat$upper,
    rev(non_tropical.m_newdat$lower)
  ),
  col = adjustcolor(inferno_1, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  non_tropical.m_newdat$age,
  non_tropical.m_newdat$fit,
  col = inferno_1,
  lwd = 2
)


############################################################
# 2. Tropical
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(0, 20),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Tropical")
)
points(tropical.m_alpha_q1$age, tropical.m_alpha_q1$Estimator, col = adjustcolor(inferno_4, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    tropical.m_newdat$age,
    rev(tropical.m_newdat$age)
  ),
  c(
    tropical.m_newdat$upper,
    rev(tropical.m_newdat$lower)
  ),
  col = adjustcolor(inferno_2, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  tropical.m_newdat$age,
  tropical.m_newdat$fit,
  col = inferno_2,
  lwd = 2
)
############################################################
# LEGEND
############################################################

legend(
  "topright",
  legend = c(
    "Non Tropical",
    "Tropical"
  ),
  col = c(
    inferno_1,
    inferno_2
  ),
  lwd = 2,
  bty = "n",
  cex = 0.8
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
  "Alpha Diversity (Hill q = 1)",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Diversity trends for Tropical and non Tropical occurrences (Marine)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
#terrestrial tetrapods

tropical.tetrapod <- tetrapod[tetrapod$paleolat %in% tropical(tetrapod),]
non_tropical.tetrapod <- tetrapod[!tetrapod$paleolat %in% tropical(tetrapod),]

#get the alpha diversities
################################################################################
#result of alpha calculation
#tropical marine

tropical.t_results <- alpha_diversity(tropical.tetrapod)
#hill numbers
#for now only need q1
#amber_alpha_q0 <- amber_results$alpha_q0
tropical.t_alpha_q1 <- tropical.t_results$alpha_q1
#amber_alpha_q2 <- amber_results$alpha_q2

#-------------------------------------------------------------------------------
#alpha results for non amber
non_tropical.t_results <- alpha_diversity(non_tropical.tetrapod)

#Hill numbers
#for now only need q1
#non_amber_alpha_q0 <- amber_results$alpha_q0
non_tropical.t_alpha_q1 <- non_tropical.t_results$alpha_q1
#non_amber_alpha_q2 <- amber_results$alpha_q2

################################################################################
#GAM fit
#plot
#separate fit for GAM

#get amber data
tropical.t_plot <- GAM_fit(tropical.t_alpha_q1)
tropical.t_GAM <- tropical.t_plot$GAM
tropical.t_newdat <- tropical.t_plot$newdata
tropical.t_pred <- tropical.t_plot$prediction

####################################
#non amber
non_tropical.t_plot <- GAM_fit(non_tropical.t_alpha_q1)
non_tropical.t_GAM <- non_tropical.t_plot$GAM
non_tropical.t_newdat <- non_tropical.t_plot$newdata
non_tropical.t_pred <- non_tropical.t_plot$prediction

###################################
#plot

# Open plotting window
x11(width = 10, height = 5.5)

# Set up 1 x 2 layout
par(
  mfrow = c(1, 2),
  mar = c(3.5, 4, 3, 1),  # bottom, left, top, right
  oma = c(4, 4, 3, 1)
)

############################################################
# 1. non tropical
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(320, 0),
  ylim = c(0, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Non Tropical")
)
points(non_tropical.t_alpha_q1$age, non_tropical.t_alpha_q1$Estimator, col = adjustcolor(inferno_3, alpha.f = 0.1), lwd = 1, pch = 16)

# Confidence interval
polygon(
  c(
    non_tropical.t_newdat$age,
    rev(non_tropical.t_newdat$age)
  ),
  c(
    non_tropical.t_newdat$upper,
    rev(non_tropical.t_newdat$lower)
  ),
  col = adjustcolor(inferno_1, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  non_tropical.t_newdat$age,
  non_tropical.t_newdat$fit,
  col = inferno_1,
  lwd = 2
)


############################################################
# 2. tropical
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(320, 0),
  ylim = c(0, 15),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Tropical")
)
points(tropical.t_alpha_q1$age, tropical.t_alpha_q1$Estimator, col = adjustcolor(inferno_4, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    tropical.t_newdat$age,
    rev(tropical.t_newdat$age)
  ),
  c(
    tropical.t_newdat$upper,
    rev(tropical.t_newdat$lower)
  ),
  col = adjustcolor(inferno_2, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  tropical.t_newdat$age,
  tropical.t_newdat$fit,
  col = inferno_2,
  lwd = 2
)
############################################################
# LEGEND
############################################################

legend(
  "topright",
  legend = c(
    "Non Tropical",
    "Tropical"
  ),
  col = c(
    inferno_1,
    inferno_2
  ),
  lwd = 2,
  bty = "n",
  cex = 0.8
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
  "Alpha Diversity (Hill q --> 1)",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Diversity trends for Tropical and non Tropical occurrences (Terrestrial Tetrapods)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)

#####################################################################################################
#terrestrial arthropods

tropical.arthropod <- arthropod[arthropod$paleolat %in% tropical(arthropod),]
non_tropical.arthropod <- arthropod[!arthropod$paleolat %in% tropical(arthropod),]

#get the alpha diversities
################################################################################
#result of alpha calculation
#tropical marine

tropical.a_results <- alpha_diversity(tropical.arthropod)
#hill numbers
#for now only need q1
#amber_alpha_q0 <- amber_results$alpha_q0
tropical.a_alpha_q1 <- tropical.a_results$alpha_q1
#amber_alpha_q2 <- amber_results$alpha_q2

#-------------------------------------------------------------------------------
#alpha results for non amber
non_tropical.a_results <- alpha_diversity(non_tropical.arthropod)

#Hill numbers
#for now only need q1
#non_amber_alpha_q0 <- amber_results$alpha_q0
non_tropical.a_alpha_q1 <- non_tropical.a_results$alpha_q1
#non_amber_alpha_q2 <- amber_results$alpha_q2

################################################################################
#GAM fit
#plot
#separate fit for GAM

#get amber data
tropical.a_plot <- GAM_fit(tropical.a_alpha_q1)
tropical.a_GAM <- tropical.a_plot$GAM
tropical.a_newdat <- tropical.a_plot$newdata
tropical.a_pred <- tropical.a_plot$prediction

####################################
#non amber
non_tropical.a_plot <- GAM_fit(non_tropical.a_alpha_q1)
non_tropical.a_GAM <- non_tropical.a_plot$GAM
non_tropical.a_newdat <- non_tropical.a_plot$newdata
non_tropical.a_pred <- non_tropical.a_plot$prediction

###################################
#plot

# Open plotting window
x11(width = 10, height = 5.5)

# Set up 1 x 2 layout
par(
  mfrow = c(1, 2),
  mar = c(3.5, 4, 3, 1),  # bottom, left, top, right
  oma = c(4, 4, 3, 1)
)


############################################################
# 1. non tropical
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(400, 0),
  ylim = c(0, 150),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Non Tropical")
)
points(non_tropical.a_alpha_q1$age, non_tropical.a_alpha_q1$Estimator, col = adjustcolor(inferno_3, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    non_tropical.a_newdat$age,
    rev(non_tropical.a_newdat$age)
  ),
  c(
    non_tropical.a_newdat$upper,
    rev(non_tropical.a_newdat$lower)
  ),
  col = adjustcolor(inferno_1, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  non_tropical.a_newdat$age,
  non_tropical.a_newdat$fit,
  col = inferno_1,
  lwd = 2
)


############################################################
# 2. NON AMBER
############################################################

tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(400, 0),
  ylim = c(0, 150),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Tropical")
)
points(tropical.a_alpha_q1$age, tropical.a_alpha_q1$Estimator, col = adjustcolor(inferno_4, alpha.f = 0.1), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    tropical.a_newdat$age,
    rev(tropical.a_newdat$age)
  ),
  c(
    tropical.a_newdat$upper,
    rev(tropical.a_newdat$lower)
  ),
  col = adjustcolor(inferno_2, alpha.f = 0.2),
  border = NA
)

# GAM trend
lines(
  tropical.a_newdat$age,
  tropical.a_newdat$fit,
  col = inferno_2,
  lwd = 2
)
############################################################
# LEGEND
############################################################

legend(
  "topright",
  legend = c(
    "Non Tropical",
    "Tropical"
  ),
  col = c(
    inferno_1,
    inferno_2
  ),
  lwd = 2,
  bty = "n",
  cex = 0.8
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
  "Alpha Diversity (Hill q --> 1)",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Diversity trends for Tropical and non Tropical occurrences (Terrestrial Arthropods)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
###################only test for marine################################
#test whether the tropical non tropical affects the diversity trends
#only do for marine
################################################################################
#test if the three curves differ overall
#combine all three
#before that add a column in each for lithology
tropical.m_alpha_q1$position <- rep("tropical", nrow(tropical.m_alpha_q1))
non_tropical.m_alpha_q1$position <- rep("non_tropical", nrow(non_tropical.m_alpha_q1))
lat_marine <- rbind(tropical.m_alpha_q1, non_tropical.m_alpha_q1)

################################################################################
#test the GAM fits
#checking only for after Barremian makes sense because before there is only one lithology present
# Model 0 (Null)
m0 <- gam(Estimator ~ 1, 
          data = lat_marine,
          family = Gamma(link = "log"),
          method = "ML")
#time only
m_time <- gam(Estimator ~ s(age, k = 20),
              family = Gamma(link = "log"),
              data = lat_marine,
              method = "ML")
#lithology only
m_position <- gam(Estimator ~ position,
                   family = Gamma(link = "log"),
                   data = lat_marine,
                   method = "ML")
#lithology and time together
m_both_1 <- gam(Estimator ~ position + s(age, k=20),
                data = lat_marine,
                family = Gamma(link = "log"),
                method = "ML")
#lithology and time together
#m_both_2 <- gam(Estimator ~ position + s(age, by=position),
 #               data = lat_marine,
  #              family = Gamma(link = "log"),
   #             method = "ML")

# Compare models

AIC(m0, m_time, m_position, m_both_1)
####################
anova(m_both_1, m_position, test = "F") #check if adding time changes

anova(m_both_1, m_time, test = "F") #check if adding lithology changes

summary(m0)
summary(m_time)
summary(m_position)
summary(m_both_1)
#summary(m_both_2)
################################################################################
#also test the carbonate non carbonate impact (hypothesis is that carbonate rocks come from tropics
#non carbonate from sub tropics. And easier to sample )

#also perform lithified vs non lithified analysis for insects
