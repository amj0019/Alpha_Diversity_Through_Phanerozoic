#code for functional diversity trends
#load packages and functions
#set the working directory
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
library(iNEXT) # iNext from Hsieh et al.
library(mgcv)
library(divDyn)
library(viridis)

#load the functions

#-------------------------------------------------------------------------------
#function for calculating the alpha diversity
#purposefully sorted by stage so it can later be used for binning
alpha_diversity <- function(df){
  ###########################################################
  # Calculate age for each assemblage
  ############################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  ############################################################
  # Keep only variables needed for diversity calculation
  ############################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, trait, abund))
  
  ############################################################
  # Split data by geological stage
  ############################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ############################################################
  # Convert each stage into a Genus x Collection matrix
  # ###########################################################
  
  alpha_data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ trait + collection_no, data = x))
    as.data.frame.matrix(tab)
  })
  
  ############################################################
  # Run iNEXT for each geological stage
  # ###########################################################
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
  ############################################################
  # Combine results from all stages
  ############################################################
  
  alpha_df <- do.call(rbind, lapply(names(alpha_inext_results), function(stg) {
    if (is.null(alpha_inext_results[[stg]])) return(NULL)
    x <- alpha_inext_results[[stg]]$AsyEst
    x$stg <- stg
    x
  }))
  # ###########################################################
  #  Split into q = 0, q = 1 and q = 2
  # ###########################################################
  
  alpha_q0 <- alpha_df[
    alpha_df$Diversity == "Species richness",
  ]
  
  alpha_q1 <- alpha_df[
    alpha_df$Diversity == "Shannon diversity",
  ]
  
  alpha_q2 <- alpha_df[
    alpha_df$Diversity == "Simpson diversity",
  ]
  
  # ###########################################################
  #  Add assemblage ages
  # ###########################################################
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
  
  # ###########################################################
  # 9. Return all three data frames
  ############################################################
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
  #  Calculate age for each assemblage
  # ###########################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  ############################################################
  # Keep only variables needed for diversity calculation
  # ###########################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, trait, abund))
  
  # ###########################################################
  #  Split data by geological stage
  # ###########################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ############################################################
  #  Convert each stage into a Genus x Collection matrix
  # ###########################################################
  
  data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ trait + collection_no, data = x))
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
  #  Combine results from all stages
  ############################################################
  
  sqs_df <- do.call(rbind, lapply(names(sqs_inext_results), function(stg) {
    if (is.null(sqs_inext_results[[stg]])) return(NULL)
    x <- sqs_inext_results[[stg]]
    x$stg <- stg
    x
  }))
  ############################################################
  #  Split into q = 0, q = 1 and q = 2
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
  #  Add assemblage ages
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
  #  Return all three data frames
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

marine <- read.csv("data/marine_abu.csv")
sort(unique(marine$stg))

################################################################################

#age attributions
marine$age <- (marine$max_ma + marine$min_ma)/2

#age
data("stages")
#abundnace data
marine$abund <- marine$abund.m
################################################################################
#now you can load the already saved functional trait file
################################################################################
################################################################################
#check the functional data
#check all columns with functional information
#motility
levels(factor(marine$motility))

#three categories:
mobile <- c("actively mobile","fast-moving","slow-moving")
partially_mobile <- c("facultatively mobile","facultatively mobile, attached",
                      "facultatively mobile, epibiont","passively mobile", "passively mobile, epibiont")
immobile <- c("attached","stationary","stationary, attached","stationary, attached, epibiont",
              "stationary, epibiont")
# no_info.mob <- c("")

#split marine into four categories
#mobile
marine$new.mob <- "NA" # or just leave empty
marine$new.mob[marine$motility %in% mobile] <- "mobile"
marine$new.mob[marine$motility %in% partially_mobile] <- "fac.mob" # facultatively mobile
marine$new.mob[marine$motility %in% immobile] <- "stationary"

#Check
table(marine$new.mob)

################################################################################

#life habit
levels(factor(marine$life_habit))

#after review it was decided to prepare two different columns. One for tiering one for social organisation
#the other information such as aquatic or amphibian or reproductive info (clonal or not) will be ignored

#tierring
#for simplicity, infaunal and semin infaunal will be treated as the same categories
#plankton and nekton are treated as pelagic (since there is another column on motility)
#netkobenthik are treated as epifaunal and not pelagic since even if they move
#volant decided as pelagic since these can 'fly' in water
#they dwell close to the surface
# three categories

epifaunal <- c("epifaunal","epifaunal, gregarious","epifaunal, solitary","intermediate-level epifaunal, colonial, clonal",
               "intermediate-level epifaunal, solitary, clonal", "low-level epifaunal, solitary", "nektobenthic",
               "upper-level epifaunal","epifaunal, colonial, clonal","epifaunal, polymorph","ground dwelling, solitary",
               "intermediate-level epifaunal","intermediate-level epifaunal, gregarious","low-level epifaunal",
               "low-level epifaunal, solitary, clonal","nektobenthic, solitary")
infaunal <- c("infaunal","semi-infaunal, solitary","boring","deep infaunal","semi-infaunal","shallow infaunal")
pelagic <- c("nektonic","nektonic, depth=surface","planktonic, solitary","nektonic, depth=deep", "planktonic", "volant")

#split marine into four categories
#mobile
marine$new.tier <- "NA" # or just leave empty
marine$new.tier[marine$life_habit %in% epifaunal] <- "epifaunal"
marine$new.tier[marine$life_habit %in% infaunal] <- "infaunal" 
marine$new.tier[marine$life_habit %in% pelagic] <- "pelagic"

#Check
table(marine$new.tier)

#social organisation
#these will be converted into three categories colonial, solitary, gregarious

#colonial <- c("colonial","colonial, clonal, depth=subthermocline","intermediate-level epifaunal, colonial, clonal",
             # "colonial, clonal","epifaunal, colonial, clonal")
#solitary <- c("aquatic, solitary","epifaunal, solitary","intermediate-level epifaunal, solitary, clonal",
              #"low-level epifaunal, solitary","planktonic, solitary","semi-infaunal, solitary","solitary",
              #"ground dwelling, solitary","low-level epifaunal, solitary, clonal","nektobenthic, solitary","solitary, clonal")
#gregarious <- c("epifaunal, gregarious","intermediate-level epifaunal, gregarious")

#split marine into four categories
#mobile
#marine$new.social.org <- "NA" # or just leave empty
#marine$new.social.org[marine$life_habit %in% colonial] <- "colonial"
#marine$new.social.org[marine$life_habit %in% solitary] <- "solitary" # facultatively mobile
#marine$new.social.org[marine$life_habit %in% gregarious] <- "gregarious"

#Check
#table(marine$new.social.org)
################################################################################
#diet
levels(factor(marine$diet))

#social organisation
#diet will again be converted into two separate columns one about diet and another of 
#feeding strategy
#diet
#diet will be categorized into photoautotroph, carnivore, omnivore, detritivore 
#ideally photoautotroph flora and alge should not be here. But the filter was not as accurate
#I decided to still consider it because these still may be marine algae. Unlike the frugivore and insectivores
#there are categories where detrivore and carnivore are present together. In such cases they will be 
#categorized to carnivore. Chemosymbiotic go into detritivores
#frugivores and insectivores will be ignored since these categories should not exist in this data
#coprophage categorised as detritivore

#diet
photoautotroph <- c("\"photoautotroph\"","suspension feeder, photosymbiotic")
carnivore <- c("carnivore, deposit feeder","carnivore, parasite","carnivore, suspension feeder",
               "detritivore, carnivore","durophage, piscivore","durophage","microcarnivore, carnivore",
               "photosymbiotic, microcarnivore","piscivore","carnivore","carnivore, detritivore",
               "carnivore, piscivore","durophage, carnivore","grazer, carnivore","microcarnivore","microcarnivore, photosymbiotic",
               "piscivore, carnivore","suspension feeder, carnivore")
omnivore <- c("browser, omnivore","detritivore, omnivore","grazer, omnivore","omnivore","omnivore, grazer")
detritivore <- c("chemosymbiotic, suspension feeder","coprophage, deposit feeder","deposit feeder, chemosymbiotic",
                 "suspension feeder, chemosymbiotic","suspension feeder, detritivore","chemosymbiotic",
                 "coprophage","deposit feeder, detritivore","detritivore","detritivore, grazer","detritivore, suspension feeder",
                 "grazer, detritivore")
herbivore <- c("herbivore")

#split marine into five categories
#mobile
marine$new.diet <- "NA" # or just leave empty
marine$new.diet[marine$diet %in% photoautotroph] <- "photoautotroph"
marine$new.diet[marine$diet %in% carnivore] <- "carnivore" 
marine$new.diet[marine$diet %in% omnivore] <- "omnivore"
marine$new.diet[marine$diet %in% detritivore] <- "detritivore"
marine$new.diet[marine$diet %in% herbivore] <- "herbivore"

#Check
table(marine$new.diet)

#diet strategy
#these will be divided into browser, grazer, deposit feeder, parasite, suspension feeder, durophage
#one category that has deposit feeder and suspension feeder both will be attributed value as NA

#browser <- c("browser, omnivore")
#grazer <- c("grazer","grazer, deposit feeder","grazer, omnivore","detritivore, grazer","grazer, carnivore",
#            "grazer, detritivore","omnivore, grazer")
#deposit_feeder <- c("carnivore, deposit feeder","coprophage, deposit feeder","deposit feeder, chemosymbiotic",
#                    "deposit feeder","deposit feeder, detritivore","deposit feeder, suspension feeder")
#suspension_feeder <- c("carnivore, suspension feeder","chemosymbiotic, suspension feeder","suspension feeder",
#                       "suspension feeder, chemosymbiotic","suspension feeder, detritivore","detritivore, suspension feeder",
#                       "photosymbiotic, suspension feeder","suspension feeder, carnivore","suspension feeder, deposit feeder",
#                       "suspension feeder, photosymbiotic")
#durophage <- c("durophage","durophage, piscivore","durophage, carnivore")
#parasite <- c("carnivore, parasite","parasite")

#split marine into 6 categories
#mobile
#marine$new.diet.strat <- "NA" # or just leave empty
#marine$new.diet.strat[marine$diet %in% browser] <- "browser"
#marine$new.diet.strat[marine$diet %in% grazer] <- "grazer" 
#marine$new.diet.strat[marine$diet %in% deposit_feeder] <- "deposit.feed" #deposit feeder
#marine$new.diet.strat[marine$diet %in% suspension_feeder] <- "suspension.feed" #suspension feeder
#marine$new.diet.strat[marine$diet %in% durophage] <- "durophage"
#marine$new.diet.strat[marine$diet %in% parasite] <- "parasite"

#Check
#table(marine$new.diet.strat)

################################################################################
#now these newly made columns will be combined together as one functional taxa
#note NA will be treated as a separate functional trait value. Which it is not. But this method 
#will treat removal of NA as well by treating the new functional taxa with one absent value as a new 
#functional entity
marine$trait <- paste(marine$new.mob, marine$new.tier, #marine$new.social.org,
                      marine$new.diet #, marine$new.diet.strat#, sep = ","
                      )

################################################################################
#now lets get the results
#note the current results would be for trait values per species per collection
#the rest of the analysis is at genus level
#therefore think about how to aggregate these over genus- and if it is even neccessary
functional.m_alpha <- alpha_diversity(marine)

# Hill q= 0
functional.m_alpha_q0 <- functional.m_alpha$alpha_q0
# Hill q=1
functional.m_alpha_q1 <- functional.m_alpha$alpha_q1
# Hill q=2
functional.m_alpha_q2 <- functional.m_alpha$alpha_q2

#get subsampled data for q=0

subsampled.fm <- sqs_diversity(marine)

# q=0
subsampled.fm_q0 <- subsampled.fm$sqs_q0

################################################################################
#GAM results
#GAM fit
#get q0 data
alphaq0.fm_plot <- GAM_fit(functional.m_alpha_q0)
alphaq0.fm_GAM <- alphaq0.fm_plot$GAM
alphaq0.fm_newdat <- alphaq0.fm_plot$newdata
alphaq0.fm_pred <- alphaq0.fm_plot$prediction

#get q1 data
alphaq1.fm_plot <- GAM_fit(functional.m_alpha_q1)
alphaq1.fm_GAM <- alphaq1.fm_plot$GAM
alphaq1.fm_newdat <- alphaq1.fm_plot$newdata
alphaq1.fm_pred <- alphaq1.fm_plot$prediction

summary(alphaq1.fm_GAM)
rH_functional <- lm(Estimator ~ age, data = functional.m_alpha_q1)
summary(rH_functional)

#get q2 data
alphaq2.fm_plot <- GAM_fit(functional.m_alpha_q2)
alphaq2.fm_GAM <- alphaq2.fm_plot$GAM
alphaq2.fm_newdat <- alphaq2.fm_plot$newdata
alphaq2.fm_pred <- alphaq2.fm_plot$prediction

#get q0 data for subsampling
sub.fm_plot <- GAM_fit(subsampled.fm_q0)
sub.fm_GAM <- sub.fm_plot$GAM
sub.fm_newdat <- sub.fm_plot$newdata
sub.fm_pred <- sub.fm_plot$prediction
summary(sub.fm_GAM)
rH_subfunctional <- lm(qD~age, data=subsampled.fm_q0)
summary(rH_subfunctional)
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
mako_colors <- mako(100)
mako_1       <- mako_colors[50] 
mako_2        <- mako_colors[5]
################################################################################
#Q0 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #390 for arthropod
  ylim = c(1, 8),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 0)")
)
#points
points(functional.m_alpha_q0$age, functional.m_alpha_q1$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq0.fm_newdat$age,
    rev(alphaq0.fm_newdat$age)
  ),
  c(
    alphaq0.fm_newdat$upper,
    rev(alphaq0.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq0.fm_newdat$age,
  alphaq0.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q0 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(1, 2.5), #80 for arthropods
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Subsampled diversity (q = 0)")
)
#points
points(subsampled.fm_q0$age, subsampled.fm_q0$qD, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    sub.fm_newdat$age,
    rev(sub.fm_newdat$age)
  ),
  c(
    sub.fm_newdat$upper,
    rev(sub.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  sub.fm_newdat$age,
  sub.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #390 for arthropod
  ylim = c(1, 4),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(functional.m_alpha_q1$age, functional.m_alpha_q1$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1.fm_newdat$age,
    rev(alphaq1.fm_newdat$age)
  ),
  c(
    alphaq1.fm_newdat$upper,
    rev(alphaq1.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq1.fm_newdat$age,
  alphaq1.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q2 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #390 for arthropod
  ylim = c(1, 3),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 2)")
)
#points
points(functional.m_alpha_q2$age, functional.m_alpha_q2$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq2.fm_newdat$age,
    rev(alphaq2.fm_newdat$age)
  ),
  c(
    alphaq2.fm_newdat$upper,
    rev(alphaq2.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq2.fm_newdat$age,
  alphaq2.fm_newdat$fit,
  col = mako_2,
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
  "Alpha Diversity (Hill (q = 0,1,2))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Functional Traits (Marine)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
################################################################################

#save the functional trait file
write.csv(marine, "data/marine_functional_trait_sp_abu.csv", row.names = F)
################################################################################

#use this newly saved file to compile a genus level aggregation of traits
#after a lot of deliberation it was decided to follow the following algorithm for this
#the combined trait taxa in the species-level analysis will be treated as one functional unit in the genus level analysis
#this will allow us to give the combinition (A-B-C), (A-Y-C) unique values instead of treating them as combined taxa (A-B-Y-C)
#Then per genus a functional trait will be chosen in the cases of multiple unique functional trait assignments
#for one genus within one collection the functional trait data will be aggregated according to the above method
#this will be then treated as genus level new functional taxa and then it will be used to calculate the genus level functional diversity

marine_by_collection <- split(marine, marine$collection_no)

unique_trait <- lapply(marine_by_collection, function(x){
  trait_genus <- tapply(x$trait, x$genus, function(x){sort(paste(unique(x)))})
  trait_genus <- data.frame(
    genus = names(trait_genus),
    genus_trait = trait_genus
  )
})


unique_trait <- do.call(rbind, lapply(seq_along(unique_trait), function(i) {
  x <- unique_trait[[i]]
  x$collection_no <- names(unique_trait)[i]
  x
}))

str(unique_trait)
anyDuplicated(unique_trait[c("collection_no", "genus")])

marine$row_order <- seq_len(nrow(marine))

marine <- merge(
  marine,
  unique_trait,
  by = c("collection_no", "genus"),
  all.x = TRUE,
  sort = FALSE
)

marine <- marine[order(marine$row_order), ]
marine$row_order <- NULL

unique(marine$genus_trait)

marine[which(marine$trait != marine$genus_trait),]
str(marine$genus_trait)

marine$genus_trait <- as.character(marine$genus_trait)
marine$genus_trait[which(marine$genus_trait == "c(\"stationary epifaunal NA\", \"stationary NA NA\")")] <- "stationary epifaunal NA"
################################################################################
#now run the diversity analysis again
#new functions
#load the functions

#-------------------------------------------------------------------------------
#function for calculating the alpha diversity
#purposefully sorted by stage so it can later be used for binning
alpha_diversity <- function(df){
  
  ############################################################
  # Calculate age for each assemblage
  ############################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  # ###########################################################
  #  Keep only variables needed for diversity calculation
  ############################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, genus_trait, abund))
  
  # ###########################################################
  #  Split data by geological stage
  ############################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ############################################################
  # Convert each stage into a Genus x Collection matrix
  # ###########################################################
  
  alpha_data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus_trait, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ genus_trait + collection_no, data = x))
    as.data.frame.matrix(tab)
  })
  
  ############################################################
  #  Run iNEXT for each geological stage
  ############################################################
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
  ############################################################
  #  Combine results from all stages
  ############################################################
  
  alpha_df <- do.call(rbind, lapply(names(alpha_inext_results), function(stg) {
    if (is.null(alpha_inext_results[[stg]])) return(NULL)
    x <- alpha_inext_results[[stg]]$AsyEst
    x$stg <- stg
    x
  }))
  ############################################################
  #  Split into q = 0, q = 1 and q = 2
  ############################################################
  
  alpha_q0 <- alpha_df[
    alpha_df$Diversity == "Species richness",
  ]
  
  alpha_q1 <- alpha_df[
    alpha_df$Diversity == "Shannon diversity",
  ]
  
  alpha_q2 <- alpha_df[
    alpha_df$Diversity == "Simpson diversity",
  ]
  
  ############################################################
  #  Add assemblage ages
  ############################################################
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
  
  ############################################################
  #  Return all three data frames
  ############################################################
  return(list(
    alpha_q0 = alpha_q0,
    alpha_q1 = alpha_q1,
    alpha_q2 = alpha_q2
  ))
}
################################################################################
#sampling standardisation
sqs_diversity <- function(df){
  
  # ###########################################################
  # Calculate age for each assemblage
  ############################################################
  #age data for all diversity diversity 
  age <- tapply(df$age, df$collection_no, mean)
  age <- data.frame(
    Assemblage = names(age),
    age = as.numeric(age)
  )
  ############################################################
  # Keep only variables needed for diversity calculation
  # ###########################################################
  
  df_subset <- subset(df, select= c(collection_no, stg, genus_trait, abund))
  
  ############################################################
  #  Split data by geological stage
  ############################################################
  
  df_by_stg <- split(df_subset, df_subset$stg)
  
  ############################################################
  # Convert each stage into a Genus x Collection matrix
  ############################################################
  
  data_by_stg <- lapply(df_by_stg, function(x) {
    # xtabs creates a contingency matrix: rows = genus_trait, columns = collection_no
    tab <- as.matrix(xtabs(abund ~ genus_trait + collection_no, data = x))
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
  #  Add assemblage ages
  # ###########################################################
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
  
  # ###########################################################
  #  Return all three data frames
  # ###########################################################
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
###############################################################################################
################################################################################
#now lets get the results
#note the current results would be for trait values per species per collection
#the rest of the analysis is at genus level
#therefore think about how to aggregate these over genus- and if it is even neccessary
functional_genus.m_alpha <- alpha_diversity(marine)

# Hill q= 0
functional_genus.m_alpha_q0 <- functional_genus.m_alpha$alpha_q0
# Hill q=1
functional_genus.m_alpha_q1 <- functional_genus.m_alpha$alpha_q1
# Hill q=2
functional_genus.m_alpha_q2 <- functional_genus.m_alpha$alpha_q2

#get subsampled data for q=0

subsampled_genus.fm <- sqs_diversity(marine)

# q=0
subsampled_genus.fm_q0 <- subsampled_genus.fm$sqs_q0

################################################################################
#GAM results
#GAM fit
#get q0 data
alphaq0_genus.fm_plot <- GAM_fit(functional_genus.m_alpha_q0)
alphaq0_genus.fm_GAM <- alphaq0_genus.fm_plot$GAM
alphaq0_genus.fm_newdat <- alphaq0_genus.fm_plot$newdata
alphaq0_genus.fm_pred <- alphaq0_genus.fm_plot$prediction

summary(alphaq0_genus.fm_GAM)
rH_functional_genus <- lm(Estimator ~ age, data = functional_genus.m_alpha_q0)
summary(rH_functional_genus)

#get q1 data
alphaq1_genus.fm_plot <- GAM_fit(functional_genus.m_alpha_q1)
alphaq1_genus.fm_GAM <- alphaq1_genus.fm_plot$GAM
alphaq1_genus.fm_newdat <- alphaq1_genus.fm_plot$newdata
alphaq1_genus.fm_pred <- alphaq1_genus.fm_plot$prediction

summary(alphaq1_genus.fm_GAM)
rH_functional_genus <- lm(Estimator ~ age, data = functional_genus.m_alpha_q1)
summary(rH_functional_genus)

#get q2 data
alphaq2_genus.fm_plot <- GAM_fit(functional_genus.m_alpha_q2)
alphaq2_genus.fm_GAM <- alphaq2_genus.fm_plot$GAM
alphaq2_genus.fm_newdat <- alphaq2_genus.fm_plot$newdata
alphaq2_genus.fm_pred <- alphaq2_genus.fm_plot$prediction

summary(alphaq2_genus.fm_GAM)
rH_functional_genus <- lm(Estimator ~ age, data = functional_genus.m_alpha_q2)
summary(rH_functional_genus)

#get q0 data for subsampling
sub_genus.fm_plot <- GAM_fit(subsampled_genus.fm_q0)
sub_genus.fm_GAM <- sub_genus.fm_plot$GAM
sub_genus.fm_newdat <- sub_genus.fm_plot$newdata
sub_genus.fm_pred <- sub_genus.fm_plot$prediction
summary(sub_genus.fm_GAM)
rH_subfunctional_genus <- lm(qD~age, data=subsampled_genus.fm_q0)
summary(rH_subfunctional_genus)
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
mako_colors <- mako(100)
mako_1       <- mako_colors[50] 
mako_2        <- mako_colors[5]
################################################################################
#Q0 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #390 for arthropod
  ylim = c(1, 8),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 0)")
)
#points
points(functional_genus.m_alpha_q0$age, functional_genus.m_alpha_q0$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq0_genus.fm_newdat$age,
    rev(alphaq0_genus.fm_newdat$age)
  ),
  c(
    alphaq0_genus.fm_newdat$upper,
    rev(alphaq0_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq0_genus.fm_newdat$age,
  alphaq0_genus.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q0 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(1, 2.5), #80 for arthropods
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Subsampled diversity (q = 0)")
)
#points
points(subsampled_genus.fm_q0$age, subsampled_genus.fm_q0$qD, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    sub_genus.fm_newdat$age,
    rev(sub_genus.fm_newdat$age)
  ),
  c(
    sub_genus.fm_newdat$upper,
    rev(sub_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  sub_genus.fm_newdat$age,
  sub_genus.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #390 for arthropod
  ylim = c(1, 4),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(functional_genus.m_alpha_q1$age, functional_genus.m_alpha_q1$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1_genus.fm_newdat$age,
    rev(alphaq1_genus.fm_newdat$age)
  ),
  c(
    alphaq1_genus.fm_newdat$upper,
    rev(alphaq1_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq1_genus.fm_newdat$age,
  alphaq1_genus.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q2 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), #390 for arthropod
  ylim = c(1, 3),#80 for arthropod
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 2)")
)
#points
points(functional_genus.m_alpha_q2$age, functional_genus.m_alpha_q2$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq2_genus.fm_newdat$age,
    rev(alphaq2_genus.fm_newdat$age)
  ),
  c(
    alphaq2_genus.fm_newdat$upper,
    rev(alphaq2_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq2_genus.fm_newdat$age,
  alphaq2_genus.fm_newdat$fit,
  col = mako_2,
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
  "Alpha Diversity (Hill (q = 0,1,2))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Functional Traits (Genus Level:Marine)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################
################################################################################

#save the functional trait file
write.csv(marine, "data/marine_functional_trait_genus_abu.csv", row.names = F)

###############################################################################################
###############################################################################################
#additional sensitivity test
#re-run the analysis after removing NA values
levels(factor(marine$genus_trait))
trait_na <- c("fac.mob epifaunal NA","fac.mob pelagic NA","mobile NA carnivore",
              "mobile NA herbivore","mobile NA omnivore","NA NA photoautotroph",
              "stationary epifaunal NA","stationary NA NA","fac.mob infaunal NA",
              "mobile epifaunal NA","mobile infaunal NA", "mobile NA detritivore",
              "mobile NA NA","mobile pelagic NA","NA NA NA","stationary infaunal NA",
              "stationary NA carnivore","stationary pelagic NA")
marine_no_na <- marine[!marine$genus_trait %in% trait_na,]
################################################################################
#now lets get the results
#note the current results would be for trait values per species per collection
#the rest of the analysis is at genus level
#therefore think about how to aggregate these over genus- and if it is even neccessary
functional_genus.m_alpha <- alpha_diversity(marine_no_na)

# Hill q= 0
functional_genus.m_alpha_q0 <- functional_genus.m_alpha$alpha_q0
# Hill q=1
functional_genus.m_alpha_q1 <- functional_genus.m_alpha$alpha_q1
# Hill q=2
functional_genus.m_alpha_q2 <- functional_genus.m_alpha$alpha_q2

#get subsampled data for q=0

subsampled_genus.fm <- sqs_diversity(marine_no_na)

# q=0
subsampled_genus.fm_q0 <- subsampled_genus.fm$sqs_q0

################################################################################
#GAM results
#GAM fit
#get q0 data
alphaq0_genus.fm_plot <- GAM_fit(functional_genus.m_alpha_q0)
alphaq0_genus.fm_GAM <- alphaq0_genus.fm_plot$GAM
alphaq0_genus.fm_newdat <- alphaq0_genus.fm_plot$newdata
alphaq0_genus.fm_pred <- alphaq0_genus.fm_plot$prediction

summary(alphaq0_genus.fm_GAM)
rH_functional_genus <- lm(Estimator ~ age, data = functional_genus.m_alpha_q0)
summary(rH_functional_genus)

#get q1 data
alphaq1_genus.fm_plot <- GAM_fit(functional_genus.m_alpha_q1)
alphaq1_genus.fm_GAM <- alphaq1_genus.fm_plot$GAM
alphaq1_genus.fm_newdat <- alphaq1_genus.fm_plot$newdata
alphaq1_genus.fm_pred <- alphaq1_genus.fm_plot$prediction

summary(alphaq1_genus.fm_GAM)
rH_functional_genus <- lm(Estimator ~ age, data = functional_genus.m_alpha_q1)
summary(rH_functional_genus)

#under this framework, enough data is not present for a meaningful estimation of 
#GAM fit to q2
#get q2 data
#functional_genus.m_alpha_q2_clean <- na.omit(
 # functional_genus.m_alpha_q2
#)
##alphaq2_genus.fm_plot <- GAM_fit(functional_genus.m_alpha_q2)
##alphaq2_genus.fm_GAM <- alphaq2_genus.fm_plot$GAM
##alphaq2_genus.fm_newdat <- alphaq2_genus.fm_plot$newdata
##alphaq2_genus.fm_pred <- alphaq2_genus.fm_plot$prediction

##summary(alphaq2_genus.fm_GAM)
##rH_functional_genus <- lm(Estimator ~ age, data = functional_genus.m_alpha_q2)
##summary(rH_functional_genus)

#get q0 data for subsampling
sub_genus.fm_plot <- GAM_fit(subsampled_genus.fm_q0)
sub_genus.fm_GAM <- sub_genus.fm_plot$GAM
sub_genus.fm_newdat <- sub_genus.fm_plot$newdata
sub_genus.fm_pred <- sub_genus.fm_plot$prediction
summary(sub_genus.fm_GAM)
rH_subfunctional_genus <- lm(qD~age, data=subsampled_genus.fm_q0)
summary(rH_subfunctional_genus)
################################################################################
#plot
#for plotting
# Open plotting window
x11(width = 10, height = 8)

# Set up 2 x 2 layout
par(
  mfrow = c(3,1),
  mar = c(2.5, 3.5, 2.5, 1),
  oma = c(4, 4, 3, 1)
)
# Grab the colors at your desired positions (1 to 100)
mako_colors <- mako(100)
mako_1       <- mako_colors[50] 
mako_2        <- mako_colors[5]
################################################################################
#Q0 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), 
  ylim = c(1, 3.5),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 0)")
)
#points
points(functional_genus.m_alpha_q0$age, functional_genus.m_alpha_q0$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq0_genus.fm_newdat$age,
    rev(alphaq0_genus.fm_newdat$age)
  ),
  c(
    alphaq0_genus.fm_newdat$upper,
    rev(alphaq0_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq0_genus.fm_newdat$age,
  alphaq0_genus.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q0 subsampling
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0),
  ylim = c(1, 1.5), 
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Subsampled diversity (q = 0)")
)
#points
points(subsampled_genus.fm_q0$age, subsampled_genus.fm_q0$qD, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    sub_genus.fm_newdat$age,
    rev(sub_genus.fm_newdat$age)
  ),
  c(
    sub_genus.fm_newdat$upper,
    rev(sub_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  sub_genus.fm_newdat$age,
  sub_genus.fm_newdat$fit,
  col = mako_2,
  lwd = 2
)
#-------------------------------------------------------------------------------
#Q1 diversity
tsplot(
  stages,
  boxes = "sys",
  shading = "system",
  xlim = c(538, 0), 
  ylim = c(1, 2),
  boxes.col = "systemCol",
  ylab = "",
  xlab = "",
  prop = 0.08,
  plot.args = list(main = "Hill (q = 1)")
)
#points
points(functional_genus.m_alpha_q1$age, functional_genus.m_alpha_q1$Estimator, col = adjustcolor(mako_1, alpha.f = 0.3), lwd = 1, pch = 16)
# Confidence interval
polygon(
  c(
    alphaq1_genus.fm_newdat$age,
    rev(alphaq1_genus.fm_newdat$age)
  ),
  c(
    alphaq1_genus.fm_newdat$upper,
    rev(alphaq1_genus.fm_newdat$lower)
  ),
  col = adjustcolor(mako_2, alpha.f = 0.3),
  border = NA
)

# GAM trend
lines(
  alphaq1_genus.fm_newdat$age,
  alphaq1_genus.fm_newdat$fit,
  col = mako_2,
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
  "Alpha Diversity (Hill (q = 0,1))",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Alpha Diversity: Functional Traits After Removing NA Values (Genus Level:Marine)",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
################################################################################