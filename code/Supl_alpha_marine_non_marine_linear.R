#result1
#alpha diversity in marine and terrestrial realm

remove(list = ls())
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")

#load all required libraries
library(mgcv)
library(divDyn)
library(viridis)

#code for sqs
source("code/sqs.R")

#load both marine and non marine data
marine <- read.csv("data/marine_abu.csv")
non_marine <- read.csv(("data/terr_abu.csv"))


#age assignments
data(stages)

#marine
marine$age <- (marine$max_ma + marine$min_ma)/2
marine <- subset(marine, age < 538)# remove any Ediacaran entries

#non marine
#marine age attributions
non_marine$age <- (non_marine$max_ma + non_marine$min_ma)/2
non_marine <- subset(non_marine, age < 538) #removes 5 occ with NA entries for stg
################################################################################
#calculating the alpha diversity
#at genus level and only richness
#function to get genus richness
Diversity <- function(x){
  length(unique(na.omit(x)))
}

#Richness counts for marine
age.m <- tapply(marine$age, marine$collection_no, mean)
n.m <- tapply(marine$abund.m, marine$collection_no, sum)
G.m <- tapply(marine$genus, marine$collection_no, Diversity)

#creating data frame with alpha diversities
d.col.m <- cbind(age.m, n.m, G.m)
d.col.m <- as.data.frame(d.col.m)
d.col.m$collection_no <- row.names(d.col.m)

#sqs at 70% coverage
genus_col_df.m <- aggregate(abund.m ~ collection_no +genus, marine, sum)
sq0.7.alpha.m <- tapply(genus_col_df.m$abund.m,
                        genus_col_df.m$collection_no,
                        function(x) sqs(x,0.7))
#creating data frame
sq0.7.alpha.m <- data.frame(
  collection_no = names(sq0.7.alpha.m),
  sqs = as.numeric(sq0.7.alpha.m)
)

d.col.m <- merge(d.col.m, sq0.7.alpha.m, by="collection_no")

#convert the diversity estimate on log scale
d.col.m$G.m <- sqrt(d.col.m$G.m) #actual richness counts
d.col.m$sqs <- sqrt(d.col.m$sqs)
################################################################################
#Richness counts for non_marine
age.nm <- tapply(non_marine$age, non_marine$collection_no, mean)
n.nm <- tapply(non_marine$abund.t, non_marine$collection_no, sum)
G.nm <- tapply(non_marine$genus, non_marine$collection_no, Diversity)

#creating data frame with alpha diversities
d.col.nm <- cbind(age.nm, n.nm, G.nm)
d.col.nm <- as.data.frame(d.col.nm)
d.col.nm$collection_no <- row.names(d.col.nm)

#sqs at 70% coverage
genus_col_df.nm <- aggregate(abund.t ~ collection_no +genus, non_marine, sum)
sq0.7.alpha.nm <- tapply(genus_col_df.nm$abund.t,
                        genus_col_df.nm$collection_no,
                        function(x) sqs(x,0.7))
#creating data frame
sq0.7.alpha.nm <- data.frame(
  collection_no = names(sq0.7.alpha.nm),
  sqs = as.numeric(sq0.7.alpha.nm)
)

d.col.nm <- merge(d.col.nm, sq0.7.alpha.nm, by="collection_no")

#converting to log scale
d.col.nm$G.nm <- sqrt(d.col.nm$G.nm)
d.col.nm$sqs <- sqrt(d.col.nm$sqs)
################################################################################
#plotting
# Grab the colors at your desired positions (1 to 100)
#marine
turbo_colors <- turbo(100)
turbo_1       <- turbo_colors[90] 
turbo_2        <- turbo_colors[5]

#non marine
viridis <- viridis(100)
viridis_1 <- viridis[90]
viridis_2 <- viridis[5]

################################################################################
#plot all together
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

#marine raw richness
tsplot(stages, shading="sys", boxes="sys", boxes.col = "systemCol", xlim=c(538,0),prop = 0.08,
       ylab="", plot.args = list(main = "Genus Richness Marine"), ylim=c(0,15))
points(d.col.m$age.m, d.col.m$G.m, col = adjustcolor(turbo_1, alpha.f = 0.2), pch = 16) # First two is color, last two transparency

#data("stages")
#tsplot(stages, boxes="sys", plot.args = list(axes=F))
#axis(1)
#tics <- seq()
#axis(2, at, label=(0,15,3),)
# add a regression
rH.cmar <- lm(G.m ~ age.m, data=d.col.m)
abline(rH.cmar, col=turbo_2, lwd=2)
summary(rH.cmar)
predict(rH.cmar, newdata = data.frame(age.m = 527.5))
predict(rH.cmar, newdata = data.frame(age.m = 0))
###############################################################################
#plot sqs
tsplot(stages, shading="sys", boxes="sys", boxes.col = "systemCol", xlim=c(538,0), prop = 0.08,
       ylab=" ", plot.args = list(main = "Genus Richness SQS Marine"), ylim=c(0,12))
points(d.col.m$age.m, d.col.m$sqs, col= adjustcolor(turbo_1 ,alpha.f = 0.2), pch=16)

# add a regression
rH.cmarsqs <- lm(sqs ~ age.m, data=d.col.m)
abline(rH.cmarsqs, col=turbo_2, lwd=2)
summary(rH.cmarsqs)
predict(rH.cmarsqs, newdata = data.frame(age.m = 527.5))
predict(rH.cmarsqs, newdata = data.frame(age.m = 0))
################################################################################
#non_marine raw richness
tsplot(stages, shading="sys", boxes="sys", boxes.col = "systemCol", xlim=c(538,0), prop = 0.08,
       ylab=" ", plot.args = list(main = "Genus Richness non-Marine"), ylim=c(0,15))
points(d.col.nm$age.nm, d.col.nm$G.nm, col= adjustcolor(viridis_1, alpha.f = 0.2), pch=16) # First two is color, last two transparency

# add a regression
rH.cnonmar <- lm(G.nm ~ age.nm, data=d.col.nm)
abline(rH.cnonmar, col=viridis_2, lwd=2)
summary(rH.cnonmar)

predict(rH.cnonmar, newdata = data.frame(age.nm = 527.5))#put value of maximum age present
predict(rH.cnonmar, newdata = data.frame(age.nm = 0))
################################################################################
#plot sqs non marine
tsplot(stages, shading="sys", boxes="sys", boxes.col = "systemCol", xlim=c(538,0), prop = 0.08,
       ylab=" ", plot.args = list(main = "Genus Richness SQS non-Marine"), ylim=c(0,12))
points(d.col.nm$age.nm, d.col.nm$sqs, col= adjustcolor(viridis_1, alpha.f = 0.2), pch=16)

# add a regression
rH.cnmsqs <- lm(sqs ~ age.nm, data=d.col.nm)
abline(rH.cnmsqs, col=viridis_2, lwd=2)
summary(rH.cnmsqs)
predict(rH.cnmsqs, newdata = data.frame(age.nm = 527.5))#put value of maximum age present
predict(rH.cnmsqs, newdata = data.frame(age.nm = 0))
################################################################################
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
  "Square Root of Alpha Diversity",
  side = 2,
  outer = TRUE,
  line = 2.2
)
############################################################
# COMMON TITLE
############################################################

mtext(
  "Square Root Transformed Diversity (Genus Richness) through the Phanerozoic",
  side = 3,
  outer = TRUE,
  line = 1,
  cex = 1.3,
  font = 2
)
#################################################################################
################################################################################
################################################################################
##separate plot for the GAM fit
tsplot(stages, shading="sys", boxes="sys", boxes.col = "systemCol", xlim=c(538,0),
       ylab=" ", plot.args = list(main = "Genus Richness Marine"), ylim=c(0,40))
points(d.col.m$age.m, d.col.m$G.m, col= magma_light_pink, pch=16) # First two is color, last two transparency
#add gam regression
#gam fit
fit.alpha.m <- gam(G.m ~ s(age.m),
                   data = d.col.m,
                   method = "REML")

newdat_malpha <- data.frame(age.m = seq(min(d.col.m$age.m), max(d.col.m$age.m), length.out = 300))
pred.a <- predict(fit.alpha.m, newdata = newdat_malpha, type = "response", se.fit = TRUE)

lines(newdat_malpha$age.m, pred.a$fit, col = magma_blue, lwd = 2)
summary(fit.alpha.m)

#95% confidence interval
newdat_malpha$upper <- pred.a$fit + 1.96 * pred.a$se.fit
newdat_malpha$lower <- pred.a$fit - 1.96 * pred.a$se.fit

#plot it
polygon(
  c(newdat_malpha$age.m, rev(newdat_malpha$age.m)),
  c(newdat_malpha$upper, rev(newdat_malpha$lower)),
  col = adjustcolor(magma_blue, alpha.f = 0.2),
  border = NA
)


################################################################################


################################################################################
#add gam regression
##another plot for the GAM fit
tsplot(stages, shading="sys", boxes="sys", boxes.col = "systemCol", xlim=c(538,0),
       ylab="Genus Richness (Alpha)", plot.args = list(main = "Genus Richness non Marine"), ylim=c(0,40))
points(d.col.nm$age.nm, d.col.nm$G.nm, col= magma_light_pink, pch=16)
#gam fit
fit.alpha.nonm <- gam(G.nm ~ s(age.nm),
                   data = d.col.nm,
                   method = "REML")

newdat_nmalpha <- data.frame(age.nm = seq(min(d.col.nm$age.nm), max(d.col.nm$age.nm), length.out = 300))
pred.anm <- predict(fit.alpha.nonm, newdata = newdat_nmalpha, type = "response", se.fit = TRUE)

lines(newdat_nmalpha$age.nm, pred.anm$fit, col = magma_blue, lwd = 2)
summary(fit.alpha.nonm)

#95% confidence interval
newdat_nmalpha$upper <- pred.anm$fit + 1.96 * pred.anm$se.fit
newdat_nmalpha$lower <- pred.anm$fit - 1.96 * pred.anm$se.fit

#plot it
polygon(
  c(newdat_nmalpha$age.nm, rev(newdat_nmalpha$age.nm)),
  c(newdat_nmalpha$upper, rev(newdat_nmalpha$lower)),
  col = adjustcolor(magma_blue, alpha.f = 0.2),
  border = NA
)

