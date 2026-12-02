#code for analysing diversity increase for all groups
#set the working directory
setwd("C:/Users/amjos/OneDrive/Desktop/Thesis")

#load in libraries
library(divDyn)
library(viridis)
data(stages)

#load in the data
marine_inc <- read.csv("data/marine_inc.csv")
tetrapod_inc <- read.csv("data/tetrapod_inc.csv")
plant_inc <- read.csv("data/plant_inc.csv")
arthropod_inc <- read.csv("data/arthropod_inc.csv")

#load in the subsampled data
marine_sub_inc <- read.csv("data/marine_subsampled_inc.csv")
tetrapod_sub_inc <- read.csv("data/tetrapod_subsampled_inc.csv")
arthropod_sub_inc <- read.csv("data/arthropod_subsampled_inc.csv")
plant_sub_inc <- read.csv("data/plant_subsampled_inc.csv")
################################################################################

#####################################################################################################
#plot the duration (t1 - t2) of specific increases and their magnitude (alpha2/alpha1)
#Silurian to the Carboniferous increase and then Permian - Triassic to the Recent increase for marine
#Lower Cretaceous to Paleogene increase for terrestrial tetrapods
#Devonian - Paleocene increase for arthropods
#Mid - Cretaceous to the Recent for plants
#currently only for the sampling standardised data, but can be used for the raw dataset as well
#find a better way of doing this
################################################################################
get_ratio_ci <- function(df, stg_peak, stg_trough, log_link = TRUE) {
  p <- df[df$stg == stg_peak, ]
  t <- df[df$stg == stg_trough, ]
  ratio <- p$fit / t$fit
  
  #For GAM fits with a log-link
  se_log_p <- (log(p$upper) - log(p$lower)) / (2 * 1.96)
  se_log_t <- (log(t$upper) - log(t$lower)) / (2 * 1.96)
  se_log_r <- sqrt(se_log_p^2 + se_log_t^2)
  exp(log(ratio) + c(-1.96, 1.96) * se_log_r)
  
}
##################### q0################################
#marine Silurian - Carboniferous increase
sys.m <- sapply(marine_sub_inc$age, function(x) {
  match <- which(
    x <= stages$bottom &
      x >= stages$top
  )
})
marine_sub_inc$stg <- sys.m

marine_peak1 <- (marine_sub_inc$fit[marine_sub_inc$stg == 36])/(marine_sub_inc$fit[marine_sub_inc$stg == 21])
ci_m1 <- get_ratio_ci(marine_sub_inc, 36, 21)
marine_peak1_upp <- ci_m1[2]
marine_peak1_low <- ci_m1[1]
marine_dur1 <- abs((marine_sub_inc$age[marine_sub_inc$stg == 36])-(marine_sub_inc$age[marine_sub_inc$stg == 21]))

#marine Permian - Recent increase
marine_peak2 <- (marine_sub_inc$fit[marine_sub_inc$stg == 95])/(marine_sub_inc$fit[marine_sub_inc$stg == 50])
ci_m2 <- get_ratio_ci(marine_sub_inc, 95, 50)
marine_peak2_upp <- ci_m2[2]
marine_peak2_low <- ci_m2[1]
marine_dur2 <- abs((marine_sub_inc$age[marine_sub_inc$stg == 95]) - (marine_sub_inc$age[marine_sub_inc$stg == 50]))

#tetrapod Lower Cretaceous to Paleogene increase

sys.t <- sapply(tetrapod_sub_inc$age, function(x) {
  match <- which(
    x <= stages$bottom &
      x >= stages$top
  )
})
tetrapod_sub_inc$stg <- sys.t

tet_peak1 <- (tetrapod_sub_inc$fit[tetrapod_sub_inc$stg == 85])/(tetrapod_sub_inc$fit[tetrapod_sub_inc$stg == 75])
ci_t <- get_ratio_ci(tetrapod_sub_inc, 85, 75)
tet_peak1_upp <- ci_t[2]
tet_peak1_low <- ci_t[1]
tet_dur1 <- abs((tetrapod_sub_inc$age[tetrapod_sub_inc$stg == 85])-(tetrapod_sub_inc$age[tetrapod_sub_inc$stg == 75]))

#arthropod Devonian to Paleocene increase

sys.a <- sapply(arthropod_sub_inc$age, function(x) {
  match <- which(
    x <= stages$bottom &
      x >= stages$top
  )
})
arthropod_sub_inc$stg <- sys.a

art_peak1 <- (arthropod_sub_inc$fit[arthropod_sub_inc$stg == 83])/(arthropod_sub_inc$fit[arthropod_sub_inc$stg == 33])
ci_a <- get_ratio_ci(arthropod_sub_inc, 83, 33)
art_peak1_upp <- ci_a[2]
art_peak1_low <- ci_a[1]
art_dur1 <- abs((arthropod_sub_inc$age[arthropod_sub_inc$stg == 83])-(arthropod_sub_inc$age[arthropod_sub_inc$stg == 33]))

#Plant Lower Cretaceous to Paleogene increase

sys.p <- sapply(plant_sub_inc$age, function(x) {
  match <- which(
    x <= stages$bottom &
      x >= stages$top
  )
})
plant_sub_inc$stg <- sys.p

plant_peak1 <- (plant_sub_inc$fit[plant_sub_inc$stg == 94])/(plant_sub_inc$fit[plant_sub_inc$stg == 71])
ci_p <- get_ratio_ci(plant_sub_inc, 94, 71)
plant_peak1_upp <- ci_p[2]
plant_peak1_low <- ci_p[1]
plant_dur1 <- abs((plant_sub_inc$age[plant_sub_inc$stg == 94])-(plant_sub_inc$age[plant_sub_inc$stg == 71]))

###############################################################################
compare <- data.frame(
  Peak = c(marine_peak1, marine_peak2, tet_peak1, art_peak1, plant_peak1),
  Upper = c(marine_peak1_upp, marine_peak2_upp, tet_peak1_upp, art_peak1_upp, plant_peak1_upp),
  Lower = c(marine_peak1_low, marine_peak2_low, tet_peak1_low, art_peak1_low, plant_peak1_low),
  Duration = c(marine_dur1, marine_dur2, tet_dur1, art_dur1, plant_dur1),
  Peak_name = c("Silurian - Carboniferous", "Permian - Recent", "Cretaceous - Palaeogene", "Devonian - Palaeogene", "Cretaceous - Recent"),
  Group = c("Marine", "Marine", "Tetrapod", "Arthropod", "Plant")
)
################################################################################
#also get the rate
compare$Peak_rate <- (compare$Peak/compare$Duration)
compare$Upper_rate <- (compare$Upper/compare$Duration)
compare$Lower_rate <- (compare$Lower/compare$Duration)
################################################################################
#export file
write.csv(compare, "data/all_group_peaks.csv", row.names = F)
################################################################################
#now convert the values to log scale
compare$Peak <- log(compare$Peak)
compare$Upper <- log(compare$Upper)
compare$Lower <- log(compare$Lower)
compare$Duration <- log(compare$Duration)
###############################################################################
#plot magnitude vs duration
x11()
turbo_colors <- turbo(100)
turbo_1       <- turbo_colors[90]
#terrestrial
viridis_colors <- viridis(100)
viridis_2       <- viridis_colors[90] #tetrapod
viridis_3       <- viridis_colors[50] #arthropod
viridis_4       <- viridis_colors[70] #plant
# Your existing colours
cols <- c(
  Marine = turbo_1,
  Tetrapod = viridis_2,
  Arthropod = viridis_3,
  Plant = viridis_4
)

# Assign colours
point_cols <- cols[compare$Group]

# Set plot limits
ylim <- range(c(compare$Lower, compare$Upper), na.rm = TRUE)

# Scatter plot
plot(
  compare$Duration,
  compare$Peak,
  col = point_cols,
  pch = 19,
  xlab = " Natural Log of Duration (Ma)",
  ylab = "Natural Log of Proportional Increase",
  main = "Proportional Increase vs Duration of Increases (Log Transformed)",
  ylim = ylim,
  xlim = c(3.5,6),
  cex = 1.3
)

# Vertical error bars (upper and lower bounds)
arrows(
  x0 = compare$Duration,
  y0 = compare$Lower,
  x1 = compare$Duration,
  y1 = compare$Upper,
  angle = 90,
  code = 3,
  length = 0.08,
  col = point_cols,
  lwd = 1.5
)

# Label all points
text(
  compare$Duration,
  compare$Peak,
  labels = compare$Peak_name,
  pos = c(1,3,4,2,4),
  cex = 0.9,
  col = point_cols,
  offset = 0.5
)

# Legend
legend(
  "topleft",
  legend = names(cols),
  col = cols,
  pch = 19,
  bty = "n",
  cex = 1
)
################################################################################
#plot for rates
# Scatter plot
x11()
plot(
  seq_len(nrow(compare)),
  compare$Peak_rate,
  col = point_cols,
  pch = 19,
  xaxt = "n",
  xlab = "Peak",
  ylab = "Rate of increase",
  main = "Rate of Increase across Taxonomic Groups",
  ylim = range(c(compare$Lower_rate,
                 compare$Lower_rate), na.rm = TRUE),
  cex = 1.3
)

# X-axis labels
axis(
  1,
  at = seq_len(nrow(compare)),
  labels = compare$Peak_name
)

# Upper and lower error bars
arrows(
  x0 = seq_len(nrow(compare)),
  y0 = compare$Lower_rate,
  x1 = seq_len(nrow(compare)),
  y1 = compare$Upper_rate,
  angle = 90,
  code = 3,
  length = 0.08,
  col = point_cols,
  lwd = 1.5
)

# Legend
legend(
  "topright",
  legend = names(cols),
  col = cols,
  pch = 19,
  bty = "n"
)
###############################################################################
###############################################################################
###############################################################################
#all marine increases (Peaks and locations)
all_marine <- read.csv("data/marine_increases_analysis.csv")

sys.m <- sapply(all_marine$age, function(x) {
  match <- which(
    x <= stages$bottom &
      x >= stages$top
  )
})
all_marine$stg <- sys.m
################################################################################
get_ratio_ci <- function(df, stg_peak, stg_trough, log_link = TRUE) {
  p <- df[df$stg == stg_peak, ]
  t <- df[df$stg == stg_trough, ]
  ratio <- p$fit / t$fit
  
  #For GAM fits with a log-link
  se_log_p <- (log(p$upper) - log(p$lower)) / (2 * 1.96)
  se_log_t <- (log(t$upper) - log(t$lower)) / (2 * 1.96)
  se_log_r <- sqrt(se_log_p^2 + se_log_t^2)
  exp(log(ratio) + c(-1.96, 1.96) * se_log_r)
  
}
##################### q0################################
marineq0 <- all_marine[which(all_marine$Hill == "Q0"),]
marine_peak1q0 <- (marineq0$fit[marineq0$stg == 37]) / (marineq0$fit[marineq0$stg == 19])
ci_1q0 <- get_ratio_ci(marineq0, 37, 19)
marine_peak1q0_low <- ci_1q0[1]
marine_peak1q0_upp <- ci_1q0[2]
marine_dur1q0 <- abs((marineq0$age[marineq0$stg == 37]) - (marineq0$age[marineq0$stg == 19]))

marine_peak2q0 <- (marineq0$fit[marineq0$stg == 95]) / (marineq0$fit[marineq0$stg == 51])
ci_2q0 <- get_ratio_ci(marineq0, 95, 51)
marine_peak2q0_low <- ci_2q0[1]
marine_peak2q0_upp <- ci_2q0[2]
marine_dur2q0 <- abs((marineq0$age[marineq0$stg == 95]) - (marineq0$age[marineq0$stg == 51]))

###############################q0 sub#####################
marine_subq0 <- all_marine[which(all_marine$Hill == "subQ0"),]
marine_peak1subq0 <- (marine_subq0$fit[marine_subq0$stg == 36])/(marine_subq0$fit[marine_subq0$stg == 21])
ci_1subq0 <- get_ratio_ci(marine_subq0, 36, 21)
marine_peak1subq0_upp <- ci_1subq0[2]
marine_peak1subq0_low <- ci_1subq0[1]
marine_dur1_subq0 <- abs((marine_subq0$age[marine_subq0$stg == 36])-(marine_subq0$age[marine_subq0$stg == 21]))

#marine Permian - Recent increase
marine_peak2subq0 <- (marine_subq0$fit[marine_subq0$stg == 95])/(marine_subq0$fit[marine_subq0$stg == 48])
ci_2subq0 <- get_ratio_ci(marine_subq0, 95, 48)
marine_peak2subq0_upp <- ci_2subq0[2]
marine_peak2subq0_low <- ci_2subq0[1]
marine_dur2subq0 <- abs((marine_subq0$age[marine_subq0$stg == 95]) - (marine_subq0$age[marine_subq0$stg == 48]))

#################################q1#######################
marineq1 <- all_marine[which(all_marine$Hill == "Q1"),]
marine_peak1q1 <- (marineq1$fit[marineq1$stg == 36])/(marineq1$fit[marineq1$stg == 21])
ci_1q1 <- get_ratio_ci(marineq1, 36, 21)
marine_peak1q1_upp <- ci_1q1[2]
marine_peak1q1_low <- ci_1q1[1]
marine_dur1q1 <- abs((marineq1$age[marineq1$stg == 36])-(marineq1$age[marineq1$stg == 21]))

#marine Permian - Recent increase
marine_peak2q1 <- (marineq1$fit[marineq1$stg == 95])/(marineq1$fit[marineq1$stg == 50])
ci_2q1 <- get_ratio_ci(marineq1, 95, 50)
marine_peak2q1_upp <- ci_2q1[2]
marine_peak2q1_low <- ci_2q1[1]
marine_dur2q1 <- abs((marineq1$age[marineq1$stg == 95]) - (marineq1$age[marineq1$stg == 50]))

#################################q2
marineq2 <- all_marine[which(all_marine$Hill == "Q2"),]
marine_peak1q2 <- (marineq2$fit[marineq2$stg == 36])/(marineq2$fit[marineq2$stg == 21])
ci_1q2 <- get_ratio_ci(marineq2, 36, 21)
marine_peak1q2_upp <- ci_1q2[2]
marine_peak1q2_low <- ci_1q2[1]
marine_dur1q2 <- abs((marineq2$age[marineq2$stg == 36])-(marineq2$age[marineq2$stg == 21]))

#marine Permian - Recent increase
marine_peak2q2 <- (marineq2$fit[marineq2$stg == 95])/(marineq2$fit[marineq2$stg == 53])
ci_2q2 <- get_ratio_ci(marineq2, 95, 53)
marine_peak2q2_upp <- ci_2q2[2]
marine_peak2q2_low <- ci_2q2[1]
marine_dur2q2 <- abs((marineq2$age[marineq2$stg == 95]) - (marineq2$age[marineq2$stg == 53]))

#######################combine all together##################
###############################################################################
compare_marine <- data.frame(
  Peak = c(marine_peak1q0, marine_peak2q0, marine_peak1subq0, marine_peak2subq0,
           marine_peak1q1, marine_peak2q1, marine_peak1q2, marine_peak2q2),
  Upper = c(marine_peak1q0_upp, marine_peak2q0_upp, marine_peak1subq0_upp, marine_peak2subq0_upp,
            marine_peak1q1_upp, marine_peak2q1_upp, marine_peak1q2_upp, marine_peak2q2_upp),
  Lower = c(marine_peak1q0_low, marine_peak2q0_low, marine_peak1subq0_low, marine_peak2subq0_low,
            marine_peak1q1_low, marine_peak2q1_low, marine_peak1q2_low, marine_peak2q2_low),
  Duration = c(marine_dur1q0, marine_dur2q0, marine_dur1_subq0, marine_dur2subq0, marine_dur1q1,
               marine_dur2q1, marine_dur1q2, marine_dur2q2),
  Peak_name = c("Q0 peak1", "Q0 peak2", "Q0 (sub) peak1", "Q0 (sub) peak2", "Q1 peak1", "Q1 peak2",
                "Q2 peak1", "Q2 peak2"),
  Group = c("Q0", "Q0", "subsampled_Q0", "subsampled_Q0", "Q1", "Q1", "Q2", "Q2")
)
write.csv(compare_marine, "data/marine_allQ_increase_peaks.csv", row.names = F)
################################################################################
#also get the rate
#compare$Peak_rate <- (compare$Peak/compare$Duration)
#compare$Upper_rate <- (compare$Upper/compare$Duration)
#compare$Lower_rate <- (compare$Lower/compare$Duration)
#now convert the values to log scale
#compare$Peak <- log(compare$Peak)
#compare$Upper <- log(compare$Upper)
#compare$Lower <- log(compare$Lower)
#compare$Duration <- log(compare$Duration)
###############################################################################
#plot magnitude vs duration
x11()
turbo_colors <- turbo(100)
turbo_1  <- turbo_colors[100]
turbo_2  <- turbo_colors[85]
turbo_3  <- turbo_colors[70]
turbo_4  <- turbo_colors[55]

# Your existing colours
cols <- c(
  Q0 = turbo_1,
  subsampled_Q0 = turbo_2,
  Q1 = turbo_3,
  Q2 = turbo_4
)

# Assign colours
point_cols <- cols[compare_marine$Group]

# X-axis positions
x <- seq_len(nrow(compare_marine))

# Y-axis limits
ylim <- range(
  c(compare_marine$Lower, compare_marine$Upper),
  na.rm = TRUE
)

# Increase bottom margin for angled labels
par(mar = c(8, 5, 4, 2))

# Empty plot
plot(
  x,
  compare_marine$Peak,
  type = "n",
  xaxt = "n",
  xlab = "",
  ylab = "Proportional increase",
  main = "Comparison of Proportional Increases in Alpha Diversity for Marine Realm",
  ylim = ylim,
  xlim = c(0.5, length(x) + 0.5),
  cex.lab = 1.5,
  cex.main = 1.5
)

# Horizontal gridlines
abline(h = pretty(ylim), col = "grey90")

# Error bars
arrows(
  x0 = x,
  y0 = compare_marine$Lower,
  x1 = x,
  y1 = compare_marine$Upper,
  angle = 90,
  code = 3,
  length = 0.08,
  col = point_cols,
  lwd = 1.5
)

# Peak 1
lines(
  x[c(1, 3, 5, 7)],
  compare_marine$Peak[c(1, 3, 5, 7)],
  col = "grey60",
  lty = 3,
  lwd = 1.2
)

# Peak 2
lines(
  x[c(2, 4, 6, 8)],
  compare_marine$Peak[c(2, 4, 6, 8)],
  col = "grey60",
  lty = 3,
  lwd = 1.2
)

# Points
points(
  x,
  compare_marine$Peak,
  pch = 21,
  bg = point_cols,
  col = "black",
  cex = 1.4
)

# X-axis labels
axis(
  1,
  at = x,
  labels = FALSE
)

text(
  x = x,
  y = par("usr")[3] - 0.04 * diff(ylim),
  labels = compare_marine$Peak_name,
  srt = 45,
  adj = 1,
  xpd = TRUE,
  cex = 1.1
)

# Legend
legend(
  "topright",
  legend = names(cols),
  col = cols,
  pch = 21,
  pt.bg = cols,
  bty = "n",
  cex = 1.2
)

# X-axis title
mtext("Peak", side = 1, line = 6)



