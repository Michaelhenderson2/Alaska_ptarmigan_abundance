library(patchwork)


##### For half normal #####

# Extract the estimated detection parameter (sigma) from the model.
# The model estimates sigma on the log scale, so exp() converts
# it back to its original scale.
sigma <- exp(coef(fm.whn, type = "det")[1])


# Create a sequence of distances at which to calculate
# detection probability.
# Starts at zero (directly on the transect) and extends
# to the maximum distance used in the survey.
# 100 points gives a smooth-looking curve.
dist <- seq(0, max(umf@dist.breaks), length.out = 100)


# Calculate detection probability at each distance.
# gxhn() applies the half-normal detection function using
# the estimated sigma parameter.
# Detection probability should be highest at distance zero
# and decline as distance increases.
p.hn <- unmarked::gxhn(dist, sigma = sigma)


# Plot the detection curve.
plot(dist, p.hn,
     
     # Draw a continuous line rather than individual points
     type = "l",
     
     # Set line thickness
     lwd = 2,
     
     # Set the y-axis limits from 0 to 1
     ylim = c(0, 1),
     
     # Label the x-axis
     xlab = "Distance (m)",
     
     # Label the y-axis
     ylab = "Detection probability",
     
     # Add a title
     main = "Willow Ptarmigan Half-normal detection function")


##### For the Hazard Rate #####

# Extract the estimated detection coefficients.
# These are estimated on the log scale.
b <- coef(fm.wha, type = "det")


# Extract the shape parameter.
# The first coefficient is the intercept.
# exp() converts the log-scale estimate back to
# the original parameter scale.
shape <- exp(b[1])


# Extract the estimated scale parameter.
# This is also converted from the log scale.
scale <- exp(coef(fm.wha, type = "scale")[1])


# Calculate detection probability at each distance.
# gxhaz() applies the hazard-rate detection function
# using the estimated shape and scale parameters.
p.ha <- unmarked::gxhaz(dist, shape = shape, scale = scale)


# Plot the detection curve.
plot(dist, p.ha,
     
     # Draw a continuous line
     type = "l",
     
     # Set line thickness
     lwd = 2,
     
     # Set y-axis limits from 0 to 1
     ylim = c(0, 1),
     
     # Label the x-axis
     xlab = "Distance (m)",
     
     # Label the y-axis
     ylab = "Detection probability",
     
     # Add a title
     main = "Willow Ptarmigan hazard-rate detection function")






##### Fancier plot that includes jtime for half normal #####
#I am less confident in this code section so I would either not use it or check it carefully. As I look through it, it seems to make sense though. 

# Create prediction data using the mean for jday and the first level of transect and observer pair. 
newdat.jtime <- data.frame(
  jtime = as.numeric(quantile(umf@siteCovs$jtime,
                              c(0.1, 0.5, 0.9),
                              na.rm = TRUE)),
  jday = mean(umf@siteCovs$jday, na.rm = TRUE),
  obsv_pair = factor(levels(umf@siteCovs$obsv_pair)[1],
                     levels = levels(umf@siteCovs$obsv_pair)),
  transect = factor(levels(umf@siteCovs$transect)[1],
                    levels = levels(umf@siteCovs$transect))
)

# Predict detection parameters using the model 
pred.jtime <- predict(fm.whn, type = "det", newdata = newdat.jtime)

pred.jtime

# Create distance sequence
dist.jtime <- seq(0, max(umf@dist.breaks), length.out = 100)

# Calculate detection curves using predicted sigma values
p.jtime <- sapply(pred.jtime$Predicted, function(s) {
  unmarked::gxhn(dist.jtime, sigma = s)
})

# Define colors
curve.colors <- c("blue", "darkgreen", "red")

# Plot curves
matplot(dist.jtime, p.jtime,
        type = "l",
        lwd = 2,
        lty = 1,
        col = curve.colors,
        ylim = c(0, 1),
        xlab = "Distance (m)",
        ylab = "Detection probability",
        main = "Willow Ptarmigan Half-normal detection function")

# Add matching legend
legend("topright",
       legend = c("Early", "Middle", "Late"),
       col = curve.colors,
       lty = 1,
       lwd = 2)


##### Fancier plot that includes jtime for hazard #####


# Create prediction data for three representative times of day:
# 10th percentile = early
# 50th percentile = middle
# 90th percentile = late
# Hold Julian day at its mean
# Hold observer pair and transect at their first factor levels

newdat.jtime.ha <- data.frame(
  jtime = as.numeric(quantile(umf@siteCovs$jtime,
                              probs = c(0.1, 0.5, 0.9),
                              na.rm = TRUE)),
  jday = mean(umf@siteCovs$jday, na.rm = TRUE),
  obsv_pair = factor(levels(umf@siteCovs$obsv_pair)[1],
                     levels = levels(umf@siteCovs$obsv_pair)),
  transect = factor(levels(umf@siteCovs$transect)[1],
                    levels = levels(umf@siteCovs$transect))
)

# Predict hazard-rate shape parameter for each time of day
pred.jtime.ha <- predict(fm.wha,
                         type = "det",
                         newdata = newdat.jtime.ha)

# Extract scale parameter and convert from log scale
# Scale is constant across the three time-of-day predictions
scale.ha <- exp(coef(fm.wha, type = "scale")[1])

# Create sequence of distances from zero to maximum survey distance
dist.jtime.ha <- seq(0, max(umf@dist.breaks), length.out = 100)

# Calculate detection probability at each distance
# Use the predicted shape parameter for each time of day
# and the estimated scale parameter
p.jtime.ha <- sapply(pred.jtime.ha$Predicted, function(s) {
  unmarked::gxhaz(dist.jtime.ha,
                  shape = s,
                  scale = scale.ha)
})

# Define colors for the three curves
curve.colors.ha <- c("blue", "darkgreen", "red")

# Plot detection curves
matplot(dist.jtime.ha, p.jtime.ha,
        type = "l",
        lwd = 2,
        lty = 1,
        col = curve.colors.ha,
        ylim = c(0, 1),
        xlab = "Distance (m)",
        ylab = "Detection probability",
        main = "Willow Ptarmigan Hazard-rate detection function")

# Add legend
legend("topright",
       legend = c("Early", "Middle", "Late"),
       col = curve.colors.ha,
       lty = 1,
       lwd = 2)





##### Histogram #####

wln_hist <- ggplot(mwiptlong, aes(x = distance)) +
  geom_histogram(binwidth = 50) +
  ylab("Frequency") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  theme_classic()






