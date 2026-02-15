#...............................................................................

# Libraries ----

library(lme4)
library(AICcmodavg) # aictab
library(nlme) # for gls
library(MASS) # glmmPQL
library(glmmML) # glmmML
library(grDevices) # gray.colors 
library(car) # leveneTest
library(MuMIn)
library(glmmTMB)
library(DHARMa)

# Print R version and all loaded package versions
sessionInfo()

# install.packages("devtools")
devtools::session_info()

#...............................................................................

# 1 - Create data set ----

#-

# Provide path to data
p.d <- "C:/Alban/TROY/Res/Mussels/DATA/data_mussels.csv"

#-

# Read data set from file
ds = read.csv(p.d)
colnames(ds)[1] = 'rank'
#View(ds)
#str(ds)

#---

# select variables for analysis
ds = subset( ds, select = c(
  # 1 - variables at 'unit' level
  # i - spatio-temporal aspects of sampling 
  week, zone, reach, quadrat, unit, late_sampling, 
  # ecological conditions in unit
  temp, moist, depth, cover_prim, cover_near, substr_prim,
  # 2 - variable at 'individual mussel' level
  species, length, live, surface
) )

#---

# Change some variables into factors
ds$zone = as.factor(ds$zone)
ds$reach = as.factor(ds$reach)
ds$quadrat = as.factor(ds$quadrat)
ds$late_sampling = as.factor(ds$late_sampling)
ds$cover_near = as.factor(ds$cover_near)
ds$surface = as.factor(ds$surface)

#---

# remove missing data (check a few variables)
nrow(ds)
ds = ds[!is.na(ds$live) & !is.na(ds$temp) & !is.na(ds$moist),]
nrow(ds)

#---

# debug
is.factor(ds$zone); levels(ds$zone)
c(mean(ds$temp), sd(ds$temp))
str(ds)

#---

# keep only most abundant mussel species
table(ds$species)
ds = ds[ds$species == 'ep',]
dim(ds)

#---

# lump the levels of cover_prim (singularity in glmer otherwise)
table(ds$cover_prim)
# dead_veget -> organic_matter, # also (TBD) silt -> clay ?
cover_prim.new = ds$cover_prim
for( i in 1 : dim(ds)[1] ) {
  #if( ds$cover_prim[i] == 'silt' ) cover_prim.new[i] = 'clay'
  if( ds$cover_prim[i] == 'dead_veget' ) cover_prim.new[i] = 'organic_matter'
}
table(cover_prim.new)
ds$cover_prim = cover_prim.new
#ds$cover_prim = droplevels(ds$cover_prim) # not needed any more

#---

# Transform qualitative variables into factors to accommodate R's new version
ds$cover_prim = as.factor(ds$cover_prim)
ds$substr_prim = as.factor(ds$substr_prim)
ds$unit = as.factor(ds$unit)
ds$species = as.factor(ds$species)

#...............................................................................


# 2 - Data subset ----

change_week = TRUE

#-

if(change_week == TRUE) {
  
  # change week as a flood variable (# of weeks of drought)
  
  # no quadrat/mussel was sampled in zones 2 and 3 in weeks 1 and 13, because they were flooded:
  # From Meet: on week 1 only zone 1 was dry and zone 2 and zone 3 were submerged. Similarly, on the 13th week only zone 1 was dry and zone 2 and zone 3 were submerged
  
  dim(ds[ds$week == 1 & ds$zone == 1,])[1]
  dim(ds[ds$week == 13 & ds$zone == 1,])[1]
  
  dim(ds[ds$week == 1 & ds$zone == 2,])[1]
  dim(ds[ds$week == 13 & ds$zone == 2,])[1]
  
  dim(ds[ds$week == 1 & ds$zone == 3,])[1]
  dim(ds[ds$week == 13 & ds$zone == 3,])[1]
  
  # accordingly, for zone 1: week 1 -> 13 remain the same
  # for zones 2,3: week 2 -> week 1, week 3 -> week 2 ... and week 13 -> week 12 (no week 13)
  
  dry = ds$week
  
  for( i in 1 : dim(ds)[1] ) {
    if(ds$zone[i] == 2 | ds$zone[i] == 3) dry[i] = dry[i] - 1
  }
  
  unique(ds[ (ds$zone == 2 | ds$zone == 3), 'week'])
  unique(dry[ (ds$zone == 2 | ds$zone == 3)])
  
  #  View( cbind(dry, ds) )
  # View(cbind(zone = ds$zone, week = ds$week, dry)) # OK, debugged 20220912
  
  ds$week = dry # now week has become the number of weeks of drought for all 3 zones (week 1  = we are on week 1 of drought, etc.)
  
} # if(change_week == TRUE)

#---

no_late_sampling = FALSE

#-

if(no_late_sampling == TRUE){

  ds = ds[ds$late_sampling == 0,]

} # if(no_late_sampling == TRUE)

dim(ds)[1] # 866 vs 875 if TRUE
# RESULTS ~ IDENTICAL (same best model etc.)

#---

# standardize quantitative explanatory factors
ds$temp = scale(ds$temp)
ds$moist = scale(ds$moist)
ds$depth = scale(ds$depth)
ds$length = scale(ds$length)

#---

# Adress collinearity
ds_quant = subset(ds, 
                  select = c(temp, moist, depth, length, week))
round( cor(ds_quant), 2 )
plot(ds$week, ds$temp)
abline(lm(ds$temp ~ ds$week))
# r(temp, week = -0.85) 
# -> remove week as expl. factor from further analyses?
# -> Or rather, always include week in models as a confounding factor (we look at residuals of temperature after controlling for exondation time...)

#---

# Reorder week to avoid spaguetti plots # debugged 20221220

ds0 = ds

# https://www.r-bloggers.com/r-sorting-a-data-frame-by-the-contents-of-a-column/
ds = ds[order(ds$week),]

(ds0$quadrat == ds$quadrat)
# View(ds0); View(ds)

sum(ds0$week) == sum(ds$week)
unique( sort(ds0$unit) == sort(ds$unit) )

all.equal(sum(ds0$temp), sum(ds$temp))
all.equal(sum(ds0$length), sum(ds$length))

#---

# sample size

ta = table(ds$unit)
ta = ta[ta>0]; length(ta)
dim(ta)
summary(as.vector(ta))
sd(ta)

#...............................................................................


# 3 - Univariate analysis ( Analysis at the individual --mussel-- level) ----

#---

# quantitative variables

# f.loess inspired by https://www.r-bloggers.com/sab-r-metrics-basics-of-loess-regression/
f.loess = function(Xvar = "temp", Yvar = "live", d = ds, span = 1){
  Y = d[ , Yvar]; X = d[ , Xvar]
  fit <- loess(Y ~ X, span = span)
  pred.X <- seq(from = min(X), to = max(X), length.out = 100)
  pred.Y <- predict(fit, pred.X, se = TRUE) 
  plot(Y ~ X, ylab = "", xlab = "", cex.main = 1.5,# bty = 'n',
       main = paste( Yvar, " vs. ", Xvar, sep = "" ) )
  lines(pred.X, pred.Y$fit, lty = "solid", col = "black", lwd = 3)
  lines(pred.X, pred.Y$fit - 2 * pred.Y$se.fit, lty = 2, col = "black", lwd = 1)
  lines(pred.X, pred.Y$fit + 2 * pred.Y$se.fit, lty = 2, col = "black", lwd = 1)
}

# quantitative variables

# Fig. A1.1. 

par( mfrow = c(3,2), mar = c(2,2,1,0)+0.1, cex.axis = 1, pch = 19, cex.main = 1 )
f.loess(Xvar = "week", Yvar = "temp")
f.loess("moist")
f.loess("week")
f.loess("depth")
f.loess("temp")
f.loess("length")

#---

# Qualitative variables

f.plot.cat = function(Xvar = "surface", Yvar = "live", d = ds){
  
  X = d[, Xvar]; Y = d[, Yvar]
  n.cat = length(levels(X))
  
  res = matrix(rep(NA, 6*n.cat), nrow = 6)
  colnames(res) = substr(levels(X), 1, 7)
  rownames(res) = c("n", "mean", "SD", "SE", "LCL", "UCL") 
  
  res["mean", ] = m = tapply(Y, X, mean)
  res["SD", ] = s = tapply(Y, X, sd)
  res["n", ] = n = tapply(Y, X, length)
  res["SE", ] = SE = s / sqrt(n)
  res["LCL", ] = m - qt(0.975, n-1) * SE
  res["UCL", ] = m + qt(0.975, n-1) * SE
  res = round(res, 3)
  
  #graph
  stripchart(
    Y ~ X, vert = T, xaxt = "n",
    pch = 19, cex = 0, col = 'black',
    bty = 'n', xlab = "", ylab = '', 
    main = paste( Yvar, " vs. ", Xvar, sep = "" ) )
  axis(1, at = 1 : n.cat, labels = colnames(res))
  points( res["mean",] ~ c(1:n.cat), ylim = c(0,1),
          bty = 'n', pch = 15, cex = 1.5, col = 'black',
          xlab = "", ylab = 'Live probability', main = "")
  segments(x0 = c(1:n.cat), 
           y0 = res["LCL",], 
           x1 = c(1:n.cat), 
           y1 = res["UCL",],
           col = 'black', lwd = 2)
  
  res
  
} # end of f.plot.cat

#---

# Make a graph

# Fig. A1.2. 

par( mfrow = c(3,2), mar = c(2,2,1,0)+0.1, cex.axis = 1, pch = 19, cex.main = 1.2 )
f.plot.cat('zone')
f.plot.cat('reach')
f.plot.cat('cover_prim')
f.plot.cat('cover_near')
f.plot.cat('substr_prim')
f.plot.cat('surface')

# debug
mean(ds[ds$surface == 0, 'live']) # OK
mean(ds[ds$surface == 1, 'live']) # OK
vi = ds[ds$surface == 1, 'live']
mean(vi) - qt(0.975, length(vi)-1) * sd(vi) / sqrt( length(vi) ) # lower bound OK
mean(vi) + qt(0.975, length(vi)-1) * sd(vi) / sqrt( length(vi) ) # upper bound OK
                                       
#...............................................................................

# 4 - Model selection ----

# Forward model selection with glmmML and change_week = TRUE

if(change_week == TRUE) {
  
  # step 1: basic model is m0 including week as a covariate, allowing for a quadratic relationship
  # potential quadratic models are included for quantitative variables
  
  #-
  
  # Select m0: pick m0.2 -> becomes m0
  ( m0 = glmmML(live ~ week, cluster = unit, family = binomial, data = ds) )
  ( m0.2 = glmmML(live ~ week + I(week^2), cluster = unit, family = binomial, data = ds) )
  m0$aic; m0.2$aic
  
  #-
  
  ( m0 = glmmML(live ~ week + I(week^2), cluster = unit, family = binomial, data = ds) )
  ( m.temp = update(m0, . ~ week + I(week^2) + temp) )
  ( m.temp.2 = update(m0, . ~ week + I(week^2) + temp + I(temp^2)) )
  ( m.moist = update(m0, . ~ week + I(week^2) + moist) )
  ( m.moist.2 = update(m0, . ~ week + I(week^2) + moist + I(moist^2)) )
  ( m.depth = update(m0, . ~ week + I(week^2) + depth) )
  ( m.depth.2 = update(m0, . ~ week + I(week^2) + depth + I(depth^2)) )
  ( m.length = update(m0, . ~ week + I(week^2) + length) )
  ( m.length.2 = update(m0, . ~ week + I(week^2) + length + I(length^2)) )
  ( m.zone = update(m0, . ~ week + I(week^2) + zone) )
  ( m.reach = update(m0, . ~ week + I(week^2) + reach) )
  ( m.cover_prim = update(m0, . ~ week + I(week^2) + cover_prim) )
  ( m.cover_near = update(m0, . ~ week + I(week^2) + cover_near) )
  ( m.substr_prim = update(m0, . ~ week + I(week^2) + substr_prim) )
  ( m.surface = update(m0, . ~ week + I(week^2) + surface) )
  
  m.list = 
    list(m0 = m0, 
         temp = m.temp, temp.2 = m.temp.2, 
         moist = m.moist, moist.2 = m.moist.2,
         depth = m.depth, depth.2 = m.depth.2, 
         length = m.length,length.2 = m.length.2, 
         zone = m.zone, reach = m.reach,
         cov_I = m.cover_prim, cov_near = m.cover_near, 
         substr_I = m.substr_prim, surface = m.surface)
  
  #-
  
  f.aic = function(mod = m.list){
    n.mod = length( names(mod) )
    AIC_step = rep(NA, n.mod)
    names(AIC_step) = names(mod)
    for(i in 1 : n.mod) AIC_step[i] = (mod[i])[[1]]$aic
    sort(AIC_step)
  }
  f.aic()
  
  # surface is selected
  
  #--
  
  # step 2
  
  ( m0 = m.surface )
  ( m.temp = update(m.temp, . ~ . + surface) )
  ( m.temp.2 = update(m.temp.2, . ~ . + surface) )
  ( m.moist = update(m.moist, . ~ . + surface) )
  ( m.moist.2 = update(m.moist.2, . ~ . + surface) )
  ( m.depth = update(m.depth, . ~ . + surface) )
  ( m.depth.2 = update(m.depth.2, . ~ . + surface) )
  ( m.length = update(m.length, . ~ . + surface) )
  ( m.length.2 = update(m.length.2, . ~ . + surface) )
  ( m.zone = update(m.zone, . ~ . + surface) )
  ( m.reach = update(m.reach, . ~ . + surface) )
  ( m.cover_prim = update(m.cover_prim, . ~ . + surface) )
  ( m.cover_near = update(m.cover_near, . ~ . + surface) )
  ( m.substr_prim = update(m.substr_prim, . ~ . + surface) )
  
  m.list = 
    list(m0 = m0, 
         temp = m.temp, temp.2 = m.temp.2, 
         moist = m.moist, moist.2 = m.moist.2,
         depth = m.depth, depth.2 = m.depth.2, 
         length = m.length,length.2 = m.length.2, 
         zone = m.zone, reach = m.reach,
         cov_I = m.cover_prim, cov_near = m.cover_near, 
         substr_I = m.substr_prim)
  
  
  f.aic()
  
  # length.2 is best model; length removed too
  
  #--
  
  # step 3
  
  ( m0 = m.length.2 )
  
  ( m.temp = update(m.temp, . ~ . + length + I(length^2)) )
  ( m.temp.2 = update(m.temp.2, . ~ . + length + I(length^2)) )
  ( m.moist = update(m.moist, . ~ . + length + I(length^2)) )
  ( m.moist.2 = update(m.moist.2, . ~ . + length + I(length^2)) )
  ( m.depth = update(m.depth, . ~ . + length + I(length^2)) )
  ( m.depth.2 = update(m.depth.2, . ~ . + length + I(length^2)) )
  ( m.zone = update(m.zone, . ~ . + length + I(length^2)) )
  ( m.reach = update(m.reach, . ~ . + length + I(length^2)) )
  ( m.cover_prim = update(m.cover_prim, . ~ . + length + I(length^2)) )
  ( m.cover_near = update(m.cover_near, . ~ . + length + I(length^2)) )
  ( m.substr_prim = update(m.substr_prim, . ~ . + length + I(length^2)) )
  
  m.list = 
    list(m0 = m0, 
         temp = m.temp, temp.2 = m.temp.2, 
         moist = m.moist, moist.2 = m.moist.2,
         depth = m.depth, depth.2 = m.depth.2, 
         zone = m.zone, reach = m.reach,
         cov_I = m.cover_prim, cov_near = m.cover_near, 
         substr_I = m.substr_prim)
  
  f.aic()
  
  # moist.2 is selected
  
  #--
  
  # step 4
  
  ( m0 = m.moist.2 )
  
  ( m.temp = update(m.temp, . ~ . + moist+ I(moist^2)) )
  ( m.temp.2 = update(m.temp.2, . ~ . + moist+ I(moist^2)) )
  ( m.depth = update(m.depth, . ~ . + moist+ I(moist^2)) )
  ( m.depth.2 = update(m.depth.2, . ~ . + moist+ I(moist^2)) )
  ( m.zone = update(m.zone, . ~ . + moist+ I(moist^2)) )
  ( m.reach = update(m.reach, . ~ . + moist+ I(moist^2)) )
  ( m.cover_prim = update(m.cover_prim, . ~ . + moist+ I(moist^2)) )
  ( m.cover_near = update(m.cover_near, . ~ . + moist+ I(moist^2)) )
  ( m.substr_prim = update(m.substr_prim, . ~ . + moist+ I(moist^2)) )
  
  m.list = 
    list(m0 = m0, 
         temp = m.temp, temp.2 = m.temp.2, 
         depth = m.depth, depth.2 = m.depth.2, 
         zone = m.zone, reach = m.reach,
         cov_I = m.cover_prim, cov_near = m.cover_near, 
         substr_I = m.substr_prim)
  
  f.aic()
  
  # cover_near is selected
  
  #--
  
  # step 5
  
  ( m0 = m.cover_near )
  
  ( m.temp = update(m.temp, . ~ . + cover_near) )
  ( m.temp.2 = update(m.temp.2, . ~ . + cover_near) )
  ( m.depth = update(m.depth, . ~ . + cover_near) )
  ( m.depth.2 = update(m.depth.2, . ~ . + cover_near) )
  ( m.zone = update(m.zone, . ~ . + cover_near) )
  ( m.reach = update(m.reach, . ~ . + cover_near) )
  ( m.cover_prim = update(m.cover_prim, . ~ . + cover_near) )
  ( m.substr_prim = update(m.substr_prim, . ~ . + cover_near) )
  
  m.list = 
    list(m0 = m0, 
         temp = m.temp, temp.2 = m.temp.2, 
         depth = m.depth, depth.2 = m.depth.2, 
         zone = m.zone, reach = m.reach,
         cov_I = m.cover_prim,
         substr_I = m.substr_prim)
  
  f.aic()
  
  # depth.2 is selected
  
  #--
  
  # step 6
  
  ( m0 = m.depth.2)
  
  ( m.temp = update(m.temp,   . ~ . + depth+ I(depth^2)))
  ( m.temp.2 = update(m.temp.2,   . ~ . + depth+ I(depth^2)))
  ( m.zone = update(m.zone,   . ~ . + depth+ I(depth^2)))
  ( m.reach = update(m.reach,   . ~ . + depth+ I(depth^2)))
  ( m.cover_prim = update(m.cover_prim,   . ~ . + depth+ I(depth^2)))
  ( m.substr_prim = update(m.substr_prim,   . ~ . + depth+ I(depth^2)))
  
  m.list = 
    list(m0 = m0, 
         temp = m.temp, temp.2 = m.temp.2, 
         zone = m.zone, reach = m.reach,
         cov_I = m.cover_prim,
         substr_I = m.substr_prim)
  
  f.aic()
  MuMIn::model.sel(m0, m.temp, m.temp.2, m.zone, m.reach, m.cover_prim, m.substr_prim)
  
  # zone could be selected, but neither zone nor temp significant, so we end here.
  ds2 = ds
  ds2$zone = factor(ds2$zone, levels = c('2', '1', '3'))
  levels(ds2$zone)
  
  ( best.model_plus_zone = glmmML(live ~ 
                                    week + I(week^2) + 
                                    surface + 
                                    length + I(length^2) +
                                    moist + I(moist^2) +
                                    cover_near +
                                    depth + I(depth^2) +
                                    zone,
                                    cluster = unit, 
                                    family = binomial, data = ds2))
  summary(best.model_plus_zone)
  
  #---
  
  # best model
  
  ( best.model = glmmML(live ~ 
                          week + I(week^2) + 
                          surface + 
                          length + I(length^2) +
                          moist + I(moist^2) +
                          cover_near +
                          depth + I(depth^2),
                          cluster = unit, 
                          family = binomial, data = ds))
  
  # export summary table
  x = best.model
  coef = x$coefficients
  se = x$coef.sd
  z = coef / se
  p = 2 * pnorm(abs(z), lower.tail = F)
  y = data.frame(coef = coef, se = se, z = z, p = p)
  colnames(y) = c('coef', 'se(coef)', 'z', 'Pr(>|z|)')
  y
  # write.table(y, "C:/Alban/TROY/Res/Mussels/DATA/best.model.txt", sep = '\t', dec = '.')
  
} # if(change_week == TRUE)

#...............................................................................

# 5 - Plot and estimate effect sizes and 95% prediction interval for best model----


# effect size is for a typical quadrat (random effect = 0)
# average effect when other quant var = their respective average, cover_near & surface = 0 (no additional cover and mussel burried)

#---

# Debug

#coefs = best.model$coefficients
#type = 'quant'
#plot.data = TRUE
#X = 'length'
#xlab = 'week'
#ylab = 'live'
#main = "Length"

#---

# create f.avg.effect function # debugged 10/31/2025 - outputs improved as compared to vs 13 (submitted vs) but gives identical plot and results

f.avg.effect = function(coefs = best.model$coefficients, type = 'quant', plot.data = TRUE, 
                        X = 'length', xlab = 'Week of drawdown', ylab = 'Survival', main = "Length", cex.leg = .8){
  
  #---
  
  # define antilogit function
  
  antilogit = function(x) round ( 1 / (1 + exp(-x)) , 8)
  # antilogit2 = function(g) exp(g) / (1 + exp(g)) (Zuur p. 330) = same thing as antilogit (debugged 20221022)
  
  #---
  
  # create the base plot = f.plot.cat.3 
  
  f.plot.cat.3 = function(X = as.factor(ds$week), Y = ds$live,
                          Xvar = "week", Yvar = "live",
                          plot.data = TRUE,
                          xlab = 'week', ylab = 'live', main = "Moisture"){
    
    #X = d[, Xvar]; Y = d[, Yvar]
    n.cat = length(levels(X))
    
    res = matrix(rep(NA, 6*n.cat), nrow = 6)
    colnames(res) = substr(levels(X), 1, 7)
    rownames(res) = c("n", "mean", "SD", "SE", "LCL", "UCL") 
    
    #graph
    stripchart(
      Y ~ X, vert = T, xaxt = "n",
      pch = 19, cex = 0, col = 'black', 
      bty = 'n', xlab = xlab, ylab = ylab, main = main
      # main = paste( Yvar, " vs. ", Xvar, sep = "" )
    )
    axis(1, at = 1 : n.cat, labels = colnames(res))
    
    if(plot.data == TRUE) {
      res["mean", ] = m = tapply(Y, X, mean)
      res["SD", ] = s = tapply(Y, X, sd)
      res["n", ] = n = tapply(Y, X, length)
      res["SE", ] = SE = s / sqrt(n)
      res["LCL", ] = m - qt(0.975, n-1) * SE
      res["UCL", ] = m + qt(0.975, n-1) * SE
      res = round(res, 3)
      
      points( res["mean",] ~ c(1:n.cat), ylim = c(0,1),
              bty = 'n', pch = 19, cex = 0.8, col = 'black',
              xlab = "", ylab = 'Live probability', main = "")
      segments(x0 = c(1:n.cat), 
               y0 = res["LCL",], 
               x1 = c(1:n.cat), 
               y1 = res["UCL",],
               col = 'black', lwd = 1)
      
      res
    }
    
  } # end 
  
  #f.plot.cat.3(plot.data = F)
  
  f.plot.cat.3(plot.data = plot.data, 
               xlab = xlab, ylab = ylab, main = main)
  
  #---
  
  # Add the prediction for default/base model
  week = ds$week # 1:13 gives same result, but doesn't work for 95% CI
  pred.week_logit = coefs['(Intercept)'] + coefs['week'] * week + 
    coefs['I(week^2)'] * week^2
  pred.week_01 = antilogit( pred.week_logit )
  lines(week, pred.week_01, lty = 1, col = 'black')
  
  #---
  
  # define functions to add the predicted effect to the plot
  
  f.q_length = function(q = q50, lty = 3, col = 'black'){
    
    # add lines on graph
    pred.length_logit = coefs['(Intercept)'] + coefs['week'] * week + 
      coefs['I(week^2)'] * week^2 + coefs['length'] * q + coefs['I(length^2)'] * q^2
    pred.length_01 = antilogit( pred.length_logit )
    lines(week, pred.length_01, lty = lty, col = col)
    
    # effect size
    #print(range(pred.length_01 - pred.week_01))
    range(pred.length_01 - pred.week_01)
    
  }
  
  #-
  
  f.q_depth = function(q = q50, lty = 3, col = 'black'){
    
    # add lines on graph
    pred.depth_logit = coefs['(Intercept)'] + coefs['week'] * week + 
      coefs['I(week^2)'] * week^2 + coefs['depth'] * q + coefs['I(depth^2)'] * q^2
    pred.depth_01 = antilogit( pred.depth_logit )
    lines(week, pred.depth_01, lty = lty, col = col)
    
    # effect size
    range(pred.depth_01 - pred.week_01)
    
  }
  
  #-
  
  f.q_moist = function(q = q50, lty = 3, col = 'black'){
    
    # add lines on graph
    pred.moist_logit = coefs['(Intercept)'] + coefs['week'] * week + 
      coefs['I(week^2)'] * week^2 + coefs['moist'] * q + coefs['I(moist^2)'] * q^2
    pred.moist_01 = antilogit( pred.moist_logit )
    lines(week, pred.moist_01, lty = lty, col = col)
    
    # effect size
    range(pred.moist_01 - pred.week_01)
    
  }
  
  #---
  
  if(type == 'quant') {
    
    if(X == 'length') f.q = f.q_length
    if(X == 'depth') f.q = f.q_depth
    if(X == 'moist') f.q = f.q_moist
    
    #-
    
    v = ds[, X]
    
    q = quantile(v, probs = c(0.025, 0.5, 0.975))
    
    fq.p = f.q(q = q[1], lty = 1, col = 'purple')
    fq.b = f.q(q = -1, lty = 1, col = 'blue') # mean - SD
    # f.q(q = q[2], lty = 3, col = 'black') # median
    fq.o = f.q(q = 1, lty = 1, col = 'orange') # mean + SD
    fq.r = f.q(q = q[3], lty = 1, col = 'red')
    
    # legend
    legend("topright", legend = c('2.5%','mean-SD', 'mean', 'mean+SD', '97.5%'), 
           col = c('purple','blue', 'black', 'orange',  'red'),
           lty = 1, cex = cex.leg)
    
    # effect size
    x.quant = rbind(fq.p, fq.b, fq.o, fq.r)
    rownames(x.quant) = c('2.5%', 'mean - SD', 'mean + SD', '97.5%')
    colnames(x.quant) = c('min', 'max')
    effect.size.quant = x.quant
    
  } # if(type == 'quant')
  
  #---
  
  if(type != 'quant') {
    
    # 95% Prediction interval for quadrats based on Zuur et al. Mixed effects models... p. 330 
    sd.rand.intercept = best.model$sigma # note: need best.model to be defined outside
    # best.model$sigma with glmmML - debuged 20230729
    p.upper = exp(pred.week_logit+1.96*sd.rand.intercept) / (1 + exp(pred.week_logit+1.96*sd.rand.intercept)) 
    p.lower = exp(pred.week_logit-1.96*sd.rand.intercept) / (1 + exp(pred.week_logit-1.96*sd.rand.intercept))
    lines(week, p.upper, col = 'black', lty = 5)
    lines(week, p.lower, col = 'black', lty = 5)
    
    # cover near
    pred.near1_logit = pred.week_logit + coefs['cover_near1']
    pred.near1_01 = antilogit( pred.near1_logit )
    lines(week, pred.near1_01, lty = 3, col = 'black')
    
    # surface
    pred.surface1_logit  = pred.week_logit + coefs['surface1']
    pred.surface1_01 = antilogit( pred.surface1_logit )
    lines(week, pred.surface1_01, lty = 2, col = 'black')
    
    # legend
    legend("topright", legend = c('mean', '95% PI', '+surface', '+cover_near'), 
           col = c(rep('black', 2), rep('black', 2)),
           lty = c(1,5,2,3), cex = cex.leg)
    
    # effect size
    x = rbind(
      round(range(pred.surface1_01 - pred.week_01), 3),
      round(range(pred.near1_01 - pred.week_01), 3)
    )
    rownames(x) = c('+surface', '+cover')
    colnames(x) = c('min', 'max')
    x
    effect.size.qual = x
    
  }
  
  #---
  
  if( type == 'quant' ) effect.size.qual = NA
  
  if( type == 'qual' ) effect.size.quant = NA
  
  list(
    # res = data.frame( week = ds$week, pred.live = pred.week_01 ),
    mean.surv_predicted = data.frame( 
      week = unique(ds$week), pred.live = unique(pred.week_01) ),
    effect.size.qual = effect.size.qual,
    effect.size.quant = effect.size.quant
  )
  
  #---
  
} # end for f.avg.effect function

#---

par(mfrow = c(2,2), mar = c(2,2,1,0)+0.4, 
    cex.axis = 1, cex.lab = 1, mgp = c(1.5,0.5,0) )
cex.leg_ = .6
f.avg.effect(X = NA, type = 'qual', plot.data = TRUE, main = "", cex.leg = cex.leg_)
text(2, .8, 'a) Cat. Var.', cex = cex.leg_, pos = 4)
f.avg.effect(X = 'moist', plot.data = F, main = "", cex.leg = cex.leg_)
text(1, .95, 'b) Moisture', cex = cex.leg_, pos = 4)
f.avg.effect(X = 'length', plot.data = F, main = "", cex.leg = cex.leg_)
text(1, .95, 'c) Length', cex = cex.leg_, pos = 4)
f.avg.effect(X = 'depth', plot.data = F, main = "", cex.leg = cex.leg_)
text(1, .95, 'd) Depth', cex = cex.leg_, pos = 4)

#---

# Figure for publication

setwd("C:/Alban/TROY/Res/Mussels/paper/SE_Nat")

# Figure 2

tiff('Fig. 2.TIFF', 
     width = 4, height = 4, units = 'in', res = 300)

par(mfrow = c(2,2), mar = c(2,2,1,0)+0.4, 
    cex.axis = 1, cex.lab = 1, mgp = c(1.5,0.5,0) )
cex.leg_ = .6
f.avg.effect(X = NA, type = 'qual', plot.data = TRUE, main = "", cex.leg = cex.leg_)
text(2, .8, 'a) Cat. Var.', cex = cex.leg_, pos = 4)
f.avg.effect(X = 'moist', plot.data = F, main = "", cex.leg = cex.leg_)
text(1, .95, 'b) Moisture', cex = cex.leg_, pos = 4)
f.avg.effect(X = 'length', plot.data = F, main = "", cex.leg = cex.leg_)
text(1, .95, 'c) Length', cex = cex.leg_, pos = 4)
f.avg.effect(X = 'depth', plot.data = F, main = "", cex.leg = cex.leg_)
text(1, .95, 'd) Depth', cex = cex.leg_, pos = 4)

dev.off()

#...............................................................................

# 6 - model validation using DHARMA----

# re-estimate best model using glmmTMB

( best.model_2 = glmmTMB(live ~ 
                           week + I(week^2) + 
                           surface + 
                           length + I(length^2) +
                           moist + I(moist^2) +
                           cover_near +
                           depth + I(depth^2) +
                           (1 | unit), 
                           family = binomial(link="logit"), REML = FALSE, 
                           data = ds))
summary(best.model_2)

AIC(best.model, best.model_2)

performance::check_collinearity(best.model_2)

#-

bm = best.model_2

#---

# Check for VIF

( best.model_2.VIF = glmmTMB(live ~ 
                               #week + I(week^2) + 
                               surface + 
                               length + I(length^2) +
                               moist + I(moist^2) +
                               cover_near +
                               depth + I(depth^2) +
                               (1 | unit), 
                             family = binomial(link="logit"), REML = FALSE, 
                             data = ds))

summary(best.model_2.VIF)

AIC(best.model, best.model_2, best.model_2.VIF)

performance::check_collinearity(best.model_2.VIF)

#-

( best.model_2.VIF2 = glmmTMB(live ~ 
                                week + 
                                # I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))

summary(best.model_2.VIF2)

AIC(best.model, best.model_2, best.model_2.VIF2)

performance::check_collinearity(best.model_2.VIF2)

#-

( best.model_2.VIF3 = glmmTMB(live ~ 
                                #week + 
                                I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))

summary(best.model_2.VIF3)

AIC(best.model, best.model_2, best.model_2.VIF3)

performance::check_collinearity(best.model_2.VIF3)

#---

# Check for interactions

( best.model_2_int0 = glmmTMB(live ~ 
                                week + I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                temp:moist +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))
summary(best.model_2_int0)

AIC(best.model, best.model_2_int0)

performance::check_collinearity(best.model_2_int0)

#-

( best.model_2_int1 = glmmTMB(live ~ 
                                week + I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                week:moist +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))
summary(best.model_2_int1)

AIC(best.model, best.model_2_int1)

performance::check_collinearity(best.model_2_int1)

#-

( best.model_2_int2 = glmmTMB(live ~ 
                                week + I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                moist:substr_prim +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))
summary(best.model_2_int2)

AIC(best.model, best.model_2_int2)

performance::check_collinearity(best.model_2_int2)

#-

( best.model_2_int3 = glmmTMB(live ~ 
                                week + I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                moist:cover_prim +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))
summary(best.model_2_int3)

AIC(best.model, best.model_2_int3)

performance::check_collinearity(best.model_2_int3)

#-

( best.model_2_int4 = glmmTMB(live ~ 
                                week + I(week^2) + 
                                surface + 
                                length + I(length^2) +
                                moist + I(moist^2) +
                                cover_near +
                                depth + I(depth^2) +
                                moist:surface +
                                (1 | unit), 
                              family = binomial(link="logit"), REML = FALSE, 
                              data = ds))
summary(best.model_2_int4)

AIC(best.model, best.model_2_int4)

performance::check_collinearity(best.model_2_int4)

#---

# Model validity 
# Based e.g. on: https://cran.r-project.org/web/packages/DHARMa/vignettes/DHARMa.html

#-

# simulate residuals based on the model

simulationOutput_bm = simulateResiduals(fittedModel = bm)

#-

# Fig. A2.1.

# plotQQunif creates a qq-plot to detect overall deviations from the expected distribution, by default with added tests for correct distribution (KS test), dispersion and outliers.

par(mfrow=c(1,1))
plotQQunif(simulationOutput_bm) 

# Tests associated with plotQQunif

testUniformity(simulationOutput_bm) # tests if the overall distribution conforms to expectations

testDispersion(simulationOutput_bm) # tests if the simulated dispersion is equal to the observed dispersion

testOutliers(simulationOutput_bm, type = 'binomial') # tests if there are more simulation outliers than expected

#-

# Fig. A2.2. 

# Residual plot: Residuals against predicted values
# Residual plot: if the model was correctly specified, we expect the DHARMa (scaled) residuals to be uniformly distributed in the y direction when plotted against the predicted values.

par(mar = c(3,3,3,1))
plotResiduals(simulationOutput_bm) 

# testQuantiles tests whether the locations of quantile regressions of residuals against the predicted values for the 0.25, 0.50, and 0.75 quantiles conform to the expected locations for the uniform distribution

testQuantiles(simulationOutput_bm, quantiles = c(0.25, 0.5, 0.75), plot = T) 

#...............................................................................
