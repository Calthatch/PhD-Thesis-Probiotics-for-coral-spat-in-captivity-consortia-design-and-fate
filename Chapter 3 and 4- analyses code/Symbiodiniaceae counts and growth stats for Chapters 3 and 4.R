### Symbiodiniaceae and change in basal disk area (growth) statistical analyses #####

###To compare changes in basal disk area (growth) and the number of harboured Symbiodiniaceae,the non-parametric Kruskal–Wallis rank-sum test (Kruskal
#and Wallis  1952) was employed. Post hoc pairwise comparisons were performed using Dunn's test (Dunn  1964) with Bonferroni correction (Bonferroni 1936) applied to adjust for
#multiple comparisons.###

### NOTE: Symbiodiniaceae, symbiont, and Zooxs are interchangeable terms for the algal cells counts 

### The method below was also applied to change in basal disk area (growth metric) 

### This method applies to chapter 3 and 4 analyses

#Example of code used below

### One Way ANOVA on Zooxs count data from 2021 Spawning experiment in 6-well plates

# Load relevant librarys

library(stats)
library(ggplot2)
library(FSA)
library(readxl)
library(dplyr)
library(ggpubr)
library(tidyverse)
library(broom)
library(AICcmodavg)
library(moments)

# Set the current working directory

# Change variables from i.e change a number or other assigned class to a factor with two levels


ZCT<-ZCT %>% mutate(
  Treatment=factor(Treatment,levels=c("C1", "C2", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9")))

ZCT<-ZCT %>% mutate(
  Replicate=factor(Replicate))

# Before running an ANOVA, we need to check if our data meets the normality,
# equality of variances and independence assumptions. There are several ways
# to explore each.

#Useful ressource: https://www.statology.org/anova-assumptions/

set.seed(0) # To make results reproducible

### Check for normality ###


### 1.a) Run ANOVA and check residuals (compares dataset to normal distribution) ###

# This has to be done on each variable V of the dataset (e.g. different timepoints)

#zpa stands for zooxs per area (area was measured in um^2)

model.T1 <- aov(zpa ~ Treatment, data = ZCT)
qqnorm(model.T1$residuals)
qqline(model.T1$residuals)

#Follows the line quite closely except a few points

# 1.b) Draw histogram for visual inspection 

hist(ZCT$zpa)

# Check graphs and see how closely the samples follow a normal distribution
# Check the graphs and see how closely the residuals follow the assumption

# Data points fall away from the line at low and high theoretical quantiles for Replicate, the data might need to be transformed to meet assumptions


# 1.c) Perform Shapiro-Wilk test to check for normal distribution
# If p value < 0.05, it means the data is NOT normally distributed; normally distributed if p > 0.05

SW.T1 <- shapiro.test(ZCT$zpa) 
p_SW.T1 <- SW.T1$p.value
p_SW.T1 

# P = 0.0366 so the data is not normally distributed

### Checking for the equality of variances ####

# 2.a) Visual inspection with boxplots

boxplot(zpa ~ Treatment, xlab='Treatment', ylab='zpa', data= ZCT)


# 2.b) Conduct a Bartlett's test
# If p < 0.05, the equality of variances is violated. If p > 0.05, the data respects the assumption

bartlett.test(zpa ~ Treatment, data=ZCT)


#P value is 0.6252 so the data meets this assumption

## Checking for independence

# Are our samples truly independent of each other? 
# There is no formal test you can use to verify that the observations in each group are indpenedent. The only way this assumption can be satisfied is if a randomized design was used. 

#Our sampling was random amongs the individually settled recruits

#Our data has violated 1 out of 3 tests and might need to be transformed 

#To determine which direction the data is skewed use


skewness(ZCT$zpa, na.rm = TRUE)

#We get 0.784 which is positive and close-ish to zero. We could use a sqrt(x) transformation or a log(x) if we have to

#First we visualize the data prior to the transformation

ggdensity(ZCT, x = "zpa", fill = "lightgray", title = "Zooxs per area") + scale_x_continuous(limits = c(0,0.01)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed")

#The produced plot tells us that the data is only slightly skewed right
#If we need to we can try a sqrt transformation first

#First lets run an ANOVA without a transformation 

T1.aov <- aov(zpa ~ Treatment, data = ZCT)
summary(T1.aov)

# Then run a post-hoc analysis to check which treatments differ from each other
# Tukey has an embedded correction for multiple testing

T1.tuk <- TukeyHSD(T1.aov)

summary(T1.tuk)

#There were no statistically significant differences in treatments so you don't actually need to run the TUkeyHSD test

#There are few other ways we could try this data, transform, or non parametric 

# Try a sqrt transformation

SqrtZCT <- sqrt(ZCT$zpa)
SqrtZCT

ZCT$zpa <- sqrt(ZCT$zpa) 

ggdensity(ZCT, x = "zpa", fill = "lightgray", title = "zpa") + scale_x_continuous(limits = c(0,2)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed")

#sqrt transformation looks really tight in  the above plot

#Now check assumptions on sqrt transformed data
 
model.T3 <- aov(zpa ~ Treatment, data = ZCT)
qqnorm(model.T3$residuals)
qqline(model.T3$residuals)

#The distribution follows the line very tightly. The data appears to now be normally distributed 

hist(ZCT$zpa)

#Fairly even distribution

bartlett.test(zpa ~ Treatment, data=ZCT)

#P-value is still well above 0.05 so the assumption of equality of variances is still met

skewness(ZCT$zpa, na.rm = TRUE)

# The skewness value is now even closer to 0 so our data is not skewed 

#Run ANOVA on sqrt transformed data 

T2.aov <- aov(zpa ~ Treatment, data = ZCT)
summary(T2.aov)

#The P value is almost identical to untransformed data

#Lets try a T test to confirm that there is no difference between the control and T6 at the very least

##Check using a non-parametric test

Growth.krusk <- kruskal.test(`Average per area` ~ Treatment, data = ZCT)
Growth.krusk


Growth.krusk <- kruskal.test(zpa ~ Treatment, data = ZCT)
Growth.krusk



#### Repeat for P. daedalea #####

# Change variables from i.e change a number or other assigned class to a factor with two levels


ZCPd<-ZCPd %>% mutate(
  Treatment=factor(Treatment,levels=c("C1", "C2", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9")))

ZCPd<-ZCPd %>% mutate(
  Replicate=factor(Replicate))

# Before running an ANOVA, we need to check if our data meets the normality,
# equality of variances and independence assumptions. There are several ways
# to explore each.

#Useful ressource: https://www.statology.org/anova-assumptions/

set.seed(0) # To make results reproducible

### Check for normality ###


### 1.a) Run ANOVA and check residuals (compares dataset to normal distribution) ###

# This has to be done on each variable V of the dataset (e.g. different timepoints)

#zpa stands for zooxs per area (area was measured in um^2)

model.T1 <- aov(`Average per area` ~ Treatment, data = ZCPd)
qqnorm(model.T1$residuals)
qqline(model.T1$residuals)

#Follows the line quite closely except a few points

# 1.b) Draw histogram for visual inspection 

hist(ZCPd$`Average per area`)

# Check graphs and see how closely the samples follow a normal distribution
# Check the graphs and see how closely the residuals follow the assumption

# Data points fall away from the line at low and high theoretical quantiles for Replicate, the data might need to be transformed to meet assumptions


# 1.c) Perform Shapiro-Wilk test to check for normal distribution
# If p value < 0.05, it means the data is NOT normally distributed; normally distributed if p > 0.05

SW.T1 <- shapiro.test(ZCPd$`Average per area`) 
p_SW.T1 <- SW.T1$p.value
p_SW.T1 

# P = 7.89e-10 so the data is not normally distributed

### Checking for the equality of variances ####

# 2.a) Visual inspection with boxplots

boxplot(`Average per area` ~ Treatment, xlab='Treatment', ylab='Average per area', data= ZCPd)


# 2.b) Conduct a Bartlett's test
# If p < 0.05, the equality of variances is violated. If p > 0.05, the data respects the assumption

bartlett.test(`Average per area` ~ Treatment, data=ZCPd)


#P value is 3.49e-05 so the data meets this assumption

## Checking for independence

# Are our samples truly independent of each other? 
# There is no formal test you can use to verify that the observations in each group are indpenedent. The only way this assumption can be satisfied is if a randomized design was used. 

#Our sampling was random amongs the individually settled recruits

#Our data has violated 1 out of 3 tests and might need to be transformed 

#To determine which direction the data is skewed use


skewness(ZCPd$`Average per area`, na.rm = TRUE)

#We get 3.82 which is positive and not as close to zero as we would like. We could use a sqrt(x) transformation or a log(x) if we have to

#First we visualize the data prior to the transformation

ggdensity(ZCPd, x = "Average per area", fill = "lightgray", title = "Zooxs per area") + scale_x_continuous(limits = c(0,0.01)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed")

#The produced plot tells us that the data is only slightly skewed right
#If we need to we can try a sqrt transformation first

#First lets run an ANOVA without a transformation 

T1.aov <- aov(`Average per area` ~ Treatment, data = ZCPd)
summary(T1.aov)

# Then run a post-hoc analysis to check which treatments differ from each other
# Tukey has an embedded correction for multiple testing

T1.tuk <- TukeyHSD(T1.aov)

T1.tuk

# There is some significance in the data 
# Between T1-T9, T9-T3, T9-T4, T9-T6

#There are few other ways we could try this data, transform, or non parametric 

# Kruskal - Wallis test (non parametric test)

Averageperarea.krusk <- kruskal.test(`Average per area` ~ Treatment, data = ZCPd)
Print(Averageperarea.krusk)
Averageperarea.krusk

# There is no significance found 

# Try a sqrt transformation

SqrtZCT <- sqrt(ZCT$zpa)
SqrtZCT

ZCT$zpa <- sqrt(ZCT$zpa) 

ggdensity(ZCT, x = "zpa", fill = "lightgray", title = "zpa") + scale_x_continuous(limits = c(0,2)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed")

#sqrt transformation looks really tight in  the above plot

#Now check assumptions on sqrt transformed data

model.T3 <- aov(zpa ~ Treatment, data = ZCT)
qqnorm(model.T3$residuals)
qqline(model.T3$residuals)

#The distribution follows the line very tightly. The data appears to now be normally distributed 

hist(ZCT$zpa)

#Fairly even distribution

bartlett.test(zpa ~ Treatment, data=ZCT)

#P-value is still well above 0.05 so the assumption of equality of variances is still met

skewness(ZCT$zpa, na.rm = TRUE)

# The skewness value is now even closer to 0 so our data is not skewed 

#Run ANOVA on sqrt transformed data 

T2.aov <- aov(zpa ~ Treatment, data = ZCT)
summary(T2.aov)
