#### Statistical analyses on Phenoloxidase and Total Potential Phenoloxidase datasets ####

### For all host response measurements, the assumptions of normality and homogeneity of variances were tested using the 
#Shapiro–Wilk test (Shapiro and Wilk 1965) and Bartlett's test (Bartlett  1937), respectively. These assumptions were satisfied for enzyme activity data (measured as change in OD490,
#mg protein−1 min−1). Differences in enzyme activities between treatments and controls were investigated using analysis of
#variance (ANOVA), followed by Tukey's honestly significant difference (HSD) test for post hoc pairwise comparisons (confidence level: 95%).

### This applies to chapter 3 and 4 of the thesis ###

# An example of how the code was applied to our datsets is found below

### One way ANOVA on A. tenuis total potential Phenoloxidase data. This dataset was created by Felicity Kuek and normalised to the total Phenoloxidase count.
# In this dataset there are three samples per treatment, each sample was taken from the average of three runs in a 96-well plate.
# Meaning that each treatment is technically representing 9 samples. Keeping in mind that each "sample" was a pool of recruits. 

# Load relevant library's

library(stats)
library(ggplot2)
library(FSA)
library(readxl)
library(dplyr)
library(ggpubr)
library(tidyverse)
library(broom)
library(AICcmodavg)
library(car)
library(moments)

#upload excel sheet with raw data

# Change variables from i.e change a number or other assigned class to a factor with two levels

AtPhenoloxidase<-AtPhenoloxidase %>% mutate(
  Treatment=factor(Treatment,levels=c("C1", "C2", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9")))


# Before running an ANOVA, we need to check if our data meets the normality,
# equality of variances and independence assumptions. There are several ways
# to explore each.

#Useful resource: https://www.statology.org/anova-assumptions/

set.seed(0) 

# To make results rePhenoloxidaseducible

## Check for normality

# 
# 1.a) Run ANOVA and check residuals (compares dataset to normal distribution)
# This has to be done on each variable V of the dataset (e.g. different timepoints)

model.T1 <- aov(TpPhenoloxidase ~ Treatment, data = AtPhenoloxidase)
qqnorm(model.T1$residuals)
qqline(model.T1$residuals)


# Running qq plots on growth and growth mortality show the same level of deviance from normality.
# Therefore the assumption is violated either way

# 1.b) Draw histogram for visual inspection 

hist(AtPhenoloxidase$TpPhenoloxidase)


# Check graphs and see how closely the samples follow a normal distribution
# Check the graphs and see how closely the residuals follow the assumption

# Data points fall away from the line at low and high theoretical quantiles, the data will likely need to be transformed to meet asumptions


# 1.c) Perform Shapiro-Wilk test to check for normal distribution
# If p value < 0.05, it means the data is NOT normally distributed; normally distributed if p > 0.05

SW.T1 <- shapiro.test(AtPhenoloxidase$TpPhenoloxidase) 
p_SW.T1 <- SW.T1$p.value
p_SW.T1 

#P value of 0.03487


#The P values is less than 0.05 so our data is technically NOT normally distributed 

## Checking for the equality of variances

# 2.a) Visual inspection with boxplots

boxplot(TpPhenoloxidase ~ Treatment, xlab='Treatment', ylab='Phenoloxidase', data= AtPhenoloxidase)


# 2.b) Conduct a Bartlett's test
# If p < 0.05, the equality of variances is violated. If p > 0.05, the data respects the assumption

bartlett.test(TpPhenoloxidase ~ Treatment, data=AtPhenoloxidase)

# check p value


#The P-value is greater than 0.05 (p-value= 0.0643) so the equality of variances is fine! 

## Checking for independence

# Are our samples truly independent of each other? 
# There is no formal test you can use to verify that the observations in each group are indepenedent. The only way this assumption can be satisfied is if a randomized design was used. 

#Our sampling was random among the individually settled recruits

#Our data has violated 1 out of 3 tests and might need to be transformed

#To determine which direction the data is skewed use


skewness(AtPhenoloxidase$TpPhenoloxidase, na.rm = TRUE)


#We get 0.780 for Phenoloxidase which is positive meaning we could use a sqrt(x) transformation or a log10(x) or if the data is severely skewed a 1/x




ggdensity(AtPhenoloxidase, x = "TpPhenoloxidase", fill = "lightgray", title = "Phenoloxidase") + scale_x_continuous(limits = c(0,2)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed")

#The above code does not work on this dataset...unclear why 


#Try to run the anova without transformation

Phenoloxidase.aov <- aov(TpPhenoloxidase ~ Treatment, data = AtPhenoloxidase) 
summary(Phenoloxidase.aov)

# There is significance in Phenoloxidase v treatment 


## Now we can try to run a post-hoc test on the growth significance to pinpoint where this is seen

TukeyHSD(Phenoloxidase.aov, conf.level=.95)


#Significance is only seen in Phenoloxidase data between T4-T2

#Try running a non-parametric test

## Kruskal - Wallis Test

Phenoloxidase.krusk <- kruskal.test(TpPhenoloxidase ~ Treatment, data = AtPhenoloxidase)
print(Phenoloxidase.krusk)

#P value of 0.0498 so there is significance in the dataset

#Dunn's test to find the significance

dunnTest(TpPhenoloxidase ~ Treatment, data = AtPhenoloxidase, method = "bonferroni")

# In the adjusted P values the only significance is found between T2-T4

########## Repeat for P. daedalea datset ####################

### One way ANOVA on P. daedalea Phenoloxidase data. This dataset was created by Felicity Kuek and normalised to the total protein cont.
# In this dataset there are three samples per treatment, each sample was taken from the average of three runs in a 96-well plate.
# Meaning that each treatment is technically representing 9 samples. Keeping in mind that each "sample" was a pool of recruits. 
# The calculations following the averaging were to standadise each sample to the total protein content.
# For example the line estimate obtained for A. tenuis was 1214.77 and -4.87. The samples were then multiplied by 1214 and -4.87 subracted.
# This gives us the "Protein" value. The units are in ug/mL

# Change variables from i.e change a number or other assigned class to a factor with two levels

PdPhenoloxidase<-PdPhenoloxidase %>% mutate(
  Treatment=factor(Treatment,levels=c("C1", "C2", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9")))


# Before running an ANOVA, we need to check if our data meets the normality,
# equality of variances and independence assumptions. There are several ways
# to explore each.

#Useful resource: https://www.statology.org/anova-assumptions/

set.seed(0) 

# To make results reproducible

## Check for normality

# 
# 1.a) Run ANOVA and check residuals (compares dataset to normal distribution)
# This has to be done on each variable V of the dataset (e.g. different timepoints)

model.T1 <- aov(Phenoloxidase ~ Treatment, data = PdPhenoloxidase)
qqnorm(model.T1$residuals)
qqline(model.T1$residuals)

#There is one or two outliers that deviate from the line 

# Running qq plots on growth and growth mortality show the same level of deviance from normality.
# Therefore the assumption is violated either way

# 1.b) Draw histogram for visual inspection 

hist(PdPhenoloxidase$Phenoloxidase)


# Check graphs and see how closely the samples follow a normal distribution
# Check the graphs and see how closely the residuals follow the assumption

# Data points fall away from the line at low and high theoretical quantiles, the data will likely need to be transformed to meet asumptions


# 1.c) Perform Shapiro-Wilk test to check for normal distribution
# If p value < 0.05, it means the data is NOT normally distributed; normally distributed if p > 0.05

SW.T1 <- shapiro.test(PdPhenoloxidase$Phenoloxidase) 
p_SW.T1 <- SW.T1$p.value
p_SW.T1 

#P value of 0.603


#The P values is more than 0.05 so our data IS normally distributed 

## Checking for the equality of variances

# 2.a) Visual inspection with boxplots

boxplot(Phenoloxidase ~ Treatment, xlab='Treatment', ylab='Phenoloxidase', data= PdPhenoloxidase)


# 2.b) Conduct a Bartlett's test
# If p < 0.05, the equality of variances is violated. If p > 0.05, the data respects the assumption

bartlett.test(Phenoloxidase ~ Treatment, data=PdPhenoloxidase)

# check p value


#The P-value is greater than 0.05 (p-value= 0.1812) so the equality of variances is fine! 

## Checking for independence

# Are our samples truly independent of each other? 
# There is no formal test you can use to verify that the observations in each group are indepenedent. The only way this assumption can be satisfied is if a randomized design was used. 

#Our sampling was random among the individually settled recruits


skewness(PdPhenoloxidase$Phenoloxidase, na.rm = TRUE)


ggdensity(PdPhenoloxidase, x = "Phenoloxidase", fill = "lightgray", title = "Phenoloxidase") + scale_x_continuous(limits = c(0,2)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed")

#The above code does not work on this dataset...unclear why 


#Try to run the anova without transformation

Phenoloxidase.aov <- aov(Phenoloxidase ~ Treatment, data = PdPhenoloxidase) 
summary(Phenoloxidase.aov)

# There is NO significance in Phenoloxidase v treatment 


## If we  run a post-hoc test what happens?

TukeyHSD(Phenoloxidase.aov, conf.level=.95)


#Significance is only seen in Phenoloxidase data is between C1-T8... not sure how to interpret that 

#Try running a non-parametric test

## Kruskal - Wallis Test

Phenoloxidase.krusk <- kruskal.test(Phenoloxidase ~ Treatment, data = PdPhenoloxidase)
print(Phenoloxidase.krusk)

#P value of 0.1171 so there is NO significance in the dataset

#Dunn's test to find the significance

dunnTest(Phenoloxidase ~ Treatment, data = PdPhenoloxidase, method = "bonferroni")


