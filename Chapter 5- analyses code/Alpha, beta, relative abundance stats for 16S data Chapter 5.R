# Alpha, beta, and realative abundance statistics for spawning 22 experiment #

#Load libraries
library(phyloseq)
library(ggplot2)
library(ggpubr)
library(ape)
library(dplyr)
library(vegan)
library(RColorBrewer)
library(dunn.test)
library(FSA)
library(gridExtra)
library(grid)
library(RVAideMemoire)
library(tidyverse)
library(glmmTMB)
library(emmeans)
library(DHARMa)
library(pairwiseAdonis)
library(car)
library(stats)

### Uload your phyloseq object


rich_corals <- subset_samples(phy.cl.r, SampleType == "Coral") 

# Create a table with alpha diversity indices using the rarified dataset!!!
Corals_Dindex <- estimate_richness(rich_corals)

# Attach the sample metadata to this table of diversity indices
# First add a common column (sampleID) at the start of both matrices, then attach the metadata
sampleID <- rownames(Corals_Dindex)
Corals_Dindex <- cbind(sampleID, Corals_Dindex) %>% data.frame()
sampleID <- rownames(sample_data(phy.cl.r))
sample_data(phy.cl.r) <- cbind(sampleID, sample_data(phy.cl.r)) %>% data.frame()
rich_fact_corals <- Corals_Dindex %>% left_join(data.frame(sample_data(phy.cl.r)))

# Only run richness metric on coral samples 

rich_TimePoints <- subset(rich_fact_corals, TimePoint %in% c("Day 18", "Day 21", "Day 27"))

rich_TimePoints$Treatment <- as.factor(rich_TimePoints$Treatment)
rich_TimePoints$TimePoint <- as.factor(rich_TimePoints$TimePoint)

model_Shannon_TimePoints <- glmmTMB(Shannon ~ Treatment+TimePoint, data = rich_TimePoints)

S.resid.TimePoints <- model_Shannon_TimePoints %>% simulateResiduals(plot=TRUE, integerResponse = TRUE)
#No significant problems detected 

model_Shannon_TimePoints %>% summary ()

model_Shannon_TimePoints %>% emmeans (~Treatment|TimePoint) %>% pairs %>% rbind(adjust='BH')

# We do not find any significant differences within timepoints and between treatments

# Try comparing Days and Treatments

model_Shannon_TimePoints <- glmmTMB(Shannon ~ Treatment*TimePoint, data = rich_TimePoints)

S.resid.TimePoints <- model_Shannon_TimePoints %>% simulateResiduals(plot=TRUE, integerResponse = TRUE)

emm_Time <- emmeans(model_Shannon_TimePoints, ~ Treatment * TimePoint)

pairs(emm_Time, adjust = "BH")

model_Shannon_TimePoints %>% summary ()

model_Shannon_TimePoints %>% emmeans (~Treatment|TimePoint) %>% pairs %>% rbind(adjust='BH')

### Check for an effect of Temperature 

rich_sub <- subset(rich_fact_corals, TimePoint %in% c("Day 21", "Day 27"))

rich_sub$TimePoint <- factor(rich_sub$TimePoint)
rich_sub$Treatment <- factor(rich_sub$Treatment)
rich_sub$Temperature <- factor(rich_sub$Temperature)

model_reduced <- glmmTMB(
  Shannon ~ Treatment * TimePoint * Temperature,
  data = rich_sub
)

simulateResiduals(model_reduced, plot = TRUE)

Anova(model_reduced, type = "III")  # Likelihood ratio tests

# One result is significnat lets investigate


emm_tp_temp <- emmeans(model_reduced, ~ Temperature | TimePoint)

pairs(emm_tp_temp, adjust = "BH")

emm_df <- as.data.frame(emm_tp_temp)
ggplot(emm_df, aes(x = Temperature, y = emmean, group = TimePoint, color = TimePoint)) +
  geom_point(position = position_dodge(0.2), size = 3) +
  geom_errorbar(aes(ymin = emmean - SE, ymax = emmean + SE), width = 0.2, position = position_dodge(0.2)) +
  geom_line(position = position_dodge(0.2)) +
  ylab("Estimated Shannon Diversity") +
  theme_minimal()

emm_full <- emmeans(model_reduced, ~ TimePoint * Temperature)
pairs(emm_full, adjust = "BH")

#### Ok there is no significance in this data set lets simplify ####

# Run type 3 ANOVA

Anova(model_Shannon_TimePoints, type = "III")

Anova(model_Shannon_Delivery, type = "III")

###### Break it down and using ANOVAS and kruskal.test to find significance

#### Delivery Day 06 comparisons ####

set.seed(0)

to_test_rich_Delivery_Day06 <- subset(rich_Delivery, TimePoint %in% c("Day 06"))

aov.Shannon_Delivery <- aov(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day06)                               

qqnorm(aov.Shannon_Delivery$residuals)
qqline(aov.Shannon_Delivery$residuals)

hist(to_test_rich_Delivery_Day06$Shannon)

Sh_Delivery_Day06 <- shapiro.test(to_test_rich_Delivery_Day06$Shannon)
p_Sh_Delivery_Day06 <- Sh_Delivery_Day06$p.value
#p=0.1125

boxplot(Shannon ~ Tr_Tm_Tp, xlab='Treatment', ylab='Shannon index', data= to_test_rich_Delivery_Day06)

bartlett.test(Shannon ~ Tr_Tm_Tp, data=to_test_rich_Delivery_Day06)
#p=0.3041

kruskal.Shannon_Delivery_Day06 <- kruskal.test(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day06)
print(kruskal.Shannon_Delivery_Day06)
#p=0.9062

dunn.Shannon_Delivery_Day06 = dunnTest(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day06, method = "bonferroni")

dunn.Shannon_Delivery_Day06

#### Delivery Day 18 comparisons ####

to_test_rich_Delivery_Day18 <- subset(rich_Delivery, TimePoint %in% c("Day 18"))

aov.Shannon_Delivery_Day18 <- aov(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day18)                               

qqnorm(aov.Shannon_Delivery_Day18$residuals)
qqline(aov.Shannon_Delivery_Day18$residuals)

hist(to_test_rich_Delivery_Day18$Shannon)

Sh_Delivery_Day18 <- shapiro.test(to_test_rich_Delivery_Day18$Shannon)
p_Sh_Delivery_Day18 <- Sh_Delivery_Day18$p.value
#p=0.0243

boxplot(Shannon ~ Tr_Tm_Tp, xlab='Treatment', ylab='Shannon index', data= to_test_rich_Delivery_Day18)

bartlett.test(Shannon ~ Tr_Tm_Tp, data=to_test_rich_Delivery_Day18)
#p=0.8655

kruskal.Shannon_Delivery_Day18 <- kruskal.test(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day18)
print(kruskal.Shannon_Delivery_Day18)
#p=0.9808

dunn.Shannon_Delivery_Day18 = dunnTest(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day18, method = "bonferroni")

dunn.Shannon_Delivery_Day18

#### Delivery Day 6 to Day 18 

to_test_rich_Delivery_Day06_Day18 <- subset(rich_Delivery, TimePoint %in% c("Day 06", "Day 18"))

aov.Shannon_Delivery_Day06_Day18 <- aov(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day06_Day18)                               

qqnorm(aov.Shannon_Delivery_Day06_Day18$residuals)
qqline(aov.Shannon_Delivery_Day06_Day18$residuals)

hist(to_test_rich_Delivery_Day06_Day18$Shannon)

Sh_Delivery_Day06_Day18 <- shapiro.test(to_test_rich_Delivery_Day06_Day18$Shannon)
p_Sh_Delivery_Day06_Day18 <- Sh_Delivery_Day06_Day18$p.value
#p=0.2538

boxplot(Shannon ~ Tr_Tm_Tp, xlab='Treatment', ylab='Shannon index', data= to_test_rich_Delivery_Day06_Day18)

bartlett.test(Shannon ~ Tr_Tm_Tp, data=to_test_rich_Delivery_Day06_Day18)
#p=0.4301

kruskal.Shannon_Delivery_Day06_Day18 <- kruskal.test(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day06_Day18)
print(kruskal.Shannon_Delivery_Day06_Day18)
#p=0.1392

dunn.Shannon_Delivery_Day06_Day18 = dunnTest(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Delivery_Day06_Day18, method = "bonferroni")

dunn.Shannon_Delivery_Day06_Day18

#### Heat stress experiment #######

#### Heat Stress Day 21 #######

to_test_rich_Heat_Day21 <- subset(rich_Heat, TimePoint %in% c("Day 21"))

aov.Shannon_Delivery <- aov(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day21)                               

qqnorm(aov.Shannon_Delivery$residuals)
qqline(aov.Shannon_Delivery$residuals)

hist(to_test_rich_Heat_Day21$Shannon)

Sh_Heat_Day21 <- shapiro.test(to_test_rich_Heat_Day21$Shannon)
p_Sh_Heat_Day21 <- Sh_Heat_Day21$p.value
#p=0.00777

boxplot(Shannon ~ Tr_Tm_Tp, xlab='Treatment', ylab='Shannon index', data= to_test_rich_Heat_Day21)

bartlett.test(Shannon ~ Tr_Tm_Tp, data=to_test_rich_Heat_Day21)
#p=0.1506

kruskal.Shannon_Heat_Day21 <- kruskal.test(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day21)
print(kruskal.Shannon_Heat_Day21)
#p=0.3753

dunn.Shannon_Heat_Day21 = dunnTest(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day21, method = "bonferroni")

dunn.Shannon_Heat_Day21

#### heat stress day 27 ####

to_test_rich_Heat_Day27 <- subset(rich_Heat, TimePoint %in% c("Day 27"))

aov.Shannon_Delivery_Day27 <- aov(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day27)                               

qqnorm(aov.Shannon_Delivery_Day27$residuals)
qqline(aov.Shannon_Delivery_Day27$residuals)

hist(to_test_rich_Heat_Day27$Shannon)

Sh_Heat_Day27 <- shapiro.test(to_test_rich_Heat_Day27$Shannon)
p_Sh_Heat_Day27 <- Sh_Heat_Day27$p.value
#p=0.000325

boxplot(Shannon ~ Tr_Tm_Tp, xlab='Treatment', ylab='Shannon index', data= to_test_rich_Heat_Day27)

bartlett.test(Shannon ~ Tr_Tm_Tp, data=to_test_rich_Heat_Day27)
#p=0.09835

kruskal.Shannon_Heat_Day27 <- kruskal.test(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day27)
print(kruskal.Shannon_Heat_Day27)
#p=0.481

dunn.Shannon_Heat_Day27 = dunnTest(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day27, method = "bonferroni")

dunn.Shannon_Heat_Day27

#### Heat stress day 21 to day 27 ######### 

to_test_rich_Heat_Day21_Day27 <- subset(rich_Heat, TimePoint %in% c("Day 21", "Day 27"))

aov.Shannon_Heat_Day21_Day27 <- aov(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day21_Day27)                               

qqnorm(aov.Shannon_Heat_Day21_Day27$residuals)
qqline(aov.Shannon_Heat_Day21_Day27$residuals)

hist(to_test_rich_Heat_Day21_Day27$Shannon)

Sh_Heat_Day21_Day27 <- shapiro.test(to_test_rich_Heat_Day21_Day27$Shannon)
p_Sh_Heat_Day21_Day27 <- Sh_Heat_Day21_Day27$p.value
#p=1.124

boxplot(Shannon ~ Tr_Tm_Tp, xlab='Treatment', ylab='Shannon index', data= to_test_rich_Heat_Day21_Day27)

bartlett.test(Shannon ~ Tr_Tm_Tp, data=to_test_rich_Heat_Day21_Day27)
#p=0.07844

kruskal.Shannon_Heat_Day21_Day27 <- kruskal.test(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day21_Day27)
print(kruskal.Shannon_Heat_Day21_Day27)
#p=0.5249

dunn.Shannon_Heat_Day21_Day27 = dunnTest(Shannon ~ Tr_Tm_Tp, data = to_test_rich_Heat_Day21_Day27, method = "bonferroni")

dunn.Shannon_Heat_Day21_Day27


############# Beta diversity analyses #######################

# Analyses conducted on non rarified data

# Below is an excampale of the code used

Delivery21 <- subset_samples(phy.clean, TimePoint == "Day 21" & SampleType == "Coral")

DistBC_Delivery21 = phyloseq::distance(Delivery21, method = "bray") 

dat_Delivery21 = as(sample_data(Delivery21), "data.frame")

adonis2(DistBC_Delivery21 ~ Treatment, data = dat_Delivery21, permutations = 9999)

# Ensure that the variables are factors 
dat_Delivery21$Treatment <- as.factor(dat_Delivery21$Treatment)

pairwise_beta_D21 <- pairwise.adonis2(DistBC_Delivery21 ~ Treatment, data = dat_Delivery21, nperm= 9999)

pairwise_beta_D21

#Now we check the homogeneity of variance 

beta_Delivery21 <- betadisper(DistBC_Delivery21, sample_data(Delivery21)$Treatment)

disper.test.Delivery21 = permutest(beta_Delivery21, permutations =9999)

disper.test.Delivery21

# a sig result of 0.05 was returned

### Now you we try to figure out where the significane is coming from

TukeyHSD(beta_Delivery21)

boxplot(beta_Delivery21, main = "Distance to Centroid by Treatment")


##### Try adjusting the P values using BH method ###

p_values_betaD21 <- sapply(pairwise_beta_D21, function(x) {
  if (is.data.frame(x) && "Pr(>F)" %in% colnames(x)) {  # Ensure x is a data frame and has the p-value column
    return(x$`Pr(>F)`[1])  # Extract the first row's p-value
  } else {
    return(NA)  # Return NA if not applicable
  }
})

# Remove NA values (if any)
p_values_betaD21 <- p_values_betaD21[!is.na(p_values_betaD21)]

# Print extracted p-values
print(p_values_betaD21)


# Apply Benjamini-Hochberg FDR correction
p_adjusted_values_betaD21 <- p.adjust(p_values_betaD21, method = "BH")

# Print adjusted p-values
print(p_adjusted_values_betaD21)


# Another example

############### Compare Day 18 to Day 21 with temp and treatment #################

Stressed <- subset_samples(phy.clean, TimePoint %in% c("Day 18","Day 21") & SampleType == "Coral")

# Calculate dissimilarity matrix

DistBC_Stressed = phyloseq::distance(Stressed, method = "bray") 

dat_Stressed = as(sample_data(Stressed), "data.frame")

adonis2(DistBC_Stressed ~ Tr_Tm_Tp, strata = dat_Stressed$TimePoint, data = dat_Stressed, permutations = 9999)

pairwise.adonis2(DistBC_Stressed ~ Tr_Tm_Tp, data = dat_Stressed, nperm = 9999)

# Save the pairwise.adonis2 output to an object
pairwise_results_Stressed <- pairwise.adonis2(DistBC_Stressed ~ Tr_Tm_Tp, data = dat_Stressed, nperm = 9999)

capture.output(pairwise_results_Stressed, file = "pairwise_results_Stressed.txt")

# Open the file in your default text editor
file.show("pairwise_results_Stressed.txt")

#### Correct for multiple testing with BH method #####

p_values_betaD18_d21 <- sapply(pairwise_results_Stressed, function(x) {
  if (is.data.frame(x) && "Pr(>F)" %in% colnames(x)) {  # Ensure x is a data frame and has the p-value column
    return(x$`Pr(>F)`[1])  # Extract the first row's p-value
  } else {
    return(NA)  # Return NA if not applicable
  }
})

# Remove NA values (if any)
p_values_betaD18_d21 <- p_values_betaD18_d21[!is.na(p_values_betaD18_d21)]

# Print extracted p-values
print(p_values_betaD18_d21)


# Apply Benjamini-Hochberg FDR correction
p_adjusted_values_betaD18_d21 <- p.adjust(p_values_betaD18_d21, method = "BH")

# Print adjusted p-values
print(p_adjusted_values_betaD18_d21)

# Another example on smaller subset 

# Subset to Day 21 only
Stressed21 <- subset_samples(phy.clean, TimePoint == "Day 21" & SampleType == "Coral")

DistBC_Stressed21 <- phyloseq::distance(Stressed21, method = "bray")
dat_Stressed21 <- as(sample_data(Stressed21), "data.frame")

# Make sure Treatment and Temperature are factors
dat_Stressed21$Treatment <- as.factor(dat_Stressed21$Treatment)
dat_Stressed21$Temperature <- as.factor(dat_Stressed21$Temperature)

# Test interaction effect
adonis2(DistBC_Stressed21 ~ Treatment * Temperature, data = dat_Stressed21, permutations = 9999)

# There is significance here so now we drill into where the significance is found
# Starting with temperatures

#  for 27.5°C at Day 21
Temp21_27C <- subset_samples(phy.clean, TimePoint == "Day 21" & Temperature == "27.5C" & SampleType == "Coral")
DistBC_21_27C <- phyloseq::distance(Temp21_27C, method = "bray")
dat_21_27C <- as(sample_data(Temp21_27C), "data.frame")

adonis2(DistBC_21_27C ~ Treatment, data = dat_21_27C, permutations = 9999)

pairwise.adonis2(DistBC_21_27C ~ Treatment, data = dat_21_27C, permutations = 9999, p.adjust.m = "fdr") 
#fdr is false discovery rate, same thing as BH correction

# For 30.5C at day 21

Temp21_30C <- subset_samples(phy.clean, TimePoint == "Day 21" & Temperature == "30.5C" & SampleType == "Coral")
DistBC_21_30C <- phyloseq::distance(Temp21_30C, method = "bray")
dat_21_30C <- as(sample_data(Temp21_30C), "data.frame")

adonis2(DistBC_21_30C ~ Treatment, data = dat_21_30C, permutations = 9999)

pairwise.adonis2(DistBC_21_30C ~ Treatment, data = dat_21_30C, permutations = 9999, p.adjust.m = "fdr") 

# No significant pairwise comparisons

Temp21_33C <- subset_samples(phy.clean, TimePoint == "Day 21" & Temperature == "33.5C" & SampleType == "Coral")
DistBC_21_33C <- phyloseq::distance(Temp21_33C, method = "bray")
dat_21_33C <- as(sample_data(Temp21_33C), "data.frame")

adonis2(DistBC_21_33C ~ Treatment, data = dat_21_33C, permutations = 9999)

pairwise.adonis2(DistBC_21_33C ~ Treatment, data = dat_21_33C, permutations = 9999, p.adjust.m = "fdr") 

##################################################################
#### Relative abundance data using Wilcoxons rank test############
##################################################################

#Upload excel sheet with relative abundance numbers for each ASV of interest

# One example of the code used

set.seed(123)

####### Separate data into small comparable data sets ###

### Early 18 vs Early 21 ########

Early18v21 <- subset(Rose, Treatment == "Early" & Day %in% c(18, 21))

Early18v21 |> ggplot(aes(y = Abundance, x = Day, color=Temperature)) +
  geom_point() 

stat.test.Early18v21 <- Early18v21  %>%
  wilcox_test(Abundance ~ Day) %>%
  add_significance()
stat.test.Early18v21

bxp.Early18v21 <- ggboxplot(
  Early18v21, x = "Day", y = "Abundance", 
  ylab = "Abundance", xlab = "Day", add = "jitter"
  )
bxp.Early18v21
  
stat.test.Early18v21 <- stat.test.Early18v21 %>% add_xy_position(x = "Day")
bxp.Early18v21 + 
  stat_pvalue_manual(stat.test.Early18v21, tip.length = 0) +
  labs(subtitle = get_test_label(stat.test.Early18v21, detailed = TRUE))

#Summary Stats#
Early18v21 %>%
  group_by(Day) %>%
  get_summary_stats(Abundance, type = "median_iqr")

### Early 21 vs Early 27 ########

Early21v27 <- subset(Rose, Treatment == "Early" & Day %in% c(21, 27))

stat.test.Early21v27 <- Early21v27  %>%
  wilcox_test(Abundance ~ Day) %>%
  add_significance()
stat.test.Early21v27

bxp.Early21v27 <- ggboxplot(
  Early21v27, x = "Day", y = "Abundance", 
  ylab = "Abundance", xlab = "Day", add = "jitter"
  )
bxp.Early21v27
  
stat.test.Early21v27 <- stat.test.Early21v27 %>% add_xy_position(x = "Day")
bxp.Early21v27 + 
  stat_pvalue_manual(stat.test.Early21v27, tip.length = 0) +
  labs(subtitle = get_test_label(stat.test.Early21v27, detailed = TRUE))

#Summary Stats#
Early21v27 %>%
  group_by(Day) %>%
  get_summary_stats(Abundance, type = "median_iqr")
