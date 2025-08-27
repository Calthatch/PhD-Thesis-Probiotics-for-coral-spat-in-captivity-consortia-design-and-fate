#### sPLS-DA statistics ####

#"Drivers in microbial diversity among treatments were investigated using Sparse Partial Least Squares Discriminant Analysis
#(s)PLS-DA (Lê Cao et al. 2011) and principal component analysis (PCA) in the mixOmics package (Rohart et al. 2017). The(s)PLS-DA model incorporates the predictor matrix (bacterial
#taxonomic abundance data) and the response vector (treatment). This approach allowed for the identification of important
#microbial taxa that differentiated between treatments while accounting for the compositional nature of the microbiome data."

# This general code applies to Chapter 3 and 4 sPLS-DA analyses

#load libraries

library(mixOmics)
library(ggplot2)
library(decontam)
library(ape)
library(dplyr)
library(vegan)
library(microbiome)
library(phyloseq)
library(biomformat)
library(dada2)
library(ggpubr)
library(nlme)
library(edgeR)
library(DESeq2)
library(tidyr)
library(tidyverse)
library(patchwork)

#http://mixomics.org/case-studies/splsda-srbct-case-study/
#http://mixomics.org/methods/spls-da/
##file:///C:/Users/calla/Downloads/Code_for_Terzin_et_al_Microbial_Function_Outperforms_Taxonomy_in_Inferring_
#Water_Chemistry_across_the_Great_Barrier_Reef.html#Principal_Components_Analysis_(PCA)_-_What_are_the_main_clustering_
#patterns_between_our_reefs_based_on_physico-chemical_data9

# Load in your unrarified phyloseq object

# Subset the phyloseq object so that only 1 species and day is present
Akenti18 <- subset_samples(phy.clean, Species == "A. tenuis" & Age == "18 Days")

### Getting the relative abundances
# Taxa
Akenti18_RA = transform_sample_counts(Akenti18, function(x) x / sum(x) )

# removing all OTUs that are less than 0.001% abundant, play with this number to find a sweet spot for not loosing too much data
Akenti18_RA_no_rare = filter_taxa(Akenti18_RA, function(x) mean(x) > 1e-3, TRUE)

#Transform into a clr 
Clr.Aken.18 <- microbiome::transform(Akenti18_RA_no_rare, "clr")

# Make an OTU table from a phyloseq object, then transpose the columns and rows, optional-create a data frame 
OTUAken18 = as(otu_table(Clr.Aken.18), "matrix")
if(taxa_are_rows(Clr.Aken.18)) {OTUAken18 <- t(OTUAken18)}

# Check samples are in rows
dim(OTUAken18)

#50 samples 98 ASVs (OTUs)

# Instead of having the OTU labels lets add in Family.Genus instead

OTUs_biplot_Ak18 <- as.data.frame(Clr.Aken.18@otu_table) %>% 
  t() # mixOmics needs samples and microbes to be reordered, so transposing here
# Check dimensions of data
dim(OTUs_biplot_Ak18)

Akenti18_GS <- left_join(otu_table(Clr.Aken.18) %>%
                           as.data.frame %>%
                           rownames_to_column("OTU"),
                         tax_table(Clr.Aken.18) %>%
                           as.data.frame %>%
                           rownames_to_column("OTU")) %>%
  unite(taxonomy, c(Family, Genus), sep = "; ") # Adding Taxonomy info


## Joining, by = "OTU"
Akenti18_GS <- Akenti18_GS %>% 
  dplyr::select("OTU", "taxonomy")
# Merging with the OTUs_biplot object
OTUs_Akenti18_GS <- left_join(t(OTUs_biplot_Ak18) %>% 
                                as.data.frame() %>% 
                                rownames_to_column("OTU"),
                              Akenti18_GS) %>% 
  unite(Annotations, c(OTU, taxonomy), sep = "_") %>% 
  column_to_rownames("Annotations") %>%  # moving this as row posing back into the right format
  t() # trans

# Create your 'X and Y' variables for PLS-DA

Ak18X <- OTUs_Akenti18_GS

Ak18Y <- Clr.Aken.18@sam_data$Treatment

### sPLS-Da ###
# Run the method with no development just to get an idea of what the dataset roughly looks like in this form
result.plsda.Aken.18 <- plsda(Ak18X, Ak18Y)

# Plot the
plotIndiv(result.plsda.Aken.18, group=Clr.Aken.18@sam_data$Treatment, ellipse=TRUE) # plot the samples


# Initial analysis 
# Preliminary analysis with PCA, this should help us determine where the major sources of variation is coming from 
# start with ncomp = 10 can adjust as needed **
pca.Ak18 = pca(Ak18X, ncomp = 6, center = TRUE, scale = TRUE)
plot(pca.Ak18)

# Plot
plotIndiv(pca.Ak18, group = Clr.Aken.18@sam_data$Treatment, ind.names = FALSE, 
          legend = TRUE, title = 'PCA on A. kenti Day 13 data, comp 1 - 2') # onto the PCA subspace

# Initial sPLS-DA model
# set ncomp to 10 for performance assessment later, change as needed****
Ak18.splsda <- splsda(Ak18X, Ak18Y, ncomp = 6)  

# plot the samples projected onto the first two components of the PLS-DA subspace
plotIndiv(Ak18.splsda , comp = 1:2, 
          group = Clr.Aken.18@sam_data$Treatment, ind.names = FALSE,  # colour points by class
          ellipse = TRUE, # include 95% confidence ellipse for each class
          legend = TRUE, title = '(a) PLSDA with confidence ellipses')

# use the max.dist measure to form decision boundaries between classes based on PLS-DA data
background = background.predict(Ak18.splsda, comp.predicted=2, dist = "max.dist")

plotIndiv(Ak18.splsda, comp = 1:2,
          group = Clr.Aken.18@sam_data$Treatment, ind.names = FALSE, # colour points by class
          background = background, # include prediction background for each class
          legend = TRUE, title = " (b) PLSDA with prediction background")

# undergo performance evaluation in order to tune the number of components to use
perf.Ak18.srbct <- perf(Ak18.splsda, validation = "Mfold", 
                        folds = 5, nrepeat = 10, # use repeated cross-validation
                        progressBar = FALSE, auc = TRUE) # include AUC values

# plot the outcome of performance evaluation across all ten components
plot(perf.Ak18.srbct, col = color.mixo(5:7), sd = TRUE,
     legend.position = "horizontal")

perf.Ak18.srbct$choice.ncomp # what is the optimal value of components according to perf()

#According to this 6 will be fine

# grid of possible keepX values that will be tested for each component
list.keepX <- c(1:10,  seq(20, 300, 10))

# undergo the tuning process to determine the optimal number of variables
# Can take a few minutes to run depending on the size of the data and number of cpus

tune.Ak18.srbct <- tune.splsda(Ak18X, Ak18Y, ncomp = 6, # calculate for first 6* components
                               validation = 'Mfold',
                               folds = 5, nrepeat = 10, # use repeated cross-validation
                               dist = 'max.dist', # use max.dist measure
                               measure = "BER", # use balanced error rate of dist measure
                               test.keepX = list.keepX,
                               cpus = 2) # allow for paralleliation to decrease runtime

plot(tune.Ak18.srbct, col = color.jet(6)) # plot output of variable number tuning

tune.Ak18.srbct$choice.ncomp$ncomp # what is the optimal value of components according to tune.splsda()

#We have confirmed that 10 is the ideal number of of components for this model

# what are the optimal values of variables according to tune.splsda()
tune.Ak18.srbct$choice.keepX

optimal.ncomp.Ak18 <- tune.Ak18.srbct$choice.ncomp$ncomp
optimal.keepX.Ak18 <- tune.Ak18.srbct$choice.keepX[1:optimal.ncomp.Ak18]

#Final model
# form final model with optimised values for component and variable count
final.splsda.Ak18 <- splsda(Ak18X, Ak18Y, 
                            ncomp = optimal.ncomp.Ak18, 
                            keepX = optimal.keepX.Ak18)
# Sample plots

plotIndiv(final.splsda.Ak18, comp = c(1,6), # plot samples from final model
          group = Clr.Aken.18@sam_data$Treatment, ind.names = FALSE, # colour by class label
          ellipse = TRUE, legend = TRUE, # include 95% confidence ellipse
          title = ' (a) sPLS-DA on SRBCT, comp 1 & 6')

#######################################################
##### REPEAT ALL OF THE ABOVE FOR P. DAEDALEA ####
########################################################

# Subset the phyloseq object so that only 1 species and day is present
Pdae14 <- subset_samples(phy.clean, Species == "P. daedalea" & Age == "14 Days")

### Getting the relative abundances
# Taxa
Pdae14_RA = transform_sample_counts(Pdae14, function(x) x / sum(x) )

# removing all OTUs that are less than 0.001% abundant, play with this number to find a sweet spot for not loosing too much data
Pdae14_RA_no_rare = filter_taxa(Pdae14_RA, function(x) mean(x) > 1e-3, TRUE)

#Transform into a clr 
Clr.Pdae.14 <- microbiome::transform(Pdae14_RA_no_rare, "clr")

# Make an OTU table from a phyloseq object, then transpose the columns and rows, optional-create a data frame 
OTUPdae14 = as(otu_table(Clr.Pdae.14), "matrix")
if(taxa_are_rows(Clr.Pdae.14)) {OTUPdae14 <- t(OTUPdae14)}

# Check samples are in rows
dim(OTUPdae14)

#55 samples 103 ASVs (OTUs)

# Instead of having the OTU labels lets add in Family.Genus instead

OTUs_biplot_Pd14 <- as.data.frame(Clr.Pdae.14@otu_table) %>% 
  t() # mixOmics needs samples and microbes to be reordered, so transposing here
# Check dimensions of data
dim(OTUs_biplot_Pd14)

Pdae14_GS <- left_join(otu_table(Clr.Pdae.14) %>%
                           as.data.frame %>%
                           rownames_to_column("OTU"),
                         tax_table(Clr.Pdae.14) %>%
                           as.data.frame %>%
                           rownames_to_column("OTU")) %>%
  unite(taxonomy, c(Family, Genus), sep = "; ") # Adding Taxonomy info


## Joining, by = "OTU"
Pdae14_GS <- Pdae14_GS %>% 
  dplyr::select("OTU", "taxonomy")
# Merging with the OTUs_biplot object
OTUs_Pdae14_GS <- left_join(t(OTUs_biplot_Pd14) %>% 
                                as.data.frame() %>% 
                                rownames_to_column("OTU"),
                              Pdae14_GS) %>% 
  unite(Annotations, c(OTU, taxonomy), sep = "_") %>% 
  column_to_rownames("Annotations") %>%  # moving this as row posing back into the right format
  t() # trans

# Create your 'X and Y' variables for PLS-DA

Pd14X <- OTUs_Pdae14_GS

Pd14Y <- Clr.Pdae.14@sam_data$Treatment

### sPLS-Da ###
# Run the method with no development just to get an idea of what the dataset roughly looks like in this form
result.plsda.Pdae.14 <- plsda(Pd14X, Pd14Y)

# Plot the
plotIndiv(result.plsda.Pdae.14, group=Clr.Pdae.14@sam_data$Treatment, ellipse=TRUE) # plot the samples


# Initial analysis 
# Preliminary analysis with PCA, this should help us determine where the major sources of variation is coming from 
# start with ncomp = 10 can adjust as needed **
pca.Pd14 = pca(Pd14X, ncomp = 6, center = TRUE, scale = TRUE)
plot(pca.Pd14)

# Plot
plotIndiv(pca.Pd14, group = Clr.Pdae.14@sam_data$Treatment, ind.names = FALSE, 
          legend = TRUE, title = 'PCA on A. kenti Day 13 data, comp 1 - 2') # onto the PCA subspace

# Initial sPLS-DA model
# set ncomp to 10 for performance assessment later, change as needed****
Pd14.splsda <- splsda(Pd14X, Pd14Y, ncomp = 6)  

# plot the samples projected onto the first two components of the PLS-DA subspace
plotIndiv(Pd14.splsda , comp = 1:2, 
          group = Clr.Pdae.14@sam_data$Treatment, ind.names = FALSE,  # colour points by class
          ellipse = TRUE, # include 95% confidence ellipse for each class
          legend = TRUE, title = '(a) PLSDA with confidence ellipses')

# use the max.dist measure to form decision boundaries between classes based on PLS-DA data
background = background.predict(Pd14.splsda, comp.predicted=2, dist = "max.dist")

plotIndiv(Pd14.splsda, comp = 1:2,
          group = Clr.Pdae.14@sam_data$Treatment, ind.names = FALSE, # colour points by class
          background = background, # include prediction background for each class
          legend = TRUE, title = " (b) PLSDA with prediction background")

# undergo performance evaluation in order to tune the number of components to use
perf.Pd14.srbct <- perf(Pd14.splsda, validation = "Mfold", 
                        folds = 5, nrepeat = 10, # use repeated cross-validation
                        progressBar = FALSE, auc = TRUE) # include AUC values

# plot the outcome of performance evaluation across all ten components
plot(perf.Pd14.srbct, col = color.mixo(5:7), sd = TRUE,
     legend.position = "horizontal")

perf.Pd14.srbct$choice.ncomp # what is the optimal value of components according to perf()

#6 will be fine 

# grid of possible keepX values that will be tested for each component
list.keepX <- c(1:10,  seq(20, 300, 10))

# undergo the tuning process to determine the optimal number of variables
# Can take a few minutes to run depending on the size of the data and number of cpus

tune.Pd14.srbct <- tune.splsda(Pd14X, Pd14Y, ncomp = 6, # calculate for first 10* components
                               validation = 'Mfold',
                               folds = 5, nrepeat = 10, # use repeated cross-validation
                               dist = 'max.dist', # use max.dist measure
                               measure = "BER", # use balanced error rate of dist measure
                               test.keepX = list.keepX,
                               cpus = 2) # allow for paralleliation to decrease runtime

plot(tune.Pd14.srbct, col = color.jet(6)) # plot output of variable number tuning

tune.Pd14.srbct$choice.ncomp$ncomp # what is the optimal value of components according to tune.splsda()

#We have confirmed that 10 is the ideal number of of components for this model

# what are the optimal values of variables according to tune.splsda()
tune.Pd14.srbct$choice.keepX

optimal.ncomp.Pd14 <- tune.Pd14.srbct$choice.ncomp$ncomp
optimal.keepX.Pd14 <- tune.Pd14.srbct$choice.keepX[1:optimal.ncomp.Pd14]

#Final model
# form final model with optimised values for component and variable count
final.splsda.Pd14 <- splsda(Pd14X, Pd14Y, 
                            ncomp = optimal.ncomp.Pd14, 
                            keepX = optimal.keepX.Pd14)
# Sample plots

plotIndiv(final.splsda.Pd14, comp = c(1,6), # plot samples from final model
          group = Clr.Pdae.14@sam_data$Treatment, ind.names = FALSE, # colour by class label
          ellipse = TRUE, legend = TRUE, # include 95% confidence ellipse
          title = ' (a) sPLS-DA on SRBCT, comp 1 & 6')