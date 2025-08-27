### sPLS-DA analysis on spawning 2022 amplicon data #####

#Load in Spawning 2022 global environment with your phyloseq object inside 

#Load libraries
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
library(LaCroixColoR)
library(unikn)

#http://mixomics.org/case-studies/splsda-srbct-case-study/
#http://mixomics.org/methods/spls-da/
##file:///C:/Users/calla/Downloads/Code_for_Terzin_et_al_Microbial_Function_Outperforms_Taxonomy_in_Inferring_
#Water_Chemistry_across_the_Great_Barrier_Reef.html#Principal_Components_Analysis_(PCA)_-_What_are_the_main_clustering_
#patterns_between_our_reefs_based_on_physico-chemical_data9

# Example of the code run 

# Subset the clean phyloseq object so that only 1 part of the experiment is present 
Ak_Delivery <- subset_samples(phy.clean, Experiment == "Delivery" & TimePoint == "Day 18" & SampleType == "Coral")

### Getting the relative abundances
# Taxa
Ak_Delivery_RA = transform_sample_counts(Ak_Delivery, function(x) x / sum(x) )

# removing all OTUs that are less than 0.001% abundant, play with this number to find a sweet spot for not loosing too much data
Ak_Delivery_RA_no_rare = filter_taxa(Ak_Delivery_RA, function(x) mean(x) > 1e-3, TRUE)

#Transform into a clr 
Clr.Ak.Delivery <- microbiome::transform(Ak_Delivery_RA_no_rare, "clr")

# Make an OTU table from a phyloseq object, then transpose the columns and rows, optional-create a data frame 
OTUAkenDelivery = as(otu_table(Clr.Ak.Delivery), "matrix")
if(taxa_are_rows(Clr.Ak.Delivery)) {OTUAkenDelivery <- t(OTUAkenDelivery)}

# Check samples are in rows
dim(OTUAkenDelivery)

#24 samples 147 ASVs (OTUs)

# Instead of having the OTU labels lets add in Family.Genus instead

OTUs_biplot_Ak_Delivery <- as.data.frame(Clr.Ak.Delivery@otu_table) %>% 
  t() # mixOmics needs samples and microbes to be reordered, so transposing here
# Check dimensions of data
dim(OTUs_biplot_Ak_Delivery)

Ak_Delivery_GS <- left_join(otu_table(Clr.Ak.Delivery) %>%
                           as.data.frame %>%
                           rownames_to_column("OTU"),
                         tax_table(Clr.Ak.Delivery) %>%
                           as.data.frame %>%
                           rownames_to_column("OTU")) %>%
  unite(taxonomy, c(Family, Genus), sep = "; ") # Adding Taxonomy info


## Joining, by = "OTU"
Ak_Delivery_GS <- Ak_Delivery_GS %>% 
  dplyr::select("OTU", "taxonomy")
# Merging with the OTUs_biplot object
OTUs_Ak_Delivery_GS <- left_join(t(OTUs_biplot_Ak_Delivery) %>% 
                                as.data.frame() %>% 
                                rownames_to_column("OTU"),
                              Ak_Delivery_GS) %>% 
  unite(Annotations, c(OTU, taxonomy), sep = "_") %>% 
  column_to_rownames("Annotations") %>%  # moving this as row posing back into the right format
  t() # trans

# Create your 'X and Y' variables for PLS-DA

AkDeliveryX <- OTUs_Ak_Delivery_GS

AkDeliveryY <- Clr.Ak.Delivery@sam_data$Treatment

### sPLS-Da ###
# Run the method with no development just to get an idea of what the dataset roughly looks like in this form
result.plsda.Ak.Delivery <- plsda(AkDeliveryX, AkDeliveryY)

#Plot
plotIndiv(result.plsda.Ak.Delivery, group=Clr.Ak.Delivery@sam_data$Treatment, ellipse=TRUE) # plot the samples

# Initial analysis 
# Preliminary analysis with PCA, this should help us determine where the major sources of variation is coming from 
# start with ncomp = 10 can adjust as needed **
pca.AkDelivery = pca(AkDeliveryX, ncomp = 5, center = TRUE, scale = TRUE)
plot(pca.AkDelivery)

# Plot
plotIndiv(pca.AkDelivery, group = Clr.Ak.Delivery@sam_data$Treatment, ind.names = FALSE, 
          legend = TRUE, title = 'PCA of Delivery exp on Day 18 data, comp 1 - 2') # onto the PCA subspace
# Initial sPLS-DA model
# set ncomp to 10 for performance assessment later, change as needed****
AkDelivery.splsda <- splsda(AkDeliveryX, AkDeliveryY, ncomp = 5)  

# plot the samples projected onto the first two components of the PLS-DA subspace
plotIndiv(AkDelivery.splsda , comp = 1:2, 
          group = Clr.Ak.Delivery@sam_data$Treatment, ind.names = FALSE,  # colour points by class
          ellipse = TRUE, # include 95% confidence ellipse for each class
          legend = TRUE, title = '(a) PLSDA with confidence ellipses')

# use the max.dist measure to form decision boundaries between classes based on PLS-DA data
background = background.predict(AkDelivery.splsda, comp.predicted=2, dist = "max.dist")

plotIndiv(AkDelivery.splsda, comp = 1:2,
          group = Clr.Ak.Delivery@sam_data$Treatment, ind.names = FALSE, # colour points by class
          background = background, # include prediction background for each class
          legend = TRUE, title = " (b) PLSDA with prediction background")

# undergo performance evaluation in order to tune the number of components to use
perf.AkDelivery.srbct <- perf(AkDelivery.splsda, validation = "Mfold", 
                        folds = 5, nrepeat = 10, # use repeated cross-validation
                        progressBar = FALSE, auc = TRUE) # include AUC values

# plot the outcome of performance evaluation across all ten components
plot(perf.AkDelivery.srbct, col = color.mixo(5:7), sd = TRUE,
     legend.position = "horizontal")

perf.AkDelivery.srbct$choice.ncomp # what is the optimal value of components according to perf()

#According to this 9? is the optimal number of components

# grid of possible keepX values that will be tested for each component
list.keepX <- c(1:10,  seq(20, 300, 10))

tune.AkDelivery.srbct <- tune.splsda(AkDeliveryX, AkDeliveryY, ncomp = 5, # calculate for first 10* components
                               validation = 'Mfold',
                               folds = 5, nrepeat = 10, # use repeated cross-validation
                               dist = 'max.dist', # use max.dist measure
                               measure = "BER", # use balanced error rate of dist measure
                               test.keepX = list.keepX,
                               cpus = 2) # allow for paralleliation to decrease runtime

plot(tune.AkDelivery.srbct, col = color.jet(5)) # plot output of variable number tuning

tune.AkDelivery.srbct$choice.ncomp$ncomp # what is the optimal value of components according to tune.splsda()

# This says 2 ?

tune.AkDelivery.srbct$choice.keepX

optimal.ncomp.AkDelivery <- tune.AkDelivery.srbct$choice.ncomp$ncomp
optimal.keepX.AkDelivery <- tune.AkDelivery.srbct$choice.keepX[1:optimal.ncomp.AkDelivery]

#Final model
# form final model with optimised values for component and variable count
final.splsda.AkDelivery <- splsda(AkDeliveryX, AkDeliveryY, 
                            ncomp = optimal.ncomp.AkDelivery, 
                            keepX = optimal.keepX.AkDelivery)

plotIndiv(final.splsda.AkDelivery, comp = c(1,2), # plot samples from final model
          group = Clr.Ak.Delivery@sam_data$Treatment, ind.names = FALSE, # colour by class label
          ellipse = TRUE, legend = TRUE, # include 95% confidence ellipse
          title = ' (a) sPLS-DA on SRBCT, comp 1 & 2')

pca.AkDelivery.finalplot <- plotIndiv(pca.AkDelivery,
                                group = Clr.Ak.Delivery@sam_data$Treatment,
                                title = 'PCA | Delivery Day 18- Treatments',
                                legend = T,
                                ellipse = TRUE,
                                #ind.names = F,
                                legend.title = 'Treatment')
## Another example

########## Heat stress Day 21 only ############

Heat.21 <- subset_samples(phy.clean, 
                       SampleType == "Coral" & 
                         TimePoint == "Day 21") 

### Getting the relative abundances
# Taxa
Heat.21_RA = transform_sample_counts(Heat.21, function(x) x / sum(x) )

# removing all OTUs that are less than 0.001% abundant, play with this number to find a sweet spot for not loosing too much data
Heat.21_RA_no_rare = filter_taxa(Heat.21_RA, function(x) mean(x) > 1e-3, TRUE)

#Transform into a clr 
Clr.Heat.21 <- microbiome::transform(Heat.21_RA_no_rare, "clr")

# Make an OTU table from a phyloseq object, then transpose the columns and rows, optional-create a data frame 
OTUHeat.21 = as(otu_table(Clr.Heat.21), "matrix")
if(taxa_are_rows(Clr.Heat.21)) {OTUHeat.21 <- t(OTUHeat.21)}

# Check samples are in rows
dim(OTUHeat.21)

#36 samples 139 ASVs (OTUs)

# Instead of having the OTU labels lets add in Family.Genus instead

OTUs_biplot_Heat.21 <- as.data.frame(Clr.Heat.21@otu_table) %>% 
  t() # mixOmics needs samples and microbes to be reordered, so transposing here
# Check dimensions of data
dim(OTUs_biplot_Heat.21)

Heat.21_GS <- left_join(otu_table(Clr.Heat.21) %>%
                             as.data.frame %>%
                             rownames_to_column("OTU"),
                           tax_table(Clr.Heat.21) %>%
                             as.data.frame %>%
                             rownames_to_column("OTU")) %>%
  unite(taxonomy, c(Family, Genus), sep = "; ") # Adding Taxonomy info


## Joining, by = "OTU"
Heat.21_GS <- Heat.21_GS %>% 
  dplyr::select("OTU", "taxonomy")
# Merging with the OTUs_biplot object
OTUs_Heat.21_GS <- left_join(t(OTUs_biplot_Heat.21) %>% 
                                  as.data.frame() %>% 
                                  rownames_to_column("OTU"),
                                Heat.21_GS) %>% 
  unite(Annotations, c(OTU, taxonomy), sep = "_") %>% 
  column_to_rownames("Annotations") %>%  # moving this as row posing back into the right format
  t() # trans

# Create your 'X and Y' variables for PLS-DA

Heat.21X <- OTUs_Heat.21_GS

Heat.21Y <- Clr.Heat.21@sam_data$Treatment

# Initial analysis 
# Preliminary analysis with PCA, this should help us determine where the major sources of variation is coming from 
# start with ncomp = 10 can adjust as needed **
pca.Heat.21 = pca(Heat.21X, ncomp = 4, center = TRUE, scale = TRUE)
plot(pca.Heat.21)

pca.Heat.21.finalplot <- plotIndiv(pca.Heat.21,
                               group = Clr.Heat.21@sam_data$Treatment,
                               title = 'PCA | Heat.21 Day 18- Treatments',
                               legend = T,
                               ellipse = TRUE,
                               #ind.names = F,
                               legend.title = 'Treatment')
pca.Heat.21.finalplot

# Make a biplot with arrows and key taxa driving the changes 
