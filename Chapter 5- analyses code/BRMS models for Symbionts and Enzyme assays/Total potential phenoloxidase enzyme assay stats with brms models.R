### Enzyme assays for Total potential phenoloxidase (tpPO) with base substrates Dopamine and LDOPA ###

### All data was normalised to total protein content 

#Modeling our Protein Data from Spawning 2022 experiment ##########
#Bayesian modeling through the package brms

#Load Libraries
library(readxl)
library(brms)
library(tidyverse)
library(posterior)
library(emmeans)
library(HDInterval)
library(tidybayes)
library(cmdstanr)

#### Dopamine base substate on Day 18 ###

#Read in excel sheet

#Subset the data to just be day 18 

Delivery18 <- subset(Protein, Day == "Day18")

########### Building a model with brms ##############

### Before beginning do the following ####
### To download and install the packages and correctly install and configure the required packages
# follow this link to Murrays help pages, https://pcinereus.github.io/SUYRs_documents/005_setup.html#installing-stan-for-bayesian-modelling

############# Step 1 ##############
# Visualize the data and what if any transformation will be needed to have a model
# better predict your data 

#Use ggplot to quickly plot your data and view if you have a normal distribution or not

Delivery18 |> ggplot(aes(x=tpPO_Dopamine)) +
  geom_histogram()

#In the case of the tpPO_Dopamine data, the second peak (the outlier at 0.8) will be very difficult for a model to predict as it is an outlier
#However our best bet in this case is to use a Gamma distribution, as such we have to use link = log

############# Step 2 ##########
#Write your formula that will be used in the model

# form stands for formula
#Sample is the 'group' or 'varying effect'

form <- bf(tpPO_Dopamine ~ Treatment + (1|Sample),
           family=Gamma(link="log")
)

#More detailed explanation of the formula:
#bf(): This function from the brms package specifies the Bayesian model formula. It takes both the formula (relationship between the outcome and predictors) and model family parameters.
#tpPO_Dopamine ~ Treatment + (1 | Sample): This is the model formula
#tpPO_Dopamine: The response variable (dopamine levels) that the model aims to predict.
#Treatment: A fixed effect predictor variable, indicating that dopamine levels may vary depending on the treatment applied.
#(1 | Sample): This specifies a random intercept for each level of Sample, allowing the model to account for individual variability in tpPO_Dopamine due to differences across samples. This helps capture correlations within each Sample by allowing each sample to have its own baseline level.
#family = Gamma(link = "log"): Specifies the distribution and link function for the response variable.
#link = "log": Uses a log link function, which relates the linear predictor (i.e., the linear combination of predictors) to the mean of the Gamma-distributed outcome, ensuring that predictions remain positive.

############ Step 3 ####################
#Determining your priors
#The priors it will default to will be too wide and will lead to nonsense answers -Murray
#There we set and adjust them ourselves
#To do this we can use the next bit of code to summarise the Mean, SD, Median, and MAD

Delivery18 |> 
  group_by(Treatment) |> 
  summarise(Mean = mean(log(tpPO_Dopamine)),
            SD = sd(log(tpPO_Dopamine)),
            Median = median(log(tpPO_Dopamine)),
            MAD = mad(log(tpPO_Dopamine)))

# For this data a tibble: 4 x 5 is created 
# There are four priors we need to create ranges for: Intercept, Class, S.D, and Shape
# To determine a central value for the 'Intercept' prior, we look examine the Mean and the MAD to get rough estimates, in this case (-1, 1) is more than sufficient to describe this dataset
# To estimate th expected effect size for prior class = 'b', we compare the Mean values of the treatments (e.g., Diet,etc) to the Control (e.g., Diet treatment mean is -1.35, which is lower than the Ctrl mean of -0.913, 
# giving and approx effect size of -0.437). Do these comparisons of treatment mean to control mean to guide the central tendency of your prior for each treatment's slope coefficient 
# Additionally we need to consider the standard deviations (S.D) across treatment groups. In our case they range from 0.177 to 0.663, thus a prior S.D would be around 0.5 which would allow for some flexibility without being overly diffuse
# We can then set the prior for class = 'b' based on these observed differences. For a balanced approach we can use the range of 0, 0.5
# To better predict random effects (such as our long tail in the data because of the outlier) we add the student_t prior which is applied to parameters with class = "SD". 
# According to Murray 3 degrees of freedom (the first value in the student_t range) is almost always a good choice for these models/types of data
# The center number in the student_t range indicates that we have no initial expectation of variability, with a standard deviation of 1 (last number in the range. This allows the model to freely estimate the variability of random effects
# we also add in the lb = 0  (lower bound) as we do not expect any values to be negative in this dataset
# Because we are using a gamma distribution we also have to add in shape priors. This provides flexibility for modeling positive-skewed data.
# I cannot remember or figure out why Murray chose 0.01, 0.01.... but that's what he put for this dataset

# These priors collectively help regularize the model by incorporating reasonable assumptions about parameter ranges while allowing sufficient flexibility for the data to influence estimates. 

priors <- prior(normal(-1, 1), class="Intercept") +
  prior(normal(0, 0.5), class="b") +
  prior(student_t(3, 0, 1), class="sd", lb=0) +
  prior(gamma(0.01 , 0.01), class="shape")

############### Step 4 ###############
#Build a model and only run the priors to check that your ranges are within reason and do not predict your data
# This should take roughly 45 seconds to run 
# The below model is a fairly standard one Murray uses for modeling ecological data, and most of the components can be adjusted to build a better predictive model

mod <- brm(form,
          data=Delivery18,
          prior=priors,
          sample_prior = "only", 
          iter=5000,
          warmup=1000,
          chains=3, cores=3,
          thin=2,
           control=list(adapt_delta=0.99),
           backend="cmdstanr"
)

# Once your model has finished running we need to check the conditional effects

conditional_effects(mod) |> plot(points=TRUE)

# The conditional effects plot shows the relationship between each predictor and the response variable (tpPO_Dopamine), based solely on the priors we specified.
# Keeping in mind this based entirely off the predictors without any influence from the actual data!!! 
# The vertical error bars represent the priors credible intervals with 95% confidence for the predicted tpPO_Dopamine values in each treatment group based on priors
# These intervals show a range of values priors consider plausible for each treatment. In this exact case the intervals are quite wide.
# This indicates that the priors might be too wide
# The points (observed data) within each treatment represent the actual data points from Delivery18.

# This result tells us we need to adjust the model, one easy way to do this is to increase the 'thin'
# Murray suggested going from 2 to 5
# The thin argument specifies thinning the MCMC (Markov Chain Monte Carlo) samples. This tells it so sample every nth sample, in our case going from every 2nd to every 5th. 
# Note: changing sample_priors = "yes" increased the run time significantly. Plan for a few mins for the model to run. 

mod.1 <- brm(form,
           data=Delivery18,
           prior=priors,
           sample_prior = "yes",
           iter=5000,
           warmup=1000,
           chains=3, cores=3,
           thin=5,
           control=list(adapt_delta=0.99),
                        backend="cmdstanr"
                  
)

conditional_effects(mod.1) |> plot(points=TRUE)

# By changing the thin argument we have eliminated the overly wide estimates from the priors and it fits the data much better!

############## Step 5 ###########################
## Checking chain mixing and convergence

rstan::stan_trace(mod.1$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.1$fit) # With stan_ac we look for the second plotted value to be below 0.25. In this case it is not so we need to fix something to get that second value lower. I am unsure what he changes to get that value lower... 
rstan::stan_ess(mod.1$fit) # Well within reason for this dataset
rstan::stan_rhat(mod.1$fit) # rhat values should be > 1.01, and generally close to 1. According to this plot the model is fine in terms of rhat value

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.1, type="dens_overlay", ndraws=100) # This looks really good considering a model will always struggle to capture the second peak which is an outlier


mod.1 |> summary()

############# Step 7 #################################
# Assessing significance by extracting the posterior samples, transforming parameters back to the appropriate scale (currently in log form),
# and summarizes them with statistics that includes Median values, HDI intervals for credible ranges, and proportions

mod.1 |> 
  as_draws_df() |> 
  mutate(across(starts_with("b_"), exp)) |> 
  summarise_draws(median, HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1))

# This code produces a tibble 25 x 6 chart
# The code explanation is as follows
# as_draws_df() Converts the output of mod.1 (which is an object of class brmsfit) into a data frame of posterior draws. This makes it easier to manipulate and analyze individual parameter draws from the model.
# The resulting data frame contains samples (or "draws") of each parameter from the posterior distribution.
# mutate(across(starts_with("b_"), exp)): mutate() is used to create new or transformed columns in the data frame of draws.
# cross(starts_with("b_"), exp) applies the exp function to all columns that start with "b_". In a brms model, b_ usually denotes fixed-effect coefficients.
# exp: Applying exp to these coefficients is common when working with log-transformed variables or models with a log link (like a Gamma model), transforming them back to the original scale for interpretation.
# summarise_draws(median, HDInterval::hdi, Pg = ~ mean(.x > 1), Pl = ~ mean(.x < 1)): summarise_draws() provides summaries of the posterior draws for each parameter.
# median: Calculates the median of each parameter's posterior distribution, providing a central tendency measure.
# HDInterval::hdi: Calculates the highest density interval (HDI) for each parameter, using the hdi function from the HDInterval package. The HDI represents the range within which the parameter’s value lies with high probability (often 95%).
# Pg = ~ mean(.x > 1): Computes the proportion of posterior draws for each parameter that are greater than 1. This can be useful to understand how likely it is that the parameter is greater than 1, based on the posterior.
# Pl = ~ mean(.x < 1): Similarly, this calculates the proportion of posterior draws for each parameter that are less than 1, helping interpret the likelihood that the parameter is less than 1.

# NOTE in output from the above model only lines 1-4 tell us anything of value, ignore the remaining lines of the table

#This allows us to make treatment comparisons to controls, however it does not allow us to make comparisons between treatments 


############# Step 8 ##########################
#Making comparisons between treatment groups 

mod.1 |> emmeans(~Treatment, type="response")

# This produces a small table that allows for comparisons between the treatment groups manually
# The code explanation is as follows-
# emmeans(~Treatment): This part specifies that you want to estimate marginal means for each level of Treatment.
# Marginal means (or estimated marginal means) are the predicted means for each level of a factor (here, Treatment), averaged over the other variables in the model. This helps you see the effect of Treatment on tpPO_Dopamine while holding other variables constant.
# type = "response": Specifies that the results should be on the response scale rather than the link scale. In models with a transformation or link function (like a log link in a Gamma family), setting type = "response" back-transforms the estimates to the original scale of the outcome variable (tpPO_Dopamine). This makes the marginal means interpretable in the context of the original measurement units.

########### Step 9 ########################
# Visualising the model output 

#Murray couldn't get this plot to work correctly but you should be able to visualize the lack of significance the model shows

mod.1 |> emmeans(~Treatment, type="response") |> 
  gather_emmeans_draws() |> 
  as.data.frame() |>
  ungroup() |> 
  ggplot(aes(x=.value, group=Treatment)) + 
  geom_density()
ggplot(aes(y=as.character(Treatment), x=.value)) +
  geom_slab(colour="red", thickness=1)

############# Step 10 ##################
# Producing the final table with pairwise comparisons based on the estimated marginal means (EMMs) for Treatment in mod.1


mod.1 |> emmeans(~Treatment) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  mutate(.value=exp(.value)) |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)
  )

# mod.1 is the properly fitted model

###### Step 11 #####################
# Interpreting the model output

# The code in previous step produces a tibble table
# We are mainly looking at the Pg and Pl. If Pg is close to 1 it suggests very strong evidence that the first variable in the comparison is different from the second variable
# If Pl is close to 1 it suggests that the difference is likely less than 1
# e.g., Control-Diet Pg is 0.811 which we would consider weak evidence for a true difference based on treatment
# In this model output we see that none of the Pg values are in the 90-100% confidence range so we can conclude that treatment does not have an effect on tpPO_Dopamine concentrations on Day 18. 


# Murray said he treats 80-89% as weak evidence, 90-95% as good evidence and
# > 95% as strong evidence for a difference in the data, in this instance for treatment effect

### Dopamine on days 178, 21, 27 ####

############# Step 1 ##############
# Visualize the data and what if any transformation will be needed to have a model
# better predict your data 

#Use ggplot to quickly plot your data and view if you have a normal distribution or not

Protein |> ggplot(aes(x=tpPO_Dopamine)) +
  geom_histogram()

#Explore your data to a, find errors, b to create a better model off the bat 
Protein |> ggplot(aes(y = tpPO_Dopamine, x = Treatment, color=Temperature)) +
  geom_point() + 
  facet_grid(~Day)

Protein |> ggplot(aes(y = tpPO_Dopamine, x = Day, color=Temperature)) +
  geom_point() + 
  geom_line(aes(group=paste(Sample,Replicate))) +
  facet_grid(~Treatment)

#Build your formula so that we account for interactions, do so by adding * not + between variables
#The data is right skewed and does not include any censored data,
#Try a gamma log distribution as a starting point

form <- bf(tpPO_Dopamine ~ Treatment * Day * Temperature + (1 | Sample),
           family=Gamma(link="log")
)


############ Step 3 ####################
#Determining your priors

Protein |> 
  group_by(Treatment,Day,Temperature) |> 
  summarise(Mean = mean(log(tpPO_Dopamine)),
            SD = sd(log(tpPO_Dopamine)),
            Median = median(log(tpPO_Dopamine)),
            MAD = mad(log(tpPO_Dopamine)))

priors <- prior(normal(-1, 0.7), class="Intercept") +
  prior(normal(0, 0.5), class="b") +
  prior(student_t(3, 0, 0.7), class="sd", lb=0) +
  prior(gamma(2 , 0.5), class="shape")

############### Step 4 ###############
#Build a model and ONLY run the priors to check that your ranges are within reason and do not predict your data

mod <- brm(form,
           data=Protein,
           prior=priors,
           sample_prior = "only", #Note that by putting "only" this will only produce a model based on your priors, as expected at this stage, but that is also the default so you must specify otherwise most of the time  
           iter=5000,
           warmup=1000,
           chains=3, cores=3,
           thin=5,
           control=list(adapt_delta=0.99),
           backend="cmdstanr"
)

# Once your model has finished running we need to check the conditional effects

conditional_effects(mod) |> plot(points=TRUE, ask=FALSE)

#Now run it with sample_priors as a yes

mod.1 <- brm(form,
             data=Protein,
             prior=priors,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=5,
             control=list(adapt_delta=0.99),
             backend="cmdstanr"
)

conditional_effects(mod.1) |> plot(points=TRUE, ask=FALSE)

############## Step 5 ###########################
## Checking chain mixing and convergence

rstan::stan_trace(mod.1$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.1$fit) # With stan_ac we look for the second plotted value to be below 0.25. In this case it is not so we need to fix something to get that second value lower. I am unsure what he changes to get that value lower... 
rstan::stan_ess(mod.1$fit) # Well within reason for this dataset
rstan::stan_rhat(mod.1$fit)

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.1, type="dens_overlay", ndraws=100) 

#This looks really good, unlikely to get better than this.

mod.1 |> summary()

############# Step 7 #################################
# Assessing significance by extracting the posterior samples, transforming parameters back to the appropriate scale (currently in log form),
# and summarizes them with statistics that includes Median values, HDI intervals for credible ranges, and proportions

mod.1 |> 
  as_draws_df() |> 
  mutate(across(starts_with("b_"), exp)) |> 
  summarise_draws(median, HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)) |> 
  as.data.frame()

# Here we scroll down the data frame list to find the three-way interactions, if the Pg - Pl is 0, 1 then we have no three way interactions to worry about
# and can proceed to step 8, if there are interactions see the Additional notes at the bottom of the script.

############# Step 8 ##########################
#Making comparisons between treatment groups 

mod.1 |> emmeans(~Treatment, type="response")


############# Step 9 ##################
# Producing the final table with pairwise comparisons based on the estimated marginal means (EMMs) for Treatment in mod.1


mod.1 |> emmeans(~Treatment) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  mutate(.value=exp(.value)) |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)
  )


######### Additional notes ################


### This is what you do if you have an interaction, can do a three way interaction but that would be hard to interpret
mod.1 |> emmeans(~Treatment|Day) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  mutate(.value=exp(.value)) |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)
  )

Protein |> filter(Day=="Day18", Temperature=="27.5C") |> 
  droplevels() |> 
  ggplot(aes(y=tpPO_Dopamine, x=Treatment)) +
  geom_point()

#### LDOPA base substrate Day 18 ###

#Subset the data to just be day 18 

Delivery18 <- subset(Protein, Day == "Day18")

########### Building a model with brms ##############

############# Step 1 ##############
# Visualize the data and what if any transformation will be needed to have a model
# better predict your data 

#Use ggplot to quickly plot your data and view if you have a normal distribution or not

Delivery18 |> ggplot(aes(x=tpPO_LDOPA)) +
  geom_histogram()

Delivery18 |> ggplot(aes(x=Treatment, y= tpPO_LDOPA)) + geom_boxplot()
#Check your spread to see if the treatments have very different spread

# The main issue here is one negative values in the dataset
# To address this we introduce the variable "Censor" and change the negative values to a very small number
# In the censor column we added -1 and 0, only the two changed values will have -1 in their associated censor column
# Telling R that the value has been censored allows for you to say this number is less than what is there but we don't know what
# Murray recommend this method of adding in censor values

# I had it as TRUE/FALSE but it needs to be in -1,0 format 

# Can use the code below or fix it by hand

#Delivery18$Censored <- ifelse(Delivery18$Censored, -1, 0)


############# Step 2 ##########
#Write your formula that will be used in the model
# Include the argument cens to account for the one value that isn't a real value 
# A gamma distrubution should work as we now have all positive value data and a far right outlier to account for 

#The Gamme distribution does not do a good job at predicting the data try another distribution 
#form <- bf(tpPO_LDOPA | cens(Censored) ~ Treatment + (1|Sample),
           family=Gamma(link="log")
)
#Try a student-T distrubtuion

form <- bf(tpPO_LDOPA | cens(Censored) ~ Treatment + (1|Sample),
           family = student())


############ Step 3 ####################
#Determining your priors


Delivery18 |> 
  group_by(Treatment) |> 
  summarise(Mean = mean(log(tpPO_LDOPA)),
            SD = sd(log(tpPO_LDOPA)),
            Median = median(log(tpPO_LDOPA)),
            MAD = mad(log(tpPO_LDOPA)))

priors <- prior(normal(-2, 1), class = "Intercept") +
  prior(normal(-1.75, 1.5), class = "b") +
  prior(student_t(3, 0, 1.5), class = "sd", lb = 0) +
  prior(gamma(2, 1), class = "sigma") +   # Adjusted sigma prior
  prior(gamma(2, 0.1), class = "nu") # heavier-tailed nu



############### Step 4 ###############
#Build a model and only run the priors to check that your ranges are within reason and do not predict your data
# This should take roughly 45 seconds to run 
# The below model is a fairly standard one Murray uses for modeling ecological data, and most of the components can be adjusted to build a better predictive model

#The below model was run with my versions of the priors to achieve a good prediction based on priors ONLY

mod <- brm(form,
           data=Delivery18,
           prior=priors,
           sample_prior = "only", #Note that by putting "only" this will only produce a model based on your priors, as expected at this stage, but that is also the default so you must specify otherwise most of the time  
           iter=5000,
           warmup=1000,
           chains=3, cores=3,
           thin=3,
           control=list(adapt_delta=0.99),
           backend="cmdstanr"
)

# Once your model has finished running we need to check the conditional effects

conditional_effects(mod) |> plot(points=TRUE)



#Now run it with sample_priors as a yes


mod.1 <- brm(form,
             data=Delivery18,
             prior=priors,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=3,
             control=list(adapt_delta=0.99)
)

conditional_effects(mod.1) |> plot(points=TRUE)

#Maybe all the cores aren't being used and that is why its so slow? 

# By changing the thin argument we have eliminated the overly wide estimates from the priors and it fits the data much better!

############## Step 5 ###########################
## Checking chain mixing and convergence

rstan::stan_trace(mod.1$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.1$fit) # With stan_ac we look for the second plotted value to be below 0.25. In this case it is not so we need to fix something to get that second value lower. I am unsure what he changes to get that value lower... 
rstan::stan_ess(mod.1$fit) # Well within reason for this dataset
rstan::stan_rhat(mod.1$fit) # all values should be close to 1 and not above 1.01*

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.1, type="dens_overlay", ndraws=100) 
mod.1 |> summary()

#Fits better now that the small values arent so small 

############# Step 7 #################################
# Assessing significance by extracting the posterior samples, NO NEED TO BACK TRANSFORM AS WE DID NOT USE LOG TRANSFORMATION
# and summarizes them with statistics that includes Median values, HDI intervals for credible ranges, and proportions

mod.1 |> 
  as_draws_df() |> 
  summarise_draws(median, HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1))

############# Step 8 ##########################
#Making comparisons between treatment groups 

mod.1 |> emmeans(~Treatment, type="response")


############# Step 9 ##################
# Producing the final table with pairwise comparisons based on the estimated marginal means (EMMs) for Treatment in mod.1


mod.1 |> emmeans(~Treatment) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 0), #0 in this case as the data was not transformed
                  Pl = ~ mean(.x < 0)
  )

# In this case, we still use Pg and Pl to interpret the likelihood of differences. For example, if Pg is close to 1,
# it indicates a strong probability that first level is greater than the second. 
# Our data has very little evidence that any of the treatments are significantly different than each other as expectred


#### LDOPA base substrate Days 18, 21, 27 ####

############# Step 1 ##############
# Visualize the data and what if any transformation will be needed to have a model
# better predict your data 

#Use ggplot to quickly plot your data and view if you have a normal distribution or not

Protein |> ggplot(aes(x=tpPO_LDOPA)) +
  geom_histogram()

#Explore your data to a, find errors, b to create a better model off the bat 
Protein |> ggplot(aes(y = tpPO_LDOPA, x = Treatment, color=Temperature)) +
  geom_point() + 
  facet_grid(~Day)

Protein |> ggplot(aes(y = tpPO_LDOPA, x = Day, color=Temperature)) +
  geom_point() + 
  geom_line(aes(group=paste(Sample,Replicate))) +
  facet_grid(~Treatment)

#### We have  two negative values in this data set so we will have to add the censor argument!!!
# If not already done in your raw data change True/False in censor column to -1, 0 
#Protein$Censored <- ifelse(Protein$Censored, -1, 0)

#Model need to account for interactions so add * not +

form <- bf(tpPO_LDOPA | cens(Censored) ~ Treatment * Day * Temperature + (1 | Sample),
           family=Gamma(link="log")
)


############ Step 3 ####################
#Determining your priors

Protein |> 
  group_by(Treatment) |> 
  summarise(Mean = mean(log(tpPO_LDOPA)),
            SD = sd(log(tpPO_LDOPA)),
            Median = median(log(tpPO_LDOPA)),
            MAD = mad(log(tpPO_LDOPA)))

priors <- prior(normal(-2.5, 0.6), class="Intercept") +
  prior(normal(0, 0.5), class="b") +
  prior(student_t(3, 0, 0.5), class="sd", lb=0) +
  prior(gamma(2 , 0.5), class="shape")

############### Step 4 ###############
#Build a model and ONLY run the priors to check that your ranges are within reason and do not predict your data

mod <- brm(form,
           data=Protein,
           prior=priors,
           sample_prior = "only", #Note that by putting "only" this will only produce a model based on your priors, as expected at this stage, but that is also the default so you must specify otherwise most of the time  
           iter=5000,
           warmup=1000,
           chains=3, cores=3,
           thin=5,
           control=list(adapt_delta=0.99),
           backend="cmdstanr"
)

# Once your model has finished running we need to check the conditional effects

conditional_effects(mod) |> plot(points=TRUE, ask=FALSE)

#The above looks pretty good! 

#Now run it with sample_priors as a yes

mod.1 <- brm(form,
             data=Protein,
             prior=priors,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=5,
             control=list(adapt_delta=0.99),
             backend="cmdstanr"
)


conditional_effects(mod.1) |> plot(points=TRUE, ask=FALSE)

# This doesn't look as good as I was expecting based on the priors only output...

############## Step 5 ###########################
## Checking chain mixing and convergence

rstan::stan_trace(mod.1$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.1$fit) # With stan_ac we look for the second plotted value to be below 0.25. In this case it is not so we need to fix something to get that second value lower. I am unsure what he changes to get that value lower... 
rstan::stan_ess(mod.1$fit) # Well within reason for this dataset
rstan::stan_rhat(mod.1$fit)

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.1, type="dens_overlay", ndraws=100) 

#Not terrible but could possibly be better?

mod.1 |> summary()

############# Step 7 #################################
# Assessing significance by extracting the posterior samples, transforming parameters back to the appropriate scale (currently in log form),
# and summarizes them with statistics that includes Median values, HDI intervals for credible ranges, and proportions

mod.1 |> 
  as_draws_df() |> 
  mutate(across(starts_with("b_"), exp)) |> 
  summarise_draws(median, HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)) |> 
  as.data.frame()

### All three-way interactions are extremely close to the 0,1 marks in the Pg and Pl columns inidicating no interactions



############# Step 8 ##########################
#Making comparisons manually between treatment groups 

mod.1 |> emmeans(~Treatment, type="response")


############# Step 9 ##################
# Producing the final table with pairwise comparisons based on the estimated marginal means (EMMs) for Treatment in mod.1


mod.1 |> emmeans(~Treatment) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  mutate(.value=exp(.value)) |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)
  )
