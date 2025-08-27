#####Modeling our Symbiodiniaceae Data from Spawning 2022 Experiment#####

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

#upload excel sheet with raw data 


### Symbiodiniaceae (a.k.a zooxs) modelled on day 18 only

#Subset the data to just be day 18 

Zooxs18 <- subset(Zooxs, Day == "18")

########### Building a model with brms ##############

### Before beginning do the following ####
### To download and install the packages and correctly install and configure the required packages
# follow this link to Murrays help pages, https://pcinereus.github.io/SUYRs_documents/005_setup.html#installing-stan-for-bayesian-modelling

############# Step 1 ##############
# Visualize the data and what if any transformation will be needed to have a model
# better predict your data 

#Use ggplot to quickly plot your data and view if you have a normal distribution or not

Zooxs18 |> ggplot(aes(x=Symbiont_Counts)) +
  geom_histogram()

#Explore your data to a, find errors, b to create a better model off the bat 
Zooxs18 |> ggplot(aes(y = Symbiont_Counts, x = Treatment, color=Treatment)) +
  geom_point() 


############# Step 2 ##########
# Keep the below in mind when determining what type of distribution to use
#Distribution	Use Case
#negbinomial()	Count data with overdispersion
#zero_inflated_negbinomial()	Count data with excess zeros and overdispersion
#gaussian() (log-transformed)	Continuous, positively skewed data
#poisson()	Count data without overdispersion
#hurdle_poisson()	Count data with a hurdle effect
#hurdle_negbinomial()	Count data with a hurdle effect and overdispersion

#Write your formula that will be used in the model

# form stands for formula
#Sample is the 'group' or 'varying effect'

form <- bf(Symbiont_Counts ~ Treatment + (1|Sample_ID),
           family=Gamma(link="log"))

#More detailed explanation of the formula:
#bf(): This function from the brms package specifies the Bayesian model formula. It takes both the formula (relationship between the outcome and predictors) and model family parameters.
#Zooxs ~ Treatment + (1 | Sample): This is the model formula
#Zooxs: The response variable (symbiont counts) that the model aims to predict.
#Treatment: A fixed effect predictor variable, indicating that symbiont counts may vary depending on the treatment applied.
#(1 | Sample): This specifies a random intercept for each level of Sample, allowing the model to account for individual variability in Zooxs due to differences across samples. This helps capture correlations within each Sample by allowing each sample to have its own baseline level.
#family = Gamma(link = "log"): Specifies the distribution and link function for the response variable.
#link = "log": Uses a log link function, which relates the linear predictor (i.e., the linear combination of predictors) to the mean of the Gamma-distributed outcome, ensuring that predictions remain positive.

############ Step 3 ####################
#Determining your priors
#The priors it will default to will be too wide and will lead to nonsense answers -Murray
#Therefore we set and adjust them ourselves
#To do this we can use the next bit of code to summarise the Mean, SD, Median, and MAD

Zooxs18 |> 
  group_by(Treatment) |> 
  summarise(Mean = mean(log(Symbiont_Counts)),
            SD = sd(log(Symbiont_Counts)),
            Median = median(log(Symbiont_Counts)),
            MAD = mad(log(Symbiont_Counts)))

# For this data a tibble: 4 x 5 is created 
# There are four priors we need to create ranges for: Intercept, Class, S.D, and Shape
# To determine a central value for the 'Intercept' prior, we examine the Mean and the MAD to get rough estimates, in this case (0.1, 13) is more than sufficient to describe this dataset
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

priors <- prior(normal(11.6, 0.5), class = "Intercept") +
  prior(normal(0, 1), class = "b") +
  prior(student_t(3, 0, 0.5), class = "sd", lb = 0) +
  prior(gamma(2, 0.1), class = "shape")


############### Step 4 ###############
#Build a model and only run the priors to check that your ranges are within reason and do not predict your data
# This should take roughly 45 seconds to run 
# The below model is a fairly standard one Murray uses for modeling ecological data, and most of the components can be adjusted to build a better predictive model

#The below model was run with my versions of the priors to achieve a good prediction based on priors ONLY

mod <- brm(form,
           data=Zooxs18,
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
             data=Zooxs18,
             prior=priors,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=5,
             control=list(adapt_delta=0.99)
)

conditional_effects(mod.1) |> plot(points=TRUE)

# The model will likely always fail to capture the outlier in the Early treatment so this model with the adjusted priors is sufficient

############## Step 5 ###########################
## Checking chain mixing and convergence

rstan::stan_trace(mod.1$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.1$fit) # With stan_ac we look for the values to be below 0.25. NOTE this machine creates a shadow on the first mark,it's not an issue.
rstan::stan_ess(mod.1$fit) 
rstan::stan_rhat(mod.1$fit) # all values should be close to 1 and not above 1.01*

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.1, type="dens_overlay", ndraws=100) 
mod.1 |> summary()

# It doesn't reflect the actual data super well but I'm not able to find a better fit just yet.

############# Step 7 #################################
# Assessing significance by extracting the posterior samples, transforming parameters back to the appropriate scale (currently in log form),
# and summarizes them with statistics that includes Median values, HDI intervals for credible ranges, and proportions

mod.1 |> 
  as_draws_df() |> 
  mutate(across(starts_with("b_"), exp)) |> 
  summarise_draws(median, HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1))

############# Step 8 ##########################
#Making comparisons between treatment groups 

mod.1 |> emmeans(~Treatment, type="response")

# This produces a small table that allows for comparisons between the treatment groups manually
# The code explanation is as follows-
# emmeans(~Treatment): This part specifies that you want to estimate marginal means for each level of Treatment.
# Marginal means (or estimated marginal means) are the predicted means for each level of a factor (here, Treatment), averaged over the other variables in the model. This helps you see the effect of Treatment on tpPO_Dopamine while holding other variables constant.
# type = "response": Specifies that the results should be on the response scale rather than the link scale. In models with a transformation or link function (like a log link in a Gamma family), setting type = "response" back-transforms the estimates to the original scale of the outcome variable (tpPO_Dopamine). This makes the marginal means interpretable in the context of the original measurement units.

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

###### Step 11 #####################
# Interpreting the model output

# The code in previous step produces a tibble table
# We are mainly looking at the Pg and Pl. If Pg is close to 1 it suggests very strong evidence that the first variable in the comparison is different from the second variable
# If Pl is close to 1 it suggests that the difference is likely less than 1
# e.g., Control-Diet Pg is 0.811 which we would consider weak evidence for a true difference based on treatment
# In this model output we see that none of the Pg values are in the 90-100% confidence range so we can conclude that treatment does not have an effect on tpPO_Dopamine concentrations on Day 18. 


# Murray said he treats 80-89% as weak evidence, 90-95% as good evidence and
# > 95% as strong evidence for a difference in the data, in this instance for treatment effect

####### Producing boxplots to display this dataset ###########

my_col <- c("#077187","#54BFB7","#E68098", "#8E2043")

Treatment_Order <- c("Control", "Early", "Water", "Diet")

Zooxs18$Treatment <- factor(Zooxs18$Treatment, 
                           levels(Zooxs18$Treatment) <- Treatment_Order)

boxplot_Zooxs18 <- ggplot(Zooxs18, aes(x = Treatment, y = Symbiont_Counts, fill = Treatment)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  geom_point(position = position_dodge(width = 0.8), colour = "black") +
  scale_fill_manual(values = my_col) +
  theme_bw(base_size = 16) +
  theme(
    legend.position = "right",
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  )
boxplot_Zooxs18





######### Trying other models to see if I can get better fit #########
###### Try the above but without gamma distribution ####
#Try a student-T distrubtuion

priors1 <- prior(normal(11.6, 0.5), class = "Intercept") +
  prior(normal(0, 0.5), class = "b") +
  prior(student_t(3, 0, 1), class = "sd", lb = 0) +
  prior(gamma(2, 0.5), class = "sigma") +
  prior(gamma(2, 0.2), class = "nu")


mod.2 <- brm(form1,
             data=Zooxs18,
             prior=priors1,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=4,
             control=list(adapt_delta=0.99)
)

conditional_effects(mod.2) |> plot(points=TRUE)

rstan::stan_trace(mod.2$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.2$fit) # With stan_ac we look for the second plotted value to be below 0.25. In this case it is not so we need to fix something to get that second value lower. I am unsure what he changes to get that value lower... 
rstan::stan_ess(mod.2$fit) # Well within reason for this dataset
rstan::stan_rhat(mod.2$fit)

bayesplot::pp_check(mod.2, type="dens_overlay", ndraws=100) 
mod.2 |> summary()


#### Try a model based on a negative binommial 
# Requires integer responses, no decimals

Zooxs18$Symbiont_Counts <- round(Zooxs18$Symbiont_Counts)



form2 <- bf(Symbiont_Counts ~ Treatment + (1 | Sample_ID), family = negbinomial())

priors2 <- prior(normal(11.6, 0.5), class = "Intercept") +
  prior(normal(0, 0.5), class = "b") +
  prior(student_t(3, 0, 1), class = "sd", lb = 0) +
  prior(gamma(2, 0.5), class = "shape")

mod.3 <- brm(form2,
             data=Zooxs18,
             prior=priors2,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=4,
             control=list(adapt_delta=0.99)
)

conditional_effects(mod.3) |> plot(points=TRUE)

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.3, type="dens_overlay", ndraws=100) 
mod.3 |> summary()


mod.3 |> emmeans(~Treatment) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 0), #0 in this case as the data was not transformed
                  Pl = ~ mean(.x < 0)
  )

##### Gamma distribution seems to be the best fit in our case. 

### Symbiodiniaceae (a.k.a zooxs) modelled on day 18, 21, 27 

############# Step 1 ##############
# Visualize the data and what if any transformation will be needed to have a model
# better predict your data 

#Use ggplot to quickly plot your data and view if you have a normal distribution or not

Zooxs |> ggplot(aes(x=Symbiont_Counts)) +
  geom_histogram()

#Explore your data to a, find errors, b to create a better model off the bat 
Zooxs |> ggplot(aes(y = Symbiont_Counts, x = Treatment, color=Treatment)) +
  geom_point()

#The data looks fine but there are two outliers that might be tricky to capture in the model

#Explore your data to a, find errors, b to create a better model off the bat 
Zooxs |> ggplot(aes(y = Symbiont_Counts, x = Treatment, color=Temperature)) +
  geom_point() + 
  facet_grid(~Day)

Zooxs |> ggplot(aes(y = Symbiont_Counts, x = Day, color=Temperature)) +
  geom_point() + 
  geom_line(aes(group=paste(Sample_ID,Replicate))) +
  facet_grid(~Treatment)

############# Step 2 ##########

#Build your formula so that we account for interactions, do so by adding * not + between variables
#The data is right skewed and does not include any censored data,
#Try a gamma log distribution as a starting point

form <- bf(Symbiont_Counts ~ Treatment * Day * Temperature + (1 | Sample_ID),
           family=Gamma(link="log"))

############ Step 3 ####################
#Determining your priors
#The priors it will default to will be too wide and will lead to nonsense answers -Murray
#Therefore we set and adjust them ourselves
#To do this we can use the next bit of code to summarise the Mean, SD, Median, and MAD

Zooxs |> 
  group_by(Treatment) |> 
  summarise(Mean = mean(log(Symbiont_Counts)),
            SD = sd(log(Symbiont_Counts)),
            Median = median(log(Symbiont_Counts)),
            MAD = mad(log(Symbiont_Counts)))

# A tibble: 4 × 5
#  Treatment  Mean    SD Median   MAD
#  <chr>     <dbl> <dbl>  <dbl> <dbl>
#1 Control    11.4 1.53    12.0 0.907
#2 Diet       12.2 0.415   12.3 0.312
#3 Early      11.5 1.37    12.0 0.812
#4 Water      12.2 0.905   12.3 0.494

priors <- prior(normal(12, 2), class = "Intercept") +
  prior(normal(0, 1), class = "b") +
  prior(student_t(3, 0, 2), class = "sd", lb = 0) +
  prior(gamma(2, 0.2), class = "shape")


############### Step 4 ###############

mod.1 <- brm(form,
             data=Zooxs,
             prior=priors,
             sample_prior = "yes",
             iter=5000,
             warmup=1000,
             chains=3, cores=3,
             thin=2,
             control=list(adapt_delta=0.99))
)

conditional_effects(mod.1) |> plot(points=TRUE)

pp_check(mod.1)

############## Step 5 ###########################
## Checking chain mixing and convergence

rstan::stan_trace(mod.1$fit) # You want well mixed chains
rstan::stan_ac(mod.1$fit) # With stan_ac we look for the values to be below 0.25. NOTE this machine creates a shadow on the first mark,it's not an issue.
rstan::stan_ess(mod.1$fit) 
rstan::stan_rhat(mod.1$fit) # all values should be close to 1 and not above 1.01*

###### I absolutely cannot get the above model to work properly#####

#### Lets try another type of model #

# First try a negative Binomial as I think our data is overdispersed

Zooxs$Symbiont_Counts <- round(Zooxs$Symbiont_Counts)

form <- bf(Symbiont_Counts ~ Treatment * Day * Temperature + (1 | Sample_ID), 
           family = negbinomial())

priors <- prior(normal(12, 1), class = "Intercept") +
  prior(normal(0, 1), class = "b") +
  prior(student_t(3, 0, 2), class = "sd", lb = 0) +
  prior(gamma(2, 0.5), class = "shape")

mod.nb <- brm(form,
              data = Zooxs,
              prior = priors,
              sample_prior = "yes",
              iter = 5000,
              warmup = 1000,
              chains = 3, 
              cores = 3,
              thin = 4,
              control = list(adapt_delta = 0.99, max_treedepth = 15))

conditional_effects(mod.nb) |> plot(points=TRUE)

# The above model is substantial better but took over 15 mins to run just FYI

rstan::stan_trace(mod.nb$fit) # This plot looks good, the chains appear well mixed 
rstan::stan_ac(mod.nb$fit) # With stan_ac we look for the second plotted value to be below 0.25. In this case it is not so we need to fix something to get that second value lower. I am unsure what he changes to get that value lower... 
rstan::stan_ess(mod.nb$fit) # Well within reason for this dataset
rstan::stan_rhat(mod.nb$fit)

############### Step 6 #############################
## Model validation

bayesplot::pp_check(mod.nb, type="dens_overlay", ndraws=100) 

#This looks really good, unlikely to get better than this.

mod.nb |> summary()

############# Step 7 #################################
# Assessing significance by extracting the posterior samples, ,
# and summarizes them with statistics that includes Median values, HDI intervals for credible ranges, and proportions

mod.nb |> 
  as_draws_df() |> 
  mutate(across(starts_with("b_"), exp)) |>  # Exponentiate coefficients to interpret on the original scale
  summarise_draws(median, HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)) |> 
  as.data.frame()

#Pg close to 1 indicates a credible increase in Symbiont_Counts.
#Pl close to 1 indicates a credible decrease in Symbiont_Counts.
#HDI not including 1 suggests the effect is significant.


# Here we scroll down the data frame list to find the three-way interactions, if the Pg - Pl is 0, 1 then we have no three way interactions to worry about
# and can proceed to step 8, if there are interactions see the Additional notes at the bottom of the Original script done on Protein data

# We have no interactions to worry about in this model 

############# Step 8 ##########################
#Making comparisons between treatment groups 

mod.nb |> emmeans(~Treatment, type="response")

########### Step 9 ###############################
# Producing the final table with pairwise comparisons based on the estimated marginal means (EMMs) for Treatment in mod.nb

mod.nb |> emmeans(~Treatment) |> 
  pairs() |> 
  gather_emmeans_draws() |> 
  mutate(.value=exp(.value)) |> 
  dplyr::select(-.chain, -.iteration, -.draw) |> 
  summarise_draws(median, 
                  HDInterval::hdi,
                  Pg = ~ mean(.x > 1),
                  Pl = ~ mean(.x < 1)
  )