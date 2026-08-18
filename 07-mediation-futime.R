##################
## MEDIATION ANALYSIS (IN PEOPLE WITH HIV ONLY)
## GOALS: determine whether relationship between social risk factors and CESD score is mediated by CD25 conc


colnames(alldata)
## Subset to relevant variables
data_hiv <- alldata %>%
  dplyr::select(ID, VISIT, TIME, COUNTRY, HIVSTATUS,
                CESD, DEPR, DEPSUM, FUTIME,
                BASEAGE, AGE, GENDER, VLCOPY, DIAGTIMEBASE,
                CD25,
                EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE)

## Subset to only people with HIV
data_hiv <- data_hiv %>% dplyr::filter(HIVSTATUS == "People with HIV")

## Replace NAs with unique sociodemographic factor values (so that these are shown even when we filter to later timepoints)
data_hiv <- data_hiv %>% group_by(ID) %>% mutate(across(
  .cols = c(CD25, EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE),
  .fns = ~case_when(is.na(.) ~ unique(na.omit(.))[1],
                    TRUE ~ .)
)) %>% ungroup()

## Now we want to select only one row per participant - the row where FUTIME matches TIME
data_hiv <- data_hiv %>% dplyr::filter(FUTIME == TIME)


## Mediation analysis:
# Predictors: EMPLOYED, EDUCAT, FOOD, THREEMEALS, ALCOHOL, CIGARET, AFRAID, SEXFORCE
# Outcome: FUTIME
# Mediator: CD25
# Covariates: GENDER, BASEAGE

data_hiv_wide <- data_hiv
colnames(data_hiv_wide)

data_hiv_wide <- data_hiv_wide %>%
  mutate(across(c(
    VISIT, TIME, CESD, DEPR, DEPSUM, FUTIME,
    BASEAGE, AGE, VLCOPY, DIAGTIMEBASE
  ), as.numeric)) %>%
  mutate(across(c(
    COUNTRY, HIVSTATUS, GENDER, EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE
  ), as.factor))

# Define reference levels: each comparison needs to be the same reference level for correct plotting
data_hiv_wide$GENDER <- relevel(data_hiv_wide$GENDER, ref = "Male")
data_hiv_wide$EDUCAT <- relevel(data_hiv_wide$EDUCAT, ref = "No") # comparing to people who did not complete secondary school
data_hiv_wide$PROVIDE <- relevel(data_hiv_wide$PROVIDE, ref = "No") # comparing to people who do not provide for at least 2 people
data_hiv_wide$EMPLOYED <- relevel(data_hiv_wide$EMPLOYED, ref = "No") # comparing to people who are not employed
data_hiv_wide$FOOD <- relevel(data_hiv_wide$FOOD, ref = "No") # comparing to people who reported NOT having enough food to eat
data_hiv_wide$THREEMEALS <- relevel(data_hiv_wide$THREEMEALS, ref = "No") # comparing to people who reported LESS THAN 3 meals a day
data_hiv_wide$ALCOHOL <- relevel(data_hiv_wide$ALCOHOL, ref = "No")
data_hiv_wide$CIGARET <- relevel(data_hiv_wide$CIGARET, ref = "No")
data_hiv_wide$SEXFORCE <- relevel(data_hiv_wide$SEXFORCE, ref = "No")

## log-transformation helps reduce skewness of inflammatory biomarkers and CESD score
data <- data_hiv_wide %>% mutate(across(
  .cols = c(CESD, DEPSUM, FUTIME, CD25),
  .fns = ~(log(.+1))
))
## scale all relevant continuous variables before inputting into SEM models, so that we get standardised coefficients
data_hiv_wide <- data_hiv_wide %>% mutate(across(
  .cols = c(BASEAGE, AGE, VLCOPY, DIAGTIMEBASE, CD25, DEPSUM, CESD, FUTIME),
  .fns = ~ scale(.)[,1]
))


## Pivot longer to get a single column with relevant social risk factors
data_hiv_wide <- data_hiv_wide %>%
  pivot_longer(cols = c(EMPLOYED, EDUCAT, FOOD, THREEMEALS, ALCOHOL, CIGARET, AFRAID, SEXFORCE, PROVIDE),
               names_to = "PREDICTOR",
               values_to = "VALUE") %>%
  drop_na(VALUE)

## Split dataset by social markers
splitdata <- data_hiv_wide %>%
  group_by(PREDICTOR) %>%
  group_split()


#######################
## RUN UNADJUSTED MODEL

## MODEL SPECIFICATION

semodel <- '# direct effect
             FUTIME ~ cprime*VALUE
           # mediator
             CD25 ~ a*VALUE
             FUTIME ~ b*CD25
           # indirect effect (a*b)
             ab := a*b
           # total effect
             c := cprime + (a*b)
            # proportion mediated
            prop := ((c-cprime)/c)*100
        '

output <- data.frame(
  predictor = character(0),
  mediator = character(0),
  outcome = character(0),
  model = character(0),
  parameter = character(0),
  estimate = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)


## RUN MODEL

set.seed(123)

output <- lapply(splitdata, FUN = function (x) {
  fit <- sem(semodel, x, se = "robust", missing = "fiml.x", estimator = "MLR")
  summary(fit, standardized = T, ci = T)
  ## extract relevant information from the model summary
  y <- parameterEstimates(fit, standardized = T, ci = T) %>% filter(label != "")
  y <- y %>% select(label, est, ci.lower, ci.upper, pvalue) %>% rename(parameter = label,
                                                                       estimate = est,
                                                                       ci.min = ci.lower,
                                                                       ci.max = ci.upper,
                                                                       p.value = pvalue)
  ## add relevant descriptors to the output
  y <- y %>% mutate(
    predictor = rep(unique(x$PREDICTOR)),
    mediator = rep("CD25"),
    outcome = rep("FUTIME"),
    model = rep("Unadjusted")
  )
  ## add output from each model run to the main outputs dataframe
  output <- bind_rows(output, y)
  output
})
output <- reduce(output, full_join)
output$p.fdr <- p.adjust(output$p.value, method = "fdr")

write.csv(output, "results/mediation_cd25_futime.csv", row.names = F)

rm(output)



#######################
## RUN ADJUSTED MODEL

## MODEL SPECIFICATION

semodel <- '# direct effect
             FUTIME ~ cprime*VALUE + BASEAGE + GENDER + DIAGTIMEBASE
           # mediator
             CD25 ~ a*VALUE + BASEAGE + GENDER + DIAGTIMEBASE
             FUTIME ~ b*CD25
           # indirect effect (a*b)
             ab := a*b
           # total effect
             c := cprime + (a*b)
            # proportion mediated
            prop := ((c-cprime)/c)*100
        '

output <- data.frame(
  predictor = character(0),
  mediator = character(0),
  outcome = character(0),
  model = character(0),
  parameter = character(0),
  estimate = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)

## RUN MODEL

set.seed(123)

output <- lapply(splitdata, FUN = function (x) {
  fit <- sem(semodel, x, se = "robust", missing = "fiml.x", estimator = "MLR")
  summary(fit, standardized = T, ci = T)
  ## extract relevant information from the model summary
  y <- parameterEstimates(fit, standardized = T, ci = T) %>% filter(label != "")
  y <- y %>% select(label, est, ci.lower, ci.upper, pvalue) %>% rename(parameter = label,
                                                                       estimate = est,
                                                                       ci.min = ci.lower,
                                                                       ci.max = ci.upper,
                                                                       p.value = pvalue)
  ## add relevant descriptors to the output
  y <- y %>% mutate(
    predictor = rep(unique(x$PREDICTOR)),
    mediator = rep("CD25"),
    outcome = rep("FUTIME"),
    model = rep("Adjusted")
  )
  ## add output from each model run to the main outputs dataframe
  output <- bind_rows(output, y)
  output
})
output <- reduce(output, full_join)
output$p.fdr <- p.adjust(output$p.value, method = "fdr")

write.csv(output, "results/mediation_cd25_futime_adj.csv", row.names = F)

rm(splitdata, output)

rm(semodel)


##################
## VISUALISE RESULTS
##################

##################
## Forest plot of mediation effects
##################

## Load results from SEM
unadjusted <- read.csv("results/mediation_cd25_futime.csv")
adjusted <- read.csv("results/mediation_cd25_futime_adj.csv")
plotdata <- bind_rows(unadjusted, adjusted)
rm(unadjusted, adjusted)

plotdata <- plotdata %>% mutate(predictor = case_when(
  predictor == "AFRAID" ~ "Fear of partner",
  predictor == "ALCOHOL" ~ "Alcohol use",
  predictor == "CIGARET" ~ "Cigarette smoking",
  predictor == "EDUCAT" ~ "Completed secondary school",
  predictor == "EMPLOYED" ~ "Employed",
  predictor == "FOOD" ~ "Enough food to eat",
  predictor == "PROVIDE" ~ "Provide for at least 2 people",
  predictor == "SEXFORCE" ~ "Forced or pressured sex",
  predictor == "THREEMEALS" ~ "Eat at least 3 meals a day"
))

plotdata <- plotdata %>% filter(model == "Adjusted")
plotdata <- plotdata %>%
  mutate(sig = ifelse(p.fdr<0.05, "Significant", "Non-Significant"))
plotdata$parameter <- as.factor(plotdata$parameter)

## Subset for relevant parameters and re-code facet levels
plotdata <- plotdata %>% filter(plotdata$parameter == "a" | plotdata$parameter == "ab" | plotdata$parameter == "cprime")
levels(plotdata$parameter)
plotdata$parameter <- droplevels(plotdata$parameter)
plotdata$parameter <- factor(plotdata$parameter, levels = c("cprime", "a", "ab"))
#levels(plotdata$parameter) <- c("Social Marker and \nCD25", "Indirect Effect",
#                                "CD25 and Total \nDepressive Episodes", "Social Marker and Total \nDepressive Episodes")
levels(plotdata$parameter) <- c("Path c'",
                                "Path a",
                                "Indirect Effect (ab)")

## Create forest plots
ggplot(plotdata, aes(x = estimate, reorder(predictor, desc(predictor)), color = sig)) +
  geom_point(size = 2, position=position_dodge(width = 0.5)) +  
  geom_errorbarh(aes(xmin = ci.min, xmax = ci.max), position=position_dodge(width = 0.5), height = 0.1) +
  geom_vline(xintercept = 0, color = "gray", linetype = "dashed", cex = 0.5) +
  facet_grid(~ factor(parameter), scale="free") +
  labs(x = "Standardised Effect Estimate (95% CI)", y = "Social Marker", color = "") +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette="Paired") +
  theme(panel.spacing.x = unit(2, "lines")) +
  theme(panel.spacing.y = unit(1.5, "lines")) +
  theme(axis.title = element_text(face="bold"))

ggsave("figures/mediation_cd25_futime.png", width = 8, height = 5, dpi = 600)

rm(plotdata)

beep(sound = "ping")

rm(data_hiv, data_hiv_wide, data)
