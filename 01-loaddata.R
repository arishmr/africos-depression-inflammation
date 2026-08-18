rm(list=ls())

## Load complete raw dataset

alldata <- read.csv("cleandata/fulldata_clean.csv")
colnames(alldata)

#gg_miss_fct(alldata, HIVSTATUS)
#ggsave("figures/Missingness.jpg", width = 4, height = 40)

##### CONVERT VARIABLES TO APPROPRIATE CATEGORIES

alldata <- alldata %>%
  mutate(across(c(
    VISIT, TIME, FUTOTAL,
    DIAGTIMEBASE, VLCOPY, # HIV related factors
    CESD, DEPR, DEPSUM, FUTIME, # depression outcomes
    BASEAGE, AGE, # basic covariates
    CD163, CD25, CXCL9, IFN.ALPHA, IFN.GAMMA, IL1.BETA, IL10, IL6, IP10, MCP1, MIP1.BETA, TNF.ALPHA, TNFRII # inflammatory markers
  ), as.numeric))


alldata <- alldata %>%
  mutate(across(c(
    ID, COUNTRY,
    HIVSTATUS, ARTBASE, # HIV related factors
    GENDER, # basic covariates
    EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE # socioeconomic markers
  ), as.factor))

## Manually set reference levels for factors as appropriate
alldata$HIVSTATUS <- relevel(alldata$HIVSTATUS, ref = "People without HIV")
alldata$GENDER <- relevel(alldata$GENDER, ref = "Male")

## Total number of observations by group
alldata %>%
  group_by(HIVSTATUS) %>%
  summarise(N.obs = length(na.omit(ID)))
## Total number of participants by group
alldata %>%
  group_by(HIVSTATUS) %>%
  summarise(N = length(na.omit(unique(ID))))


