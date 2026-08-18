##################
## CONDITIONAL SURVIVAL ANALYSIS (IN PEOPLE WITHOUT HIV ONLY)
## GOALS: determine whether depression-free survival time is predicted by inflammatory biomarkers or socioeconomic markers


##################
## INFLAMMATORY MARKERS
##################

## Subset to relevant variables
data_controls <- alldata %>%
  dplyr::select(ID, VISIT, TIME, COUNTRY, HIVSTATUS,
                CESD, DEPR, DEPSUM, FUTIME,
                BASEAGE, AGE, GENDER, ALCOHOL, CIGARET, VLCOPY, DIAGTIMEBASE, ARTBASE,
                CD163:TNFRII)

## Subset to only people without HIV
data_controls <- data_controls %>% dplyr::filter(HIVSTATUS == "People without HIV")

## Replace NAs with baseline inflammatory biomarker values (so that these are shown even when we filter to later timepoints)
data_controls <- data_controls %>% group_by(ID) %>% mutate(across(
  .cols = c(CD163, CD25, CXCL9, IFN.ALPHA, IFN.GAMMA, IL1.BETA, IL10, IL6, IP10, MCP1, MIP1.BETA, TNF.ALPHA, TNFRII),
  .fns = ~ifelse(is.na(.), unique(na.omit(.)), .)
)) %>% ungroup()

## Now we want to select only one row per participant - the row where FUTIME matches TIME
data_controls <- data_controls %>% dplyr::filter(FUTIME == TIME)


## Conditional survival analysis:
# Predictors: inflammatory biomarkers
# Covariates: GENDER, BASEAGE, COUNTRY

data_controls_wide <- data_controls
colnames(data_controls_wide)

data_controls_wide <- data_controls_wide %>%
  mutate(across(c(
    VISIT, TIME, CESD, DEPR, DEPSUM, FUTIME,
    BASEAGE, AGE, VLCOPY, DIAGTIMEBASE,
    CD163:TNFRII
  ), as.numeric)) %>%
  mutate(across(c(
    COUNTRY, HIVSTATUS, GENDER, ALCOHOL, CIGARET, ARTBASE,
  ), as.factor))
data_controls_wide$GENDER <- relevel(data_controls_wide$GENDER, ref = "Male")
data_controls_wide$CIGARET <- relevel(data_controls_wide$CIGARET, ref = "No")
data_controls_wide$ALCOHOL <- relevel(data_controls_wide$ALCOHOL, ref = "No")

data_controls_wide <- data_controls_wide %>% mutate(across(
  .cols = c(VLCOPY, DIAGTIMEBASE, CD163:TNFRII),
  .fns = ~ scale(.)[,1]
))


## Pivot longer to get a single column with all biomarkers
data_controls_wide <- data_controls_wide %>%
  pivot_longer(cols = CD163:TNFRII,
               names_to = "BIOMARKER",
               values_to = "CONC") %>%
  drop_na(CONC)


## Split dataset by biomarkers

splitdata <- data_controls_wide %>%
  group_by(BIOMARKER) %>%
  group_split()

## RUN UNADJUSTED MODEL

## Blank output dataframe
output <- data.frame(
  biomarker = character(0),
  model = character(0),
  n = numeric(0),
  HR = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)


set.seed(123)
output <- lapply(splitdata, FUN = function (x) {
  fit <- coxph(Surv(x$TIME, x$DEPR) ~ x$CONC, data = splitdata)
  coeffs <- summary(fit)
  coeffs$coefficients
  HR <- coeffs$coefficients[2]
  ci.min <- exp(confint(fit))[1]
  ci.max <- exp(confint(fit))[2]
  p.value <- coeffs$coefficients[5]
  model <- rep("Unadjusted")
  n <- summary(fit)$n
  output[nrow(output)+1,] <- c(unique(x$BIOMARKER), model, n, HR, ci.min, ci.max, p.value)
  output
})
output <- reduce(output, full_join)
output$p.fdr <- p.adjust(output$p.value, method = "fdr")

write.csv(output, "results/ctrl_coxreg_inflam.csv", row.names = F)


## RUN ADJUSTED MODEL: BASEAGE, GENDER

## Blank output dataframe
output <- data.frame(
  biomarker = character(0),
  model = character(0),
  n = numeric(0),
  HR = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)

set.seed(123)
output <- lapply(splitdata, FUN = function (x) {
  fit <- coxph(Surv(x$TIME, x$DEPR) ~ x$CONC + x$BASEAGE + x$GENDER + x$COUNTRY, data = splitdata)
  coeffs <- summary(fit)
  coeffs$coefficients
  HR <- coeffs$coefficients[1,2]
  ci.min <- exp(confint(fit))[1,1]
  ci.max <- exp(confint(fit))[1,2]
  p.value <- coeffs$coefficients[1,5]
  model <- rep("Adjusted")
  n <- summary(fit)$n
  output[nrow(output)+1,] <- c(unique(x$BIOMARKER), model, n, HR, ci.min, ci.max, p.value)
  output
})
output <- reduce(output, full_join)
output$p.fdr <- p.adjust(output$p.value, method = "fdr")

write.csv(output, "results/ctrl_coxreg_inflam_adj.csv", row.names = F)

rm(splitdata, output)



##################
## VISUALISE RESULTS
##################

##################
## Forest plot of hazard ratios
##################

unadjusted <- read.csv("results/ctrl_coxreg_inflam.csv")
adjusted <- read.csv("results/ctrl_coxreg_inflam_adj.csv")
plotdata <- bind_rows(unadjusted, adjusted)
rm(unadjusted, adjusted)


plotdata <- plotdata %>%
  mutate(sig = ifelse(p.fdr<0.05, "Significant", "Non-Significant")) %>%
  mutate(sig = as.factor(sig))
#plotdata <- plotdata %>% 
#  mutate(HR = log(HR)) %>%
#  mutate(ci.min = log(ci.min)) %>%
#  mutate(ci.max = log(ci.max))

ggplot(plotdata, aes(x = HR, reorder(biomarker, desc(biomarker)), color = sig)) +
  geom_vline(xintercept = 1, color = "darkgray", linetype = "dashed", cex = 0.5) +
  geom_point(size = 2.5, position=position_dodge(width = 0.5)) +  
  geom_errorbarh(aes(xmin = ci.min, xmax = ci.max), position=position_dodge(width = 0.5), height = 0.1) +
  facet_wrap(~ reorder(factor(model), desc(factor(model))), scale="fixed",
             labeller = labeller(model = label_wrap_gen(width = 5))) +
  labs(x = "Hazard Ratio (95% CI)", y = "Biomarker", color = "", title = "") +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette = "Paired") +
  scale_x_continuous(limits = c(0.4, 1.5)) +
  theme(panel.spacing.x = unit(2, "lines")) +
  theme(panel.spacing.y = unit(1.5, "lines")) +
  theme(axis.title = element_text(face="bold"))
ggsave("figures/ctrl_coxreg_inflam_forest.png", width = 7, height = 5, dpi = 600)

plotdata <- plotdata %>%
  dplyr::filter(model == "Adjusted")

ggplot(plotdata, aes(x = HR, reorder(biomarker, desc(biomarker)), color = sig)) +
  geom_vline(xintercept = 1, color = "darkgray", linetype = "dashed", cex = 0.5) +
  geom_point(size = 2.5, position=position_dodge(width = 0.5)) +  
  geom_errorbarh(aes(xmin = ci.min, xmax = ci.max), position=position_dodge(width = 0.5), height = 0.1) +
  #facet_wrap(~ reorder(factor(model), desc(factor(model))), scale="fixed",
  #           labeller = labeller(model = label_wrap_gen(width = 5))) +
  labs(x = "Hazard Ratio (95% CI)", y = "Biomarker", color = "", title = "") +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette = "Paired") +
  scale_x_continuous(limits = c(0.4, 1.5)) +
  theme(panel.spacing.x = unit(2, "lines")) +
  theme(panel.spacing.y = unit(1.5, "lines")) +
  theme(axis.title = element_text(face="bold"))
ggsave("figures/ctrl_coxreg_inflam_forest_adj.png", width = 4, height = 5, dpi = 600)

rm(plotdata)


##################
## Survival plot stratified by CXCL9 concentration
##################

plotdata <- data_controls

summary(plotdata$CXCL9)
quantile(plotdata$CXCL9, probs = seq(0, 1, 1/4), na.rm = T)

plotdata <- plotdata %>% mutate(CXCL9QUART = case_when(
  CXCL9 >= quantile(CXCL9, probs = seq(0, 1, 1/4), na.rm = T)[4] ~ "Top Quartile",
  CXCL9 <= quantile(CXCL9, probs = seq(0, 1, 1/4), na.rm = T)[2] ~ "Bottom Quartile"
))
summary(as.factor(plotdata$CXCL9QUART))

surv <- survfit(Surv(TIME, DEPR) ~ as.factor(CXCL9QUART), data = plotdata)
summary(surv)
survplot <- ggsurvplot(surv, data = plotdata,
           ylim = c(0.4, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
           surv.scale = "percent",
           palette = "Set1", title = "",
           legend = "top", legend.labs = c("Bottom Quartile", "Top Quartile"), legend.title = "CXCL9 Concentration", conf.int = T,
           risk.table = T,
           risk.table.col = "strata",
           tables.y.text = F,
           fontsize = 3)
survplot
survplot$table <- survplot$table + 
  theme(axis.title.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 8),
  )
survplot$plot / survplot$table + plot_layout(heights = c(4,1))
ggsave("figures/ctrl_survival_cxcl9.png", dpi = 600)
rm(surv)



##################
## SOCIOECONOMIC MARKERS
##################

colnames(alldata)
## Subset to relevant variables
data_controls <- alldata %>%
  dplyr::select(ID, VISIT, TIME, COUNTRY, HIVSTATUS,
                CESD, DEPR, DEPSUM, FUTIME,
                BASEAGE, AGE, GENDER, VLCOPY, DIAGTIMEBASE, ARTBASE,
                EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE)

## Subset to only people with HIV
data_controls <- data_controls %>% dplyr::filter(HIVSTATUS == "People without HIV")

## Replace NAs with unique sociodemographic factor values (so that these are shown even when we filter to later timepoints)
data_controls <- data_controls %>% group_by(ID) %>% mutate(across(
  .cols = c(EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE),
  .fns = ~case_when(is.na(.) ~ unique(na.omit(.))[1],
                    TRUE ~ .)
)) %>% ungroup()

## Now we want to select only one row per participant - the row where FUTIME matches TIME
data_controls <- data_controls %>% dplyr::filter(FUTIME == TIME)

## Just for a sense check, explore missingness in data
gg_miss_fct(data_controls, DEPR)

## Conditional survival analysis:
# Predictors: social determinants: EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE
# Covariates: GENDER, BASEAGE, COUNTRY

data_controls_wide <- data_controls
colnames(data_controls_wide)

data_controls_wide <- data_controls_wide %>%
  mutate(across(c(
    VISIT, TIME, CESD, DEPR, DEPSUM, FUTIME,
    BASEAGE, AGE, VLCOPY, DIAGTIMEBASE,
  ), as.numeric)) %>%
  mutate(across(c(
    COUNTRY, HIVSTATUS, GENDER, EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE, ARTBASE,
  ), as.factor))

# Define reference levels: each comparison needs to be the same reference level for correct plotting
data_controls_wide$GENDER <- relevel(data_controls_wide$GENDER, ref = "Male")
data_controls_wide$EDUCAT <- relevel(data_controls_wide$EDUCAT, ref = "No") # comparing to people who did not complete secondary school
data_controls_wide$PROVIDE <- relevel(data_controls_wide$PROVIDE, ref = "No") # comparing to people who do not provide for at least 2 people
data_controls_wide$EMPLOYED <- relevel(data_controls_wide$EMPLOYED, ref = "No") # comparing to people who are not employed
data_controls_wide$FOOD <- relevel(data_controls_wide$FOOD, ref = "No") # comparing to people who reported NOT having enough food to eat
data_controls_wide$THREEMEALS <- relevel(data_controls_wide$THREEMEALS, ref = "No") # comparing to people who reported LESS THAN 3 meals a day
data_controls_wide$ALCOHOL <- relevel(data_controls_wide$ALCOHOL, ref = "No")
data_controls_wide$CIGARET <- relevel(data_controls_wide$CIGARET, ref = "No")
data_controls_wide$SEXFORCE <- relevel(data_controls_wide$SEXFORCE, ref = "No")

data_controls_wide <- data_controls_wide %>% mutate(across(
  .cols = c(BASEAGE, AGE, VLCOPY, DIAGTIMEBASE),
  .fns = ~ scale(.)[,1]
))


## Pivot longer to get a single column with all social risk factors
data_controls_wide <- data_controls_wide %>%
  pivot_longer(cols = c(EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE),
               names_to = "RISKFACTOR",
               values_to = "VALUE") %>%
  drop_na(VALUE)

## Split dataset by social markers
splitdata <- data_controls_wide %>%
  group_by(RISKFACTOR) %>%
  group_split()
names(splitdata) = sapply(splitdata, function(x) unique(x$RISKFACTOR))


## RUN UNADJUSTED MODEL

## Blank output dataframe
output <- data.frame(
  marker = character(0),
  model = character(0),
  n = numeric(0),
  HR = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)

set.seed(123)
output <- lapply(splitdata, FUN = function (x) {
  fit <- coxph(Surv(x$TIME, x$DEPR) ~ x$VALUE, data = splitdata)
  coeffs <- summary(fit)
  coeffs$coefficients
  HR <- coeffs$coefficients[2]
  ci.min <- exp(confint(fit))[1]
  ci.max <- exp(confint(fit))[2]
  p.value <- coeffs$coefficients[5]
  model <- rep("Unadjusted")
  n <- summary(fit)$n
  output[nrow(output)+1,] <- c(unique(x$RISKFACTOR), model, n, HR, ci.min, ci.max, p.value)
  output
})
output <- reduce(output, full_join)
output$p.fdr <- p.adjust(output$p.value, method = "fdr")

write.csv(output, "results/ctrl_coxreg_socio.csv", row.names = F)


## RUN ADJUSTED MODEL: BASEAGE, GENDER, COUNTRY

## Blank output dataframe
output <- data.frame(
  marker = character(0),
  model = character(0),
  n = numeric(0),
  HR = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)

set.seed(123)
output <- lapply(splitdata, FUN = function (x) {
  fit <- coxph(Surv(x$TIME, x$DEPR) ~ x$VALUE + x$BASEAGE + x$GENDER + x$COUNTRY, data = splitdata)
  coeffs <- summary(fit)
  coeffs$coefficients
  HR <- coeffs$coefficients[1,2]
  ci.min <- exp(confint(fit))[1,1]
  ci.max <- exp(confint(fit))[1,2]
  p.value <- coeffs$coefficients[1,5]
  model <- rep("Adjusted")
  n <- summary(fit)$n
  output[nrow(output)+1,] <- c(unique(x$RISKFACTOR), model, n, HR, ci.min, ci.max, p.value)
  output
})
output <- reduce(output, full_join)
output$p.fdr <- p.adjust(output$p.value, method = "fdr")

write.csv(output, "results/ctrl_coxreg_socio_adj.csv", row.names = F)


rm(splitdata, output)



##################
## VISUALISE RESULTS
##################

##################
## Forest plot of hazard ratios
##################

unadjusted <- read.csv("results/ctrl_coxreg_socio.csv")
adjusted <- read.csv("results/ctrl_coxreg_socio_adj.csv")
plotdata <- bind_rows(unadjusted, adjusted)
rm(unadjusted, adjusted)

summary(as.factor(plotdata$marker))

plotdata <- plotdata %>% mutate(marker = case_when(
  marker == "AFRAID" ~ "Fear of partner",
  marker == "ALCOHOL" ~ "Alcohol use",
  marker == "CIGARET" ~ "Cigarette smoking",
  marker == "EDUCAT" ~ "Completed secondary school",
  marker == "EMPLOYED" ~ "Employed",
  marker == "FOOD" ~ "Enough food to eat",
  marker == "PROVIDE" ~ "Provide for at least 2 people",
  marker == "SEXFORCE" ~ "Forced or pressured sex",
  marker == "THREEMEALS" ~ "Eat at least 3 meals a day"
))

plotdata <- plotdata %>%
  mutate(sig = ifelse(p.fdr<0.05, "Significant", "Non-Significant")) %>%
  mutate(sig = as.factor(sig))
#plotdata <- plotdata %>% 
#  mutate(HR = log(HR)) %>%
#  mutate(ci.min = log(ci.min)) %>%
#  mutate(ci.max = log(ci.max))

ggplot(plotdata, aes(x = HR, reorder(marker, desc(marker)), color = sig)) +
  geom_vline(xintercept = 1, color = "darkgray", linetype = "dashed", cex = 0.5) +
  geom_point(size = 2.5, position=position_dodge(width = 0.5)) +  
  geom_errorbarh(aes(xmin = ci.min, xmax = ci.max), position=position_dodge(width = 0.5), height = 0.1) +
  facet_wrap(~ reorder(factor(model), desc(factor(model))), scale="fixed",
             labeller = labeller(model = label_wrap_gen(width = 5))) +
  labs(x = "Hazard Ratio (95% CI)", y = "Social Marker", color = "", title = "") +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette = "Paired") +
  #scale_x_continuous(limits = c(0, 1.5)) +
  theme(panel.spacing.x = unit(2, "lines")) +
  theme(panel.spacing.y = unit(1.5, "lines")) +
  theme(axis.title = element_text(face="bold"))
ggsave("figures/ctrl_coxreg_socio_forest.png", width = 8, height = 5, dpi = 600)


plotdata <- plotdata %>%
  dplyr::filter(model == "Adjusted")

ggplot(plotdata, aes(x = HR, reorder(marker, desc(marker)), color = sig)) +
  geom_vline(xintercept = 1, color = "darkgray", linetype = "dashed", cex = 0.5) +
  geom_point(size = 2.5, position=position_dodge(width = 0.5)) +  
  geom_errorbarh(aes(xmin = ci.min, xmax = ci.max), position=position_dodge(width = 0.5), height = 0.1) +
  #facet_wrap(~ reorder(factor(model), desc(factor(model))), scale="fixed",
  #           labeller = labeller(model = label_wrap_gen(width = 5))) +
  labs(x = "Hazard Ratio (95% CI)", y = "Social Marker", color = "", title = "") +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_color_brewer(palette = "Paired") +
  #scale_x_continuous(limits = c(0, 1.5)) +
  theme(panel.spacing.x = unit(2, "lines")) +
  theme(panel.spacing.y = unit(1.5, "lines")) +
  theme(axis.title = element_text(face="bold"))
ggsave("figures/ctrl_coxreg_socio_forest_adj.png", width = 5, height = 5, dpi = 600)


rm(plotdata)



##################
## Survival plot stratified by experience of social risk factors
##################

plotdata <- data_controls

summary(plotdata$SEXFORCE)
surv <- survfit(Surv(TIME, DEPR) ~ as.factor(SEXFORCE), data = plotdata)
summary(surv)
survplot <- ggsurvplot(surv, data = plotdata,
           ylim = c(0, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
           surv.scale = "percent",
           palette = "Set1", title = "",
           legend = "top", legend.labs = c("No", "Yes"), legend.title = "Pressured or Forced Sex", conf.int = T,
           risk.table = T,
           risk.table.col = "strata",
           tables.y.text = F,
           fontsize = 3)
survplot
survplot$table <- survplot$table + 
  theme(axis.title.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 8),
  )
survplot$plot / survplot$table + plot_layout(heights = c(4,1))
ggsave("figures/ctrl_survival_forcedsex.png", dpi = 600)
rm(surv)



summary(plotdata$AFRAID)
surv <- survfit(Surv(TIME, DEPR) ~ as.factor(AFRAID), data = plotdata)
summary(surv)
survplot <- ggsurvplot(surv, data = plotdata,
           ylim = c(0, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
           surv.scale = "percent",
           palette = "Set1", title = "",
           legend = "top", legend.labs = c("No", "Yes"), legend.title = "Fear of Spouse or Partner", conf.int = T,
           risk.table = T,
           risk.table.col = "strata",
           tables.y.text = F,
           fontsize = 3)
survplot
survplot$table <- survplot$table + 
  theme(axis.title.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 8),
  )
survplot$plot / survplot$table + plot_layout(heights = c(4,1))
ggsave("figures/ctrl_survival_partnerfear.png", dpi = 600)
rm(surv)



summary(plotdata$FOOD)
surv <- survfit(Surv(TIME, DEPR) ~ as.factor(FOOD), data = plotdata)
summary(surv)
survplot <- ggsurvplot(surv, data = plotdata,
           ylim = c(0, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
           surv.scale = "percent",
           palette = "Set1", title = "",
           legend = "top", legend.labs = c("No", "Yes"), legend.title = "Have Enough Food to Eat", conf.int = T,
           risk.table = T,
           risk.table.col = "strata",
           tables.y.text = F,
           fontsize = 3)
survplot
survplot$table <- survplot$table + 
  theme(axis.title.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 8),
  )
survplot$plot / survplot$table + plot_layout(heights = c(4,1))
ggsave("figures/ctrl_survival_foodsecurity.png", dpi = 600)
rm(surv)


summary(plotdata$EDUCAT)
surv <- survfit(Surv(TIME, DEPR) ~ as.factor(EDUCAT), data = plotdata)
summary(surv)
survplot <- ggsurvplot(surv, data = plotdata,
           ylim = c(0.5, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
           surv.scale = "percent",
           palette = "Set1", title = "",
           legend = "top", legend.labs = c("No", "Yes"), legend.title = "Completed Secondary Education", conf.int = T,
           risk.table = T,
           risk.table.col = "strata",
           tables.y.text = F,
           fontsize = 3)
survplot
survplot$table <- survplot$table + 
  theme(axis.title.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 8),
  )
survplot$plot / survplot$table + plot_layout(heights = c(4,1))
ggsave("figures/ctrl_survival_education.png", dpi = 600)
rm(surv)


summary(plotdata$THREEMEALS)
surv <- survfit(Surv(TIME, DEPR) ~ as.factor(THREEMEALS), data = plotdata)
summary(surv)
survplot <- ggsurvplot(surv, data = plotdata,
                       ylim = c(0, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
                       surv.scale = "percent",
                       palette = "Set1", title = "",
                       legend = "top", legend.labs = c("No", "Yes"), legend.title = "Eat 3 Meals Daily", conf.int = T,
                       risk.table = T,
                       risk.table.col = "strata",
                       tables.y.text = F,
                       fontsize = 3)
survplot
survplot$table <- survplot$table + 
  theme(axis.title.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 8),
  )
survplot$plot / survplot$table + plot_layout(heights = c(4,1))
ggsave("figures/ctrl_survival_threemeals.png", dpi = 600)
rm(surv)

rm(plotdata)

rm(data_controls, data_controls_wide, data, survplot)
