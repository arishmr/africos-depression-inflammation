##################
## SURVIVAL ANALYSIS
## GOALS: determine risk of developing clinically significant depressive symptoms (CES-D>16)
## then determine whether this is different between people with and without HIV
## https://bookdown.org/rwnahhas/RMPH/survival-structure.html
##################


## Subset to relevant variables
data <- alldata %>%
  dplyr::select(ID, VISIT, TIME, COUNTRY, HIVSTATUS,
                CESD, DEPR, DEPSUM, FUTIME,
                BASEAGE, AGE, GENDER, ALCOHOL, CIGARET, VLCOPY,
                CD163:TNFRII)
data$HIVSTATUS <- relevel(data$HIVSTATUS, ref = "People without HIV")

## Replace NAs with baseline inflammatory biomarker values (so that these are shown even when we filter to later timepoints)
data <- data %>% group_by(ID) %>% mutate(across(
  .cols = c(CD163, CD25, CXCL9, IFN.ALPHA, IFN.GAMMA, IL1.BETA, IL10, IL6, IP10, MCP1, MIP1.BETA, TNF.ALPHA, TNFRII),
  .fns = ~ifelse(is.na(.), unique(na.omit(.)), .)
)) %>% ungroup()

## Now we want to select only one row per participant - the row where FUTIME matches TIME
data <- data %>% dplyr::filter(FUTIME == TIME)

## Quick look at relationship between depression incidence/severity and HIV status

summary(lm(data$DEPR ~ data$HIVSTATUS))
summary(lm(data$DEPR ~ data$HIVSTATUS + data$BASEAGE + data$GENDER))

summary(lm(data$CESD ~ data$HIVSTATUS))
summary(lm(data$CESD ~ data$HIVSTATUS + data$BASEAGE + data$GENDER))

## test proportional hazards assumption
fit <- coxph(Surv(data$TIME, data$DEPR) ~ data$CD25, data = data)
fit
cox.zph(fit)

##################
## Conditional survival analysis:
# Predictors: HIV STATUS
# Covariates: BASEAGE, GENDER
##################


## Blank output dataframe
output <- data.frame(
  model = character(0),
  n = numeric(0),
  HR = numeric(0),
  ci.min = numeric(0),
  ci.max = numeric(0),
  p.value = numeric(0),
  stringsAsFactors = F
)

## RUN UNADJUSTED MODEL

set.seed(123)
fit <- coxph(Surv(data$TIME, data$DEPR) ~ data$HIVSTATUS, data = data)
summary(fit)
coeffs <- summary(fit)
coeffs$coefficients
HR <- coeffs$coefficients[1,2]
ci.min <- exp(confint(fit))[1,1]
ci.max <- exp(confint(fit))[1,2]
p.value <- coeffs$coefficients[1,5]
model <- rep("Unadjusted")
n <- summary(fit)$n
output[nrow(output)+1,] <- c(model, n, HR, ci.min, ci.max, p.value)



## RUN ADJUSTED MODEL: BASEAGE, GENDER, COUNTRY

set.seed(123)
fit <- coxph(Surv(data$TIME, data$DEPR) ~ data$HIVSTATUS + data$BASEAGE + data$GENDER + data$COUNTRY, data = data)
coeffs <- summary(fit)
coeffs$coefficients
HR <- coeffs$coefficients[1,2]
ci.min <- exp(confint(fit))[1,1]
ci.max <- exp(confint(fit))[1,2]
p.value <- coeffs$coefficients[1,5]
model <- rep("Adjusted")
n <- summary(fit)$n
output[nrow(output)+1,] <- c(model, n, HR, ci.min, ci.max, p.value)


write.csv(output, "results/coxreg_hiv.csv", row.names = F)

rm(coeffs, ci.max, ci.min, HR, model, n, p.value, fit, output)



##################
## VISUALISING SURVIVAL CURVES
##################


## Basic survival plot (unconditional)

surv <- survfit(Surv(TIME, DEPR) ~ 1, data = data)
summary(surv)
ggsurvplot(surv, data = data,
                 ylim = c(0.5, 1), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
                 surv.scale = "percent",
                 palette = "midnightblue", legend = "none", title = "",
                 risk.table = T)
#ggsave("figures/survival_uncond.png")
rm(surv)

## Conditional survival plot
## survival curves stratified by HIV status

surv <- survfit(Surv(TIME, DEPR) ~ as.factor(HIVSTATUS), data = data)
summary(surv)
survplot <- ggsurvplot(surv, data = data,
           ylim = c(0.5, 1), xlim = c(0,138), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
           surv.scale = "percent",
           palette = "Set1", title = "",
           legend = "top", legend.labs = c("People without HIV", "People with HIV"), legend.title = "HIV Status", conf.int = T,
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

ggsave("figures/survival_hiv.png")
rm(surv)


surv1 <- survfit(Surv(TIME, DEPR) ~ 1, data = data)
surv2 <- survfit(Surv(TIME, DEPR) ~ as.factor(HIVSTATUS), data = data)
fit <- list(ALL = surv1, HIVSTATUS = surv2)
survplot <- ggsurvplot_combine(fit, data,
                   ylim = c(0.5, 1), break.time.by = 12, ylab = "Survival Probability", xlab = "Time (Months)",
                   surv.scale = "percent",
                   palette = "Set1", title = "",
                   legend = "top", legend.labs = c("Full Sample", "People without HIV", "People with HIV"),
                   legend.title = "", conf.int = T, risk.table = F)
print(survplot)
grid.draw.ggsurvplot <- function(x){
  survminer:::print.ggsurvplot(x, newpage = FALSE)
}
#ggsave("figures/survival_combined.png", plot = survplot)

rm(surv1, surv2, fit, survplot, grid.draw.ggsurvplot)
