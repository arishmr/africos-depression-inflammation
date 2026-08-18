## Demo dataset - all people with and without HIV

demodata <- alldata

## Subset to relevant variables
demodata <- demodata %>%
  dplyr::select(ID, VISIT, TIME, FUTOTAL, COUNTRY, HIVSTATUS,
                CESD, DEPR, DEPSUM, FUTIME,
                BASEAGE, AGE, GENDER, VLCOPY, DIAGTIMEBASE, ARTBASE,
                CD163:TNFRII,
                EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE)
demodata$HIVSTATUS <- relevel(demodata$HIVSTATUS, ref = "People without HIV")
demodata$DIAGTIMEBASE <- demodata$DIAGTIMEBASE/12

## Replace NAs with baseline inflammatory biomarker values (so that these are shown even when we filter to later timepoints)
demodata <- demodata %>% group_by(ID) %>% mutate(across(
  .cols = c(CD163, CD25, CXCL9, IFN.ALPHA, IFN.GAMMA, IL1.BETA, IL10, IL6, IP10, MCP1, MIP1.BETA, TNF.ALPHA, TNFRII),
  .fns = ~ifelse(is.na(.), unique(na.omit(.)), .)
)) %>% ungroup()

## Modify FUTOTAL to be in years instead of months, and DEPR to be yes/no instead of 1/0
demodata <- demodata %>% mutate(FUTOTAL = FUTOTAL/12)
demodata <- demodata %>% mutate(DEPR = case_when(DEPR == 1 ~ "Yes", DEPR == 0 ~ "No", TRUE ~ NA))

## Now we want to select only one row per participant - the row where FUTIME matches TIME
demodata <- demodata %>% dplyr::filter(FUTIME == TIME)


## Total number of participants by group
demodata %>%
  group_by(HIVSTATUS) %>%
  summarise(N = length(na.omit(unique(ID))))

## Create gt_summary table by HIV status

tab1 <- tbl_summary(demodata,
                    by = HIVSTATUS,
                    include = c(
                      BASEAGE, GENDER, COUNTRY, DIAGTIMEBASE, FUTOTAL, DEPR
                    ),
                    label = list(
                      BASEAGE ~ "Age at baseline (years)",
                      GENDER ~ "Sex (Female)",
                      COUNTRY ~ "Country",
                      DIAGTIMEBASE ~ "Time since HIV diagnosis (years, at baseline)",
                      FUTOTAL ~ "Total follow-up (years)",
                      DEPR ~ "Experienced depressive episode(s)"
                    ),
                    type = list(BASEAGE ~ "continuous",
                                GENDER ~ "dichotomous",
                                COUNTRY ~ "categorical",
                                DIAGTIMEBASE ~ "continuous",
                                FUTOTAL ~ "continuous",
                                DEPR ~ "dichotomous"
                    ),
                    value = list(
                      GENDER ~ "Female"
                    ),
                    statistic = list(
                      all_continuous() ~ "{median} ({p25}, {p75})",
                      all_categorical() ~ "{n} ({p}%)"
                    ),
                    digits = all_continuous() ~ 1,
                    missing = "ifany",
                    missing_text = "Missing"
) %>%
  add_p() %>%
  add_overall() %>%
  add_stat_label() %>%
  modify_spanning_header(c("stat_1", "stat_2") ~ "**HIV Status**")

## Save gt_summary table to Word doc

tab1.print <- tab1 %>% as_flex_table()
save_as_docx(tab1.print, 
             path = "results/demographics_hivstatus.docx",
             pr_section = prop_section(page_size(orient = "landscape")))

rm(tab1, tab1.print)





## Create gt_summary table of inflammatory biomarkers by depression status
demodata_infl <- demodata %>% dplyr::filter(!if_all(c(
  CD163, CD25, CXCL9, IFN.ALPHA, IFN.GAMMA, IL1.BETA, IL10, IL6, IP10, MCP1, MIP1.BETA, TNF.ALPHA, TNFRII
), is.na))

tab1 <- tbl_summary(demodata_infl,
                    by = HIVSTATUS,
                    include = c(
                      CD163, CD25, CXCL9, IFN.ALPHA, IFN.GAMMA, IL1.BETA, IL10, IL6, IP10, MCP1, MIP1.BETA, TNF.ALPHA, TNFRII
                    ),
                    statistic = list(
                      all_continuous() ~ "{median} ({p25}, {p75})",
                      all_categorical() ~ "{n} ({p}%)"
                    ),
                    digits = all_continuous() ~ 1,
                    missing = "ifany",
                    missing_text = "Missing"
) %>%
  add_p() %>%
  add_overall() %>%
  add_stat_label() %>%
  modify_spanning_header(c("stat_1", "stat_2") ~ "**HIV Status**")

## Save gt_summary table to Word doc

tab1.print <- tab1 %>% as_flex_table()
save_as_docx(tab1.print, 
             path = "results/demographics_biomarkers.docx",
             pr_section = prop_section(page_size(orient = "landscape")))

rm(tab1, tab1.print)


## Create gt_summary table of ART regimens by depression status
demodata_hiv <- demodata %>% dplyr::filter(HIVSTATUS=="People with HIV")

tab1 <- tbl_summary(demodata_hiv,
                    include = c(
                      ARTBASE
                    ),
                    statistic = list(
                      ARTBASE ~ "{n} ({p}%)"
                    ),
                    digits = all_continuous() ~ 1,
                    sort = all_categorical() ~ "frequency",
                    missing = "ifany",
                    missing_text = "Missing"
)

## Save gt_summary table to Word doc

tab1.print <- tab1 %>% as_flex_table()
save_as_docx(tab1.print, 
             path = "results/demographics_art.docx",
             pr_section = prop_section(page_size(orient = "landscape")))

rm(tab1, tab1.print)




## Create gt_summary table of social markers by depression status

tab1 <- tbl_summary(demodata,
                    by = HIVSTATUS,
                    include = c(
                      EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE
                    ),
                    label = list(
                      AFRAID ~ "Fear of partner",
                      ALCOHOL ~ "Alcohol use",
                      CIGARET ~ "Cigarette smoking",
                      EDUCAT ~ "Completed secondary school",
                      EMPLOYED ~ "Employed",
                      FOOD ~ "Enough food to eat",
                      PROVIDE ~ "Provide for at least 2 people",
                      SEXFORCE ~ "Forced or pressured sex",
                      THREEMEALS ~ "Eat at least 3 meals a day"
                    ),
                    type = list(c(
                      EMPLOYED, EDUCAT, FOOD, THREEMEALS, PROVIDE, ALCOHOL, CIGARET, AFRAID, SEXFORCE
                    ) ~ "dichotomous"),
                    statistic = list(
                      all_continuous() ~ "{median} ({p25}, {p75})",
                      all_categorical() ~ "{n} ({p}%)"
                    ),
                    digits = all_continuous() ~ 1,
                    missing = "ifany",
                    missing_text = "Missing"
) %>%
  add_p() %>%
  add_overall() %>%
  add_stat_label() %>%
  modify_spanning_header(c("stat_1", "stat_2") ~ "**HIV Status**")

## Save gt_summary table to Word doc

tab1.print <- tab1 %>% as_flex_table()
save_as_docx(tab1.print, 
             path = "results/demographics_socialmarkers.docx",
             pr_section = prop_section(page_size(orient = "landscape")))

rm(tab1, tab1.print)

rm(demodata, demodata_hiv, demodata_infl)

#beep(sound = "ping")

