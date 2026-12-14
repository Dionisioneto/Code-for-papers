rm(list = ls())

setwd("D:\\Data_msk_chord2024")

library(dplyr)
library(INLA)
library(INLAjoint)
library(survival)


# ============================================================
# 1. Reading the dataset CEA
# ============================================================

cea <- read.table(
  "data_timeline_cea_labs.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

names(cea)[6] <- "cea"

cea <- cea %>%
  rename(timeL = START_DATE) %>%
  mutate(
    timeL = as.numeric(timeL) / 365.25,
    cea = as.numeric(cea)
  ) %>%
  filter(
    !is.na(timeL),
    timeL >= 0,
    !is.na(cea),
    cea > 0
  ) %>%
  mutate(
    log_cea = log(cea)
  ) 


# ============================================================
# 2. Reading the dataset CA 15-3
# ============================================================

ca153 <- read.table(
  "data_timeline_ca_15-3_labs.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

names(ca153)[6] <- "ca153"

ca153 <- ca153 %>%
  rename(timeL = START_DATE) %>%
  mutate(
    timeL = as.numeric(timeL) / 365.25,
    ca153 = as.numeric(ca153)
  ) %>%
  filter(
    !is.na(timeL),
    timeL >= 0,
    !is.na(ca153),
    ca153 > 0
  ) %>%
  mutate(
    log_ca153 = log(ca153)
  )

summary(cea$cea)
summary(ca153$ca153)

# ============================================================
# 3. Reading the dataset Clinical and Patient
# ============================================================

patient <- read.table(
  "data_clinical_patient.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

clinical <- read.table(
  "data_clinical_sample.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)


# ============================================================
# 4. Filtering Breast Cancer
# ============================================================

table(clinical$MSI_TYPE)

clinical <- clinical %>%
  filter(
    CANCER_TYPE == "Breast Cancer"
  )

# head(clinical)


# Identificadores únicos dos pacientes com câncer de mama
inter_cancer <- unique(clinical$PATIENT_ID)


# ============================================================
# 5. Survival data based on patient and clinical
# ============================================================

cancer_patient <- patient %>%
  filter(PATIENT_ID %in% inter_cancer) %>%
  rename(
    timeS = OS_MONTHS,
    delta = OS_STATUS
  ) %>%
  mutate(
    timeS = as.numeric(timeS) / 12,
    delta = ifelse(delta == "1:DECEASED", 1, 0)
  ) %>%
  filter(
    !is.na(timeS),
    !is.na(delta),
    HR == "No",
    HER2 == "No",
    !is.na(CURRENT_AGE_DEID)
    # PRIOR_MED_TO_MSK != "Unknown"
  ) 
dim(cancer_patient)


# ============================================================
# 6. Covariates
# ============================================================

cancer_patient <- cancer_patient %>%
  mutate(
    sex = case_when(
      GENDER == "Female" ~ 1,
      GENDER == "Male" ~ 0
    ),
    
    cat_age_risk = ifelse(CURRENT_AGE_DEID <= 65, 1, 0),
    
    ln = case_when(
      LYMPH_NODES == "No" ~ 0,
      LYMPH_NODES == "Yes" ~ 1,
      LYMPH_NODES == "Unknown" ~ 2
    ),
    
    prior_med = factor(
      case_when(
        PRIOR_MED_TO_MSK == "No prior medications" ~ "No_Prior",
        PRIOR_MED_TO_MSK == "Prior medications to MSK" ~ "Prior",
        PRIOR_MED_TO_MSK == "Unknown" ~ "Unknown"
      ),
      levels = c("No_Prior", "Prior", "Unknown")
    ),
    
    HR = case_when(
      HR == "Yes" ~ 1,
      HR == "No" ~ 0
    ),
    
    HER2 = case_when(
      HER2 == "Yes" ~ 1,
      HER2 == "No" ~ 0
    ),
    
    smoke = case_when(
      SMOKING_PREDICTIONS_3_CLASSES == "Former/Current Smoker" ~ 1,
      SMOKING_PREDICTIONS_3_CLASSES == "Never" ~ 0
    )
  ) 





dim(cancer_patient)

# ============================================================
# 7. id for patients
# ============================================================

stopifnot(
  !anyDuplicated(cancer_patient$PATIENT_ID)
)

cancer_patient <- cancer_patient %>%  
  # filter(prior_med!=2) %>%
  arrange(PATIENT_ID) %>%
  mutate(
    id_p = row_number()
  )  

# ============================================================
# 8. Filtering Biomarkers
# ============================================================

# Identificadores dos pacientes da base clínica
patient_ids <- cancer_patient %>%
  select(PATIENT_ID, id_p)


# ------------------------------------------------------------
# 8.1. CEA
# ------------------------------------------------------------

# Selecionar as covariáveis que serão compartilhadas
covariaveis <- cancer_patient %>%
  select(
    PATIENT_ID,
    id_p,
    sex,
    cat_age_risk,
    ln,
    prior_med,
    PRIOR_MED_TO_MSK,
    HR,
    HER2,
    smoke
  )


cea_long <- cea %>%
  inner_join(
    patient_ids,
    by = "PATIENT_ID"
  )  %>%
  left_join(
    covariaveis,
    by = c("PATIENT_ID", "id_p")
  ) %>%
  group_by(id_p) %>%
  ungroup()


# ------------------------------------------------------------
# 8.2. CA15-3
# ------------------------------------------------------------

ca153_long <- ca153 %>%
  inner_join(
    patient_ids,
    by = "PATIENT_ID"
  )  %>%
  left_join(
    covariaveis,
    by = c("PATIENT_ID", "id_p")
  ) %>%
  group_by(id_p) %>%
  ungroup()


# ------------------------------------------------------------
# 8.3. Patient with both longitudinal measures (CEA and CA 15-3)
# ------------------------------------------------------------

ids_comuns <- intersect(
  unique(cea_long$id_p),
  unique(ca153_long$id_p)
)


# Filtrar os dois biomarcadores
cea_long <- cea_long %>%
  filter(id_p %in% ids_comuns)

ca153_long <- ca153_long %>%
  filter(id_p %in% ids_comuns)


# Atualizar a base clínica
cancer_patient <- cancer_patient %>%
  filter(id_p %in% ids_comuns)


# ------------------------------------------------------------
# 8.4. Number of measurements per patient
# ------------------------------------------------------------

summary_cea <- cea_long %>%
  count(id_p, name = "n_cea")

summary_ca153 <- ca153_long %>%
  count(id_p, name = "n_ca153")

summary_biomarkers <- full_join(
  summary_cea,
  summary_ca153,
  by = "id_p"
)

summary(summary_biomarkers)


kmfit = survfit(Surv(timeS, delta) ~ 1, data = cancer_patient)
plot(kmfit)

ctr = list(
  int.strategy = "eb",
  cfg = TRUE,
  cmin = 0,
  priorFixed = list(mean = 0, prec = 0.01,
                    mean.intercept = 0, prec.intercept = 0.01),
  priorAssoc = list(mean = 0, prec = 0.01),
  priorSRE_ind = list(mean = 0, prec = 0.01),
  baselineHyper = list(
    alpha = list(prior = "normal", param = c(0, 0.01), initial = -1)
  )
)

survpart = joint(
  formSurv = inla.surv(timeS, delta) ~ prior_med,
  basRisk = "dgompertzsurv",
  dataSurv = cancer_patient,
  id = "id_p",
  control = ctr
)

summary(survpart)

dim(cancer_patient)

# ============================================================
# 9. Consistency of the dataset
# ============================================================

# Todos os pacientes dos biomarcadores devem pertencer
# à população de sobrevivência.

stopifnot(
  all(cea_long$PATIENT_ID %in% cancer_patient$PATIENT_ID),
  all(ca153_long$PATIENT_ID %in% cancer_patient$PATIENT_ID)
)

stopifnot(
  all(cea_long$id_p ==
        cancer_patient$id_p[
          match(cea_long$PATIENT_ID, cancer_patient$PATIENT_ID)
        ]),
  
  all(ca153_long$id_p ==
        cancer_patient$id_p[
          match(ca153_long$PATIENT_ID, cancer_patient$PATIENT_ID)
        ])
)


# ============================================================
# 10. Summary of biomarkers
# ============================================================

n_patients <- data.frame(
  
  Dataset = c("Survival", "CEA", "CA15-3"),
  
  N_individuals = c(
    n_distinct(cancer_patient$PATIENT_ID),
    n_distinct(cea_long$PATIENT_ID),
    n_distinct(ca153_long$PATIENT_ID)
  ),
  
  N_observations = c(
    nrow(cancer_patient),
    nrow(cea_long),
    nrow(ca153_long)
  )
)

print(n_patients)


# ============================================================
# 11. Verify patients with no biomarker
# ============================================================

cat(
  "\nPacientes sem CEA:",
  sum(!cancer_patient$PATIENT_ID %in% cea_long$PATIENT_ID),
  "\n"
)

cat(
  "Pacientes sem CA15-3:",
  sum(!cancer_patient$PATIENT_ID %in% ca153_long$PATIENT_ID),
  "\n"
)

cat(
  "Pacientes com ambos:",
  sum(
    cancer_patient$PATIENT_ID %in% cea_long$PATIENT_ID &
      cancer_patient$PATIENT_ID %in% ca153_long$PATIENT_ID
  ),
  "\n"
)

cat(
  "Pacientes com pelo menos um biomarcador:",
  sum(
    cancer_patient$PATIENT_ID %in% cea_long$PATIENT_ID |
      cancer_patient$PATIENT_ID %in% ca153_long$PATIENT_ID
  ),
  "\n"
)




# ============================================================
# 13. Survival fit
# ============================================================

kmfit <- survfit(
  Surv(timeS, delta) ~ 1,
  data = cancer_patient
)

plot(kmfit)



ctr <-   list(
  int.strategy = "eb", ## "eb" for velocity and ccd to generate posterior samples
  cfg = TRUE,
  cmin = 0,
  
  priorFixed = list(mean = 0, prec = 0.01,
                    mean.intercept = 0, prec.intercept = 0.01),
  priorAssoc = list(mean = 0, prec = 0.01),
  
  priorSRE_ind = list(mean = 0, prec = 0.01),
  
  # Wishart for var-cov of random effects.
  priorRandom = list(r = 5, R = 1), 
  
  # PC prior for frailty. 
  # P(sd frailty > 1) = 0.01
  priorFrailty = list(prior = "pc.prec", param = c(1, 0.05)),
  
  baselineHyper = list(
    alpha = list(prior = "normal", param = c(0, 0.01), initial = -1)
  )
)

survpart <- joint(
  formSurv = inla.surv(timeS, delta) ~ 1,
  basRisk = "dgompertzsurv",
  dataSurv = cancer_patient,
  id = "PATIENT_ID",
  control = ctr
)

summary(survpart)


abline(
  h = exp(
    exp(survpart$summary.fixed$mean) /
      survpart$summary.hyperpar$mean
  ),
  col = "darkred",
  lwd = 2
)


# ============================================================
# 15. Survival fit considering frailty
# ============================================================

survfraity <- joint(
  formSurv = inla.surv(timeS, delta) ~ prior_med + (1 | id_p),
  basRisk = "dgompertzsurv",
  dataSurv = cancer_patient,
  id = "id_p",
  control = ctr
)

summary(survfraity)



# ============================================================
# 16. Joint model
# ============================================================

ctr <-   list(
  int.strategy = "eb", ## "eb" for velocity and ccd to generate posterior samples
  cfg = TRUE,
  cmin = 0,
  
  priorFixed = list(mean = 0, prec = 0.01,
                    mean.intercept = 0, prec.intercept = 0.01),
  priorAssoc = list(mean = 0, prec = 0.01),
  
  priorSRE_ind = list(mean = 0, prec = 0.01),
  
  # Wishart for var-cov of random effects.
  priorRandom = list(r = 5, R = 1), 
  
  # PC prior for frailty. 
  # P(sd frailty > 1) = 0.05
  priorFrailty = list(prior = "pc.prec", param = c(1, 0.05)),
  
  baselineHyper = list(
    alpha = list(prior = "normal", param = c(0,1), initial = -1)
  )
)



formsurv = inla.surv(time = timeS, event = delta) ~
  prior_med + (1 | id_p)

form_cea = log_cea ~ timeL + cat_age_risk +  (1 + timeL | id_p)
form_ca153 = log_ca153 ~ timeL + cat_age_risk + (1 + timeL | id_p)


set.seed(123)

joint_dgompertz <- joint(
  formSurv = formsurv,
  basRisk = "dgompertzsurv",
  id = "id_p",
  dataSurv = cancer_patient,
  formLong = list(form_cea, form_ca153),
  family = c("gaussian", "gaussian"),
  dataLong = list(cea_long, ca153_long),
  timeVar = "timeL",
  assoc = c("SRE_ind", "SRE_ind"),
  corLong = TRUE,
  run = TRUE,
  control = ctr
)

summary(joint_dgompertz, sdcor = TRUE, digits = 3)




write.csv2(cancer_patient, "cancer_patient.csv")
write.csv2(cea_long, "cea_long.csv")
write.csv2(ca153_long, "ca153_long.csv")






