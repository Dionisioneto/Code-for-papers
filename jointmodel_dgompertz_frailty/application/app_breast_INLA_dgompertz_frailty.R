rm(list = ls())
library(dplyr)
library(INLA)
library(INLAjoint)
library(survival)

library(ggplot2)
library(broom)


# setwd("C:\\Users\\dadsn\\Documents\\Code-for-papers\\jointmodel_dgompertz_frailty\\data")

ca153_long = read.csv2("ca153_long.csv")
cea_long = read.csv2("cea_long.csv")
cancer_patient = read.csv2("cancer_patient.csv")

cancer_patient$prior_med <- factor(
  cancer_patient$prior_med,
  levels = c("No_Prior", "Prior", "Unknown")
)


# ============================================================
# Non-parametric Kaplan-Meier survival curve
# ============================================================


kmfit = survfit(Surv(timeS, delta) ~ prior_med, data = cancer_patient)
kmfit_tidy = tidy(kmfit)

text = sprintf("%.3f (%.3f; %.3f)", 
               p_pop_est, 
               p_quantiles[1], p_quantiles[2])

ggplot(kmfit_tidy, aes(x = time, y = estimate, color = strata)) +
  geom_step(linewidth = 2) +
  
  scale_color_manual(
    name = "Prior Medication",
    values = c("prior_med=No_Prior" = "steelblue", 
               "prior_med=Prior" = "darkred",
               "prior_med=Unknown" = "orange4"),
    
    labels = c("prior_med=No_Prior" = "No", "prior_med=Prior" = "Yes", "prior_med=Unknown" = "Unknown")
  ) +
  
  scale_y_continuous(
    limits = c(0,1),
    breaks = seq(0, 1, 0.25)) +
  scale_x_continuous(
    limits = c(0,10)) +
  
  labs(
    x = "Time (Years)", 
    y = "Survival probability"
  )  + 
  theme_bw(base_size = 14) +
  theme(
    legend.position = c(0.98, 0.98), 
    legend.justification = c(1, 1), 
    legend.margin = margin(t = 5, r = 10, b = 5, l = 10),
    legend.title = element_text(size = 30),
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 30, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 30,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 30, color = "black"), 
    axis.text.y = element_text(size = 30, color = "black"),
    
    axis.ticks = element_line(linewidth = 1, color = "black")
  )


dim(cancer_patient)
dim(cea_long)
dim(ca153_long)


# ============================================================
# Compute descriptive statistics of biomarkers
# ============================================================

desc_biomarker = function(data, biomarker, id_col, value_col) {
  
  x = data[[value_col]]
  id = data[[id_col]]
  
  tibble(
    Biomarker = biomarker,
    n = sum(!is.na(x)),
    N = n_distinct(id[!is.na(x)]),
    Mean = sprintf("%.3f", mean(x, na.rm = TRUE)),
    SD = sprintf("%.3f", sd(x, na.rm = TRUE)),
    Median = sprintf("%.3f", median(x, na.rm = TRUE)),
    Q1 = sprintf("%.3f", quantile(x, 0.25, na.rm = TRUE, names = FALSE)),
    Q3 = sprintf("%.3f", quantile(x, 0.75, na.rm = TRUE, names = FALSE)),
    Min = sprintf("%.3f", min(x, na.rm = TRUE)),
    Max = sprintf("%.3f", max(x, na.rm = TRUE)),
    P95 = sprintf("%.3f", quantile(x, 0.95, na.rm = TRUE, names = FALSE)),
    Missing_pct = sprintf("%.3f", 100 * mean(is.na(x)))
  )
}

stats_CEA = desc_biomarker(
  cea_long, "cea", "ID", "cea"
)
stats_logCEA = desc_biomarker(
  cea_long, "log_cea", "ID", "log_cea"
)

stats_CEA
stats_logCEA

stats_CA153 = desc_biomarker(
  ca153_long, "ca153", "ID", "ca153"
)
stats_logCA153= desc_biomarker(
  ca153_long, "log_ca153", "ID", "log_ca153"
)

stats_CA153
stats_logCA153


# ============================================================
# Setting the priors and other inla 
# ============================================================

ctrl = list(
  int.strategy = "ccd", ## "eb" for velocity and ccd to generate posterior samples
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
    alpha = list(prior = "normal", param = c(0, 0.01), initial = -1)
  ),
  control = list(num.threads = "1:1")
)

# ============================================================
# Fitting survival with frailty
# ============================================================

set.seed(456)
survpart_frailty = joint(formSurv = inla.surv(time = timeS, event = delta) ~ prior_med  + (1 | id_p), 
                         control=ctrl,
                          basRisk = "dgompertzsurv", 
                          id = "id_p", 
                          dataSurv = cancer_patient)

summary(survpart_frailty, sdcor=T)

# ============================================================
# Fitting joint models
# ============================================================

## Joint model (no frailty)
## Model with gaussian assumptions for the random effects

formsurv = inla.surv(time = timeS, event = delta) ~ prior_med  
form_cea = log_cea ~ timeL + cat_age_risk + (1+timeL|id_p)
form_ca153 = log_ca153 ~ timeL + cat_age_risk  + (1+timeL|id_p)


set.seed(12)
joint_dgompertz_nofrailty = joint(formSurv = formsurv,
                        basRisk = "dgompertzsurv",
                        id = "id_p", dataSurv = cancer_patient,
                        formLong=list(form_cea,form_ca153),
                        family=c("gaussian","gaussian"), dataLong=list(cea_long,ca153_long),
                        timeVar="timeL", assoc=c("SRE_ind","SRE_ind"),
                        corLong=T,run=T, control=ctrl)

## Joint model
## Model with gaussian assumptions for the random effects

formsurv = inla.surv(time = timeS, event = delta) ~ prior_med  + (1 | id_p)
form_cea = log_cea ~ timeL + cat_age_risk + (1+timeL|id_p)
form_ca153 = log_ca153 ~ timeL + cat_age_risk  + (1+timeL|id_p)


set.seed(12)
joint_dgompertz = joint(formSurv = formsurv,
                        basRisk = "dgompertzsurv",
                        id = "id_p", dataSurv = cancer_patient,
                        formLong=list(form_cea,form_ca153),
                        family=c("gaussian","gaussian"), dataLong=list(cea_long,ca153_long),
                        timeVar="timeL", assoc=c("SRE_ind","SRE_ind"),
                        corLong=T,run=T, control=ctrl)

# Frailty
# Survival
round(summary(joint_dgompertz, sdcor = TRUE)$SurvEff[[1]][1,], digits = 3)
round(joint_dgompertz$summary.fixed[1,],digits = 3)
round(summary(joint_dgompertz, sdcor = TRUE)$SurvEff[[1]][3:4,], digits = 3)

round(summary(joint_dgompertz, sdcor = TRUE)$AssocLS, digits = 3)
round(summary(joint_dgompertz, sdcor = TRUE)$ReffListS[[1]],digits = 3)

# Longitudinal
round(summary(joint_dgompertz, sdcor = TRUE)$FixedEff[[1]], digits = 3)
round(summary(joint_dgompertz, sdcor = TRUE)$FixedEff[[2]], digits = 3)

## Var-Cov matrix
round(summary(joint_dgompertz, sdcor = TRUE)$ReffList[[1]], digits = 3)

summary(joint_dgompertz, sdcor=TRUE)

# No frailty
# Survival
round(summary(joint_dgompertz_nofrailty, sdcor = TRUE)$SurvEff[[1]][1,], digits = 3)
round(joint_dgompertz_nofrailty$summary.fixed[1,],digits = 3)
round(summary(joint_dgompertz_nofrailty, sdcor = TRUE)$SurvEff[[1]][3:4,], digits = 3)

round(summary(joint_dgompertz_nofrailty, sdcor = TRUE)$AssocLS, digits = 3)

# Longitudinal
round(summary(joint_dgompertz_nofrailty, sdcor = TRUE)$FixedEff[[1]], digits = 3)
round(summary(joint_dgompertz_nofrailty, sdcor = TRUE)$FixedEff[[2]], digits = 3)

## Var-Cov matrix
round(summary(joint_dgompertz_nofrailty, sdcor = TRUE)$ReffList[[1]], digits = 3)

# Resumo dos resultados
summary(joint_dgompertz_nofrailty, sdcor=TRUE)


# ============================================================
# Generating posterior samples
# ============================================================

set.seed(1234) ## Seed for R
inla.seed = 1234 ## seed for R INLA in C

ns=1000
samples_post = inla.posterior.sample(ns, joint_dgompertz, seed = inla.seed) # For latent

names(joint_dgompertz)
joint_dgompertz$names.fixed
joint_dgompertz$misc$configs$contents

# Defining valid IDs and extracting number of samples
ids_valid1 = 1:nrow(cancer_patient)
ids_valid2 = (nrow(cancer_patient)+1):(2*nrow(cancer_patient))
ids_valid3 = (2*nrow(cancer_patient)+1):(3*nrow(cancer_patient))
ids_valid4 = (3*nrow(cancer_patient)+1):(4*nrow(cancer_patient))


# 1. Extracting scalar parameters across all samples (resulting in vectors of length ns)
alpha_s = sapply(samples_post, function(x) x$hyperpar["alpha parameter for dGompertz-surv[3]"])
mu_s = exp(sapply(samples_post, function(x) x$latent["Intercept_S1:1", 1]))
psi_pm_s = sapply(samples_post, function(x) x$latent["prior_medPrior_S1:1", 1])
psi_unk_s = sapply(samples_post, function(x) x$latent["prior_medUnknown_S1:1", 1])

## Random effects (latent)
call_int_L1 = paste0("IDIntercept_L1:", ids_valid1)
call_slp_L1 = paste0("IDtimeL_L1:", ids_valid2)
call_int_L2 = paste0("IDIntercept_L2:", ids_valid3)
call_slp_L2 = paste0("IDtimeL_L2:", ids_valid4)

int_L1_s = sapply(samples_post, function(x) x$latent[call_int_L1, 1])
slp_L1_s = sapply(samples_post, function(x) x$latent[call_slp_L1, 1])
int_L2_s = sapply(samples_post, function(x) x$latent[call_int_L2, 1])
slp_L2_s = sapply(samples_post, function(x) x$latent[call_slp_L2, 1])


dim(int_L1_s)

# Result: A matrix with 1000 rows (samples) and length(timeS) columns.
# Extracting vector parameters (resulting in matrices of 475 rows x 1000 columns)
# Each column represents one complete posterior sample for all 475 patients

frailty_s = sapply(samples_post, function(x) x$latent[paste0("IDIntercept_S1:", ids_valid1), 1])

gamma_b01_s = sapply(samples_post, function(x) x$hyperpar["Beta for SRE_Intercept_L1_S1"])
gamma_b11_s = sapply(samples_post, function(x) x$hyperpar["Beta for SRE_timeL_L1_S1"])
gamma_b02_s = sapply(samples_post, function(x) x$hyperpar["Beta for SRE_Intercept_L2_S1"])
gamma_b12_s = sapply(samples_post, function(x) x$hyperpar["Beta for SRE_timeL_L2_S1"])

sre_int_L1_weighted = t(t(int_L1_s) * gamma_b01_s)
sre_slp_L1_weighted = t(t(slp_L1_s) * gamma_b11_s)
sre_int_L2_weighted = t(t(int_L2_s) * gamma_b02_s)
sre_slp_L2_weighted = t(t(slp_L2_s) * gamma_b12_s)

# Covariate matrix W
W = as.matrix(cbind((cancer_patient$prior_med=="Prior")*1, (cancer_patient$prior_med=="Unknown")*1))
psis = as.matrix(cbind(psi_pm_s,psi_unk_s))
   
# Matrix multiplication: W (475 x 2) %*% psi_mat (2 x 1000) 
#W_eff = W %*% psi_mat
W_eff = W %*% t(psis)

inner_sum = frailty_s + W_eff + 
  sre_int_L1_weighted + sre_slp_L1_weighted + 
  sre_int_L2_weighted + sre_slp_L2_weighted

ratio_s = mu_s / alpha_s

inner_exp_scaled = t( t(exp(inner_sum)) * ratio_s )

p_cures_t = exp(inner_exp_scaled)
p_cures = t(p_cures_t)

dim(p_cures) 

head(p_cures)
#p_est=colMeans(p_cures)
p_est=apply(p_cures, MARGIN = 2, FUN = mean)
p_pop_est=median(p_est)
# p_pop_est

# mean(p_est[(W[,1]==0) & (W[,2]==0)])
# mean(p_est[W[,1]==1])
# mean(p_est[W[,2]==1])

p_quantiles=quantile(p_est, probs = c(0.025,0.975))

kmfit=survfit(Surv(timeS, delta)~1, data=cancer_patient)
plot(kmfit)
abline(h=p_pop_est, col="blue",lwd=2)




# ============================================================
# Plotting the individual cures
# ============================================================

# prior med  
idx_group1 = W[,1]==1
color_group = "darkred"

# no prior med  
# idx_group1 = (W[,1]==0) & (W[,2]==0)
# color_group = "steelblue"

# unknown  
# idx_group1 = (W[,2]==1)
# color_group = "orange4"


post_pest_group1 = p_est[idx_group1]
ci_pest_group1 = t(apply(p_cures[,idx_group1], MARGIN=2, FUN = quantile, probs = c(0.025,0.975)))
  

df_group1 = data.frame(
  Subject = 1:sum(idx_group1),              
  Probability = post_pest_group1,      
  Lower = ci_pest_group1[,1],   
  Upper = ci_pest_group1[,2]    
)

group_prob_cure = median(df_group1$Probability)
group_prob_cure_ci = quantile(df_group1$Probability, probs=c(0.025,0.975))

# label_text = paste0(
#   "hat(p) == '", sprintf("%.3f", group_prob_cure), "'", 
#   "~'(", sprintf("%.3f", group_prob_cure_ci[1]), "; ", sprintf("%.3f", group_prob_cure_ci[2]), ")'"
# )

label_text = paste0(
  "hat(p) == '", sprintf("%.3f", group_prob_cure), "'"
)

# graph
ggplot(df_group1, aes(x = Subject, y = Probability)) +
  
  # geom_errorbar(aes(ymin = Lower, ymax = Upper), color = "gray55", width = 0) +
  geom_point(color = "black", size = 3) +
  # annotate("rect", xmin = -Inf, xmax = Inf, 
  #          ymin = ci_pest_group1[1], ymax = ci_pest_group1[2], 
  #          fill = color_group, alpha = 0.15) +
  
  # geom_hline(yintercept = group_prob_cure_ci[1], color = color_group, linetype = "dashed", linewidth = 0.9, alpha = 0.6) +
  # geom_hline(yintercept = group_prob_cure_ci[2], color = color_group, linetype = "dashed", linewidth = 0.9, alpha = 0.6) +
  # 
  # # Horizontal line
  geom_hline(yintercept = group_prob_cure, color = color_group, linewidth = 2) +
  
  ylim(c(0,1)) +
  
  # Anotating the man and the credible interval
  annotate(
    "text", 
    x = Inf, y = Inf, 
    label = label_text, 
    parse = TRUE, 
    hjust = 1.25, vjust = 2, 
    color = color_group, 
    size = 15
  ) +
  
  theme_bw(base_size = 18) +
  
  labs(
    y = "Probability of cure"
  ) +
  
  theme(
    legend.position = "top",
    legend.title = element_text(size = 30),
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size = 30, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 30,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 30, color = "black"), 
    axis.text.y = element_text(size = 30, color = "black"),
    
    axis.ticks = element_line(linewidth = 1, color = "black")                   

      )

# ============================================================
# Compute the relative risk reduction for follow-up timeS
# ============================================================

seq_tc = c(0.5, 1, 2, 3, seq(5, 35,5))
minusc_mat = 1-exp(alpha_s %o% seq_tc)


sum_df = data.frame(
  Years  = seq_tc,
  Mean   = apply(minusc_mat, 2, mean),
  Median = apply(minusc_mat, 2, median),
  Lower  = apply(minusc_mat, 2, quantile, probs = 0.025),
  Upper  = apply(minusc_mat, 2, quantile, probs = 0.975)
)

# ============================================================
# Plotting the relative risk reduction for follow-up timeS
# ============================================================

ggplot(sum_df, aes(x = Years)) +

  # geom_errorbar(
  #   aes(ymin = Lower, ymax = Upper),
  #   width = 0,
  #   color = "grey50",
  #   linewidth = 1
  # ) +
  
  geom_line(
    aes(y = Median),
    color = "steelblue",
    alpha=0.5,
    linewidth = 1.5,
    linetype = "solid"
  ) +
  
  # Median points
  geom_point(
    aes(y = Median, shape = "Median"),
    color = "steelblue",
    size = 5
  ) +
  
  geom_vline(
    xintercept = max(cancer_patient$timeS),
    linetype = "dashed",
    color = "black",
    linewidth = 1.5
  ) +
  
  scale_shape_manual(
    values = c("Mean" = 17, "Median" = 16)
  ) +
  
  scale_y_continuous(breaks = seq(0, 1, by = 0.1), labels = scales::percent)+
  
  scale_x_continuous(
    breaks = sum_df$Years[sum_df$Years != 0.5],
    labels = function(x) as.integer(x)
  ) +
  
  labs(
    x = "Time (Years)",
    y = "Risk reduction 100(1-r)%",
    shape = NULL
  )  +
  theme_bw(base_size = 18) +
  

  theme(
    legend.position = c(0.85, 0.1),
    legend.title = element_text(size = 30),
    legend.background = element_rect(fill = NA, color = NA), 
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size =32, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 32,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 30, color = "black"), 
    axis.text.y = element_text(size = 30, color = "black"),
    
    axis.ticks = element_line(linewidth = 1.1, color = "black") 
  )


arrays_survtc = array(NA,dim=c(ns, nrow(W), length(seq_tc)))

# ============================================================
# Defective survival function
# ============================================================

for(s in 1:ns){
  for(i in 1:nrow(W)){
    for(j in 1:length(seq_tc)){
      arrays_survtc[s,i,j] = exp(inner_exp_scaled[i,s]*(1 - exp(seq_tc[j]*alpha_s[s])))
    }
  }
}

dim(arrays_survtc)


survs_avg = lapply(1:length(seq_tc), function(j) {
  apply(arrays_survtc[,,j], 2, mean)
})


names(survs_avg) = 1:length(seq_tc)

df_box = stack(survs_avg)

colnames(df_box) = c("Mean", "Group")

df_box$Group = factor(df_box$Group, levels = 1:length(seq_tc))

my_blues = colorRampPalette(c("#E0F3F8", "#1E88F9"))(length(seq_tc))

# ============================================================
# Boxplots of probability of cure over clinical timepoints
# ============================================================

ggplot(df_box, aes(x = Group, y = Mean, fill = Group)) +
  
  geom_boxplot(show.legend = FALSE) +
  labs(
    x = "Time (Years)",
    y = "Survival probability") +
  
  scale_x_discrete(
    labels = seq_tc
  ) +
  
  geom_hline(yintercept = p_pop_est,
             linetype = "dashed",
             color = "darkred", linewidth = 1.2) +
  
  annotate(
    "text", 
    x = 11,               
    y = Inf,              
    label = paste0("hat(p) == ", sprintf("%.3f", p_pop_est)), 
    vjust = 2,            
    hjust = 1.2,           
    color = "darkred",                
    fontface = "bold",
    size = 12,
    parse = TRUE          
  ) +
  theme_bw(base_size = 22) +
  

  theme(
    legend.position = c(0.12, 0.5),
    legend.title = element_text(size = 30),
    legend.background = element_rect(fill = NA, color = NA), 
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size =30, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 30,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 30, color = "black"), 
    axis.text.y = element_text(size = 30, color = "black"),
    
    axis.ticks = element_line(linewidth = 1.1, color = "black") 
  ) +
  scale_fill_manual(values = my_blues)

# ============================================================
# Showing examples of Corollary 1
# ============================================================

# individuals censored (possible cure)
#p_est[which((cancer_patient$delta == 0) & (cancer_patient$prior_med == "No_Prior"))]
# p_est[which((cancer_patient$delta == 0) & (cancer_patient$prior_med == "Prior"))]

#p_est[W[,1]==1]



## visualizing the longitudinal biomarkers
# id_chosen= 356 # (prior)
id_chosen=219 # (no prior)

cancer_patient[id_chosen,] %>% dplyr::select(timeS, delta, prior_med)

p_est[id_chosen]

id_pchosen = unique(cancer_patient$id_p)[id_chosen]
dadoslong1_idp = cea_long[cea_long$id_p == id_pchosen, ]
dadoslong2_idp = ca153_long[ca153_long$id_p == id_pchosen,]

plot(dadoslong2_idp$timeL, dadoslong2_idp$log_cea)
plot(dadoslong2_idp$timeL, dadoslong2_idp$log_ca153)

last_time_idp = as.numeric(cancer_patient[id_chosen,] %>% dplyr::select(timeS))

time_eval = seq(0,35, 0.1)

idp_survtc = matrix(NA,nrow=ns,ncol=length(time_eval))


for(s in 1:ns){
    for(j in 1:length(time_eval)){
      idp_survtc[s,j] = exp(inner_exp_scaled[id_chosen,s]*(1 - exp(time_eval[j]*alpha_s[s])))
    }
}

head(idp_survtc)

surv_mean_idp = colMeans(idp_survtc)

plot(time_eval, surv_mean_idp, ylim=c(0,1), type="l", lwd=2)
abline(h=p_est[id_chosen], col="red")


df1 = data.frame(
  time_eval = time_eval,
  surv_mean_idp = surv_mean_idp
)

ggplot(df1, aes(x = time_eval, y = surv_mean_idp)) +
  geom_line(linewidth = 1.5) +
  geom_hline(
    yintercept = p_est[id_chosen],
    color = "darkred",
    linewidth = 1.2
  ) +
  ylim(0, 1) + 
  annotate(
    "text", 
    x = Inf, y = Inf, 
    label = paste0(
      "hat(p)[", id_chosen, "] == \"",
      sprintf("%.3f", as.numeric(p_est[id_chosen])),
      "\""
    ),
    parse = TRUE, 
    hjust = 1.2, vjust = 1.5,
    color = "darkred", 
    size = 10
  ) +
  geom_vline(
    xintercept = last_time_idp, 
    color = "black", 
    linewidth = 1.2, 
    linetype = "dashed",
    alpha = 0.6
  ) +
  
  # scale_x_continuous(breaks = c(0,round(last_time_idp,1), seq(5,35,5)) ,
  #                    labels =c(0,round(last_time_idp,1), seq(5,35,5))) +
  
  scale_x_continuous(breaks = c(0,round(last_time_idp,1), seq(10,35,5)) ,
                      labels =c(0,round(last_time_idp,1), seq(10,35,5))) +
  # scale_x_continuous(
  #   breaks = function(x) {
  #     b <- unique(c(
  #       seq(
  #         from = ceiling(min(x) / 5) * 5,
  #         to = floor(max(x) / 5) * 5,
  #         by = 5
  #       ),
  #       last_time_idp
  #     ))
  #     sort(b[b != 5])
  #   },
  #   labels = function(b) {
  #     ifelse(
  #       b == last_time_idp,
  #       sprintf("%.1f", b),
  #       as.character(b)
  #     )
  #   }
  # ) +
  labs(
    x = "Time (Years)", 
    y = bquote(S[.(id_chosen)]~"(Time)")
  ) + 
  theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 32),
    legend.background = element_rect(fill = NA, color = NA), 
    legend.text  = element_text(size = 32),
    strip.text   = element_text(size = 32),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size =32, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 32,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 26, color = "black"), 
    axis.text.y = element_text(size = 26, color = "black"),
    
    axis.ticks = element_line(linewidth = 1.1, color = "black") 
  )


# ============================================================
# Showing examples of Corollary 2
# ============================================================


c_eval = seq(1,0, length=200)
idp_survtc2 = matrix(NA,nrow=ns,ncol=length(c_eval))
for(s in 1:ns){
for(j in 1:length(c_eval)){
idp_survtc2[s,j] = p_cures[s,id_chosen]^(1-c_eval[j])
}
}
head(idp_survtc2)
colMeans(idp_survtc2)
surv_mean_idp2 = colMeans(idp_survtc2)

plot(1-c_eval, surv_mean_idp2, ylim=c(0,1), type="l", lwd=2)
abline(h=p_est[id_chosen], col="red")

c_lastime_idp = rep(NA,length(alpha_s))
for(s in 1:length(alpha_s)){
  c_lastime_idp[s] = exp(last_time_idp*alpha_s[s])
}



mean_val = mean(1 - c_lastime_idp)
ci_lower = quantile(1 - c_lastime_idp, probs = 0.0275) 
ci_upper = quantile(1 - c_lastime_idp, probs = 0.975)

df2 = data.frame(
  time_eval = 1 - c_eval,
  surv_mean_idp = surv_mean_idp2
)

y_mean = approx(x = df2$time_eval, y = df2$surv_mean_idp, xout = mean_val)$y
y_lower = approx(x = df2$time_eval, y = df2$surv_mean_idp, xout = ci_lower)$y
y_upper = approx(x = df2$time_eval, y = df2$surv_mean_idp, xout = ci_upper)$y

p_lab = sprintf("%.3f", as.numeric(p_est[id_chosen]))

my_y_breaks = round(sort(unique(c(seq(0, 1, by = 0.25), y_mean, y_lower, y_upper))), 3)

my_y_breaks = my_y_breaks[my_y_breaks != 0.5]


ggplot(df2, aes(x = time_eval, y = surv_mean_idp)) +
  annotate(
    "rect",
    xmin = ci_lower, xmax = ci_upper,
    ymin = -Inf, ymax = Inf,
    fill = "grey10", alpha = 0.2  
  ) +
  
  geom_line(linewidth = 1.5) +
  geom_hline(yintercept = p_est[id_chosen], color = "darkred", linewidth = 1.5) +
  
  geom_segment(aes(x = 0, xend = mean_val, y = y_mean, yend = y_mean), 
               color = "black", linetype = "dashed", linewidth = 1.2, alpha = 0.6) +
  geom_segment(aes(x = 0, xend = ci_lower, y = y_lower, yend = y_lower), 
               color = "grey40", linetype = "dotted", linewidth = 1) +
  geom_segment(aes(x = 0, xend = ci_upper, y = y_upper, yend = y_upper), 
               color = "grey40", linetype = "dotted", linewidth = 1) +
  
  geom_point(aes(x = mean_val, y = y_mean), size = 4, color = "black") +
  geom_point(aes(x = ci_lower, y = y_lower), size = 3, color = "grey40") +
  geom_point(aes(x = ci_upper, y = y_upper), size = 3, color = "grey40") +
  
  geom_vline(xintercept = mean_val, color = "black", linewidth = 1.2, linetype = "dashed", alpha = 0.6) +
  
  scale_y_continuous(limits = c(0, 1), breaks = my_y_breaks) +
  
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.10),
    labels = function(x) sprintf("%.0f", x * 100)
  ) +
  
  annotate(
    "text", x = Inf, y = Inf, 
    label = paste0("hat(p)[", id_chosen, "] == \"", p_lab, "\""), 
    parse = TRUE, hjust = 1.16, vjust = 3, color = "darkred", size = 9
  ) +
  
  annotate(
    "text", x = Inf, y = Inf, 
    label = sprintf("%.3f (%.3f; %.3f)", 100*mean_val, 100*ci_lower, 100*ci_upper), 
    parse = FALSE, hjust = 1.04, vjust = 2.7, 
    color = "grey40", 
    size = 9
  ) +
  
  labs(
    x = "Risk reduction percentage 100(1-r)%",
    y = bquote(S[.(id_chosen)] == p[.(id_chosen)]^(1-r)) 
  ) +
  theme_bw(base_size = 22) +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 30),
    legend.background = element_rect(fill = NA, color = NA), 
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size = 30, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 30,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 26, color = "black"), 
    axis.text.y = element_text(size = 26, color = "black"),
    
    axis.ticks = element_line(linewidth = 1.1, color = "black") 
  )


################
## Longitudinal plots
################

# ids_valid1 = 1:nrow(cancer_patient)
# ids_valid2 = (nrow(cancer_patient)+1):(2*nrow(cancer_patient))
# ids_valid3 = (2*nrow(cancer_patient)+1):(3*nrow(cancer_patient))
# ids_valid4 = (3*nrow(cancer_patient)+1):(4*nrow(cancer_patient))

min(ids_valid1);max(ids_valid1)

#joint_dgompertz$misc$configs$contents
#summary(joint_dgompertz, sdcor = TRUE)$ReffList[[1]]

## INLA make copies of the object
## taking the 
call_int_L1 = paste0("IDIntercept_L1:", ids_valid1)
call_slp_L1 = paste0("IDtimeL_L1:", ids_valid2)
call_int_L2 = paste0("IDIntercept_L2:", ids_valid3)
call_slp_L2 = paste0("IDtimeL_L2:", ids_valid4)

int_L1_s = sapply(samples_post, function(x) x$latent[call_int_L1, 1])
slp_L1_s = sapply(samples_post, function(x) x$latent[call_slp_L1, 1])
int_L2_s = sapply(samples_post, function(x) x$latent[call_int_L2, 1])
slp_L2_s = sapply(samples_post, function(x) x$latent[call_slp_L2, 1])

dim(int_L1_s)

beta01_s = sapply(samples_post, function(x) x$latent["Intercept_L1:1",1])
beta11_s = sapply(samples_post, function(x) x$latent["timeL_L1:1",1])
beta21_s = sapply(samples_post, function(x) x$latent["cat_age_risk_L1:1",1])

beta02_s = sapply(samples_post, function(x) x$latent["Intercept_L2:1",1])
beta12_s = sapply(samples_post, function(x) x$latent["timeL_L2:1",1])
beta22_s = sapply(samples_post, function(x) x$latent["cat_age_risk_L2:1",1])


## L1 (CEA)
# sd_int1_amostra = apply(int_L1_s, 2, sd)
# mean(sd_int1_amostra)
# sd(sd_int1_amostra)
# quantile(sd_int1_amostra, c(0.025, 0.5, 0.975))
# 
# sd_slp1_amostra = apply(slp_L1_s, 2, sd)
# mean(sd_slp1_amostra)
# sd(sd_slp1_amostra)
# quantile(sd_slp1_amostra, c(0.025, 0.5, 0.975))

## L2 (CA 15-3)
# summary(joint_dgompertz, sdcor = TRUE)$ReffList[[1]]
# 
# sd_int2_amostra <- apply(int_L2_s, 2, sd)
# mean(sd_int2_amostra)
# sd(sd_int2_amostra)
# quantile(sd_int2_amostra, c(0.025, 0.5, 0.975))
# 
# sd_slp2_amostra <- apply(slp_L2_s, 2, sd)
# mean(sd_slp2_amostra)
# sd(sd_slp2_amostra)
# quantile(sd_slp2_amostra, c(0.025, 0.5, 0.975))


id_pchosen = unique(cancer_patient$id_p)[id_chosen]

dadoslong1_idp = cea_long[cea_long$id_p == id_pchosen, ]
dadoslong2_idp = ca153_long[ca153_long$id_p == id_pchosen, ]

X11 = dadoslong1_idp %>% pull(cat_age_risk) %>% .[1]
X12 = dadoslong2_idp %>% pull(HR) %>% .[1]

# max(cancer_patient$timeS)
# timeL_seq = seq(0, 5, length = 100) # prior
timeL_seq = seq(0, 10, length = 100) # no prior

## Longitudinal 1
m_cea = sapply(timeL_seq, function(t) {
  (beta01_s + int_L1_s[id_chosen, ]) + 
    (beta11_s + slp_L1_s[id_chosen, ]) * t + 
    (beta21_s * as.numeric(X11)) 
})


dim(m_cea)

mean_id1 = apply(m_cea, MARGIN=2, FUN = mean)
cilower_id1 = apply(m_cea, MARGIN=2, FUN = quantile, probs = 0.025)
ciupper_id1 = apply(m_cea, MARGIN=2, FUN = quantile, probs = 0.975)

## making graphs
last_time_idp = as.numeric(cancer_patient[id_chosen,] %>% dplyr::select(timeS))
last_time_idp = round(last_time_idp,2)


pred_data = data.frame(
  timeL_seq = timeL_seq,
  mean_id1 = mean_id1,
  cilower_id1 = cilower_id1,
  ciupper_id1 = ciupper_id1
)


# meus_breaks = c(3, 4, last_time_idp, 6, 7, 8, 9, 10)
# meus_labels = c("3", "4",last_time_idp, "6", "7", "8", "9","10")

# meus_breaks = c(0, 0.5, 1, last_time_idp,2, 3, 4, 5)
# meus_labels = c("0","0.5", "1", last_time_idp, "2", "3", "4", "5")


ggplot(data = dadoslong1_idp, aes(x = timeL, y = log_cea)) +

  geom_point(size=4) +
  
  geom_ribbon(
    data = pred_data,
    aes(
      x = timeL_seq,
      ymin = cilower_id1,
      ymax = ciupper_id1
    ),
    inherit.aes = FALSE,
    fill = "steelblue",
    alpha = 0.25
  ) +
  
  geom_line(
    data = pred_data,
    aes(x = timeL_seq, y = mean_id1),
    inherit.aes = FALSE,
    color = "steelblue",
    linewidth = 1.5
  ) +
  
  # coord_cartesian( ylim = c(0, 1)) +
  
  geom_vline(
    xintercept = last_time_idp,
    linetype = "dashed",
    color = "grey50",
    linewidth = 1.5
  ) +
  
  # scale_x_continuous(
  #   # limits = c(0,5),
  #   breaks = meus_breaks,
  #   labels = meus_labels
  # )  +
  
  

  labs(
    x = "Time (Years)", 
    y = bquote("Log CEA"[.(id_chosen)]) 
  ) +
  
  theme_bw(base_size = 22) +
  
  theme(
    legend.position = "top",
    legend.title = element_text(size = 30),
    legend.background = element_rect(fill = NA, color = NA), 
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size = 30, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 30,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 26, color = "black"), 
    axis.text.y = element_text(size = 26, color = "black"),
    
    axis.ticks = element_line(linewidth = 1.1, color = "black") 
  )


## Longitudinal 2
m_ca153 = sapply(timeL_seq, function(t) {
  (beta02_s + int_L2_s[id_chosen, ]) + 
    (beta12_s + slp_L2_s[id_chosen, ]) * t + 
    (beta22_s * as.numeric(X12)) 
})


dim(m_ca153)

mean_id2 = apply(m_ca153, MARGIN=2, FUN = mean)
cilower_id2 = apply(m_ca153, MARGIN=2, FUN = quantile, probs = 0.025)
ciupper_id2 = apply(m_ca153, MARGIN=2, FUN = quantile, probs = 0.975)



pred_data2 = data.frame(
  timeL_seq = timeL_seq,
  mean_id2 = mean_id2,
  cilower_id2 = cilower_id2,
  ciupper_id2 = ciupper_id2
)


ggplot(data = dadoslong2_idp, aes(x = timeL, y = log_ca153)) +
  
  geom_point(size=4) +
  
  geom_ribbon(
    data = pred_data2,
    aes(
      x = timeL_seq,
      ymin = cilower_id2,
      ymax = ciupper_id2
    ),
    inherit.aes = FALSE,
    fill = "steelblue",
    alpha = 0.25
  ) +
  
  geom_line(
    data = pred_data2,
    aes(x = timeL_seq, y = mean_id2),
    inherit.aes = FALSE,
    color = "steelblue",
    linewidth = 1.5
  ) +
  
  # scale_x_continuous(
  #   limits = c(0,20),
  #   breaks = meus_breaks,
  #   labels = meus_labels
  # )  +
  
  theme_bw(base_size = 22) +
  
  geom_vline(
    xintercept = last_time_idp,
    linetype = "dashed",
    color = "grey50",
    linewidth = 1.5
  ) +
  
  labs(
    x = "Time (Years)", 
    y = bquote("Log CA 15-3"[.(id_chosen)]) 
  ) +
  
  theme(
    legend.position = "top",
    legend.title = element_text(size = 30),
    legend.background = element_rect(fill = NA, color = NA), 
    legend.text  = element_text(size = 30),
    strip.text   = element_text(size = 30),
    panel.grid.minor = element_blank(),
    
    axis.title.x = element_text(size = 30, margin = margin(t = 15)), 
    axis.title.y = element_text(size = 30,  margin = margin(r = 15)), 
    
    axis.text.x = element_text(size = 26, color = "black"), 
    axis.text.y = element_text(size = 26, color = "black"),
    
    axis.ticks = element_line(linewidth = 1.1, color = "black") 
  )


