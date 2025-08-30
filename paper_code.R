library(xgboost)
library(tidyverse)
source("functions.R")
source("extra_functions.R")
select=dplyr::select
library(patchwork)
set.seed(1)

# -------------------- data --------------------

load("freMTPL2freq.rda")

mtpl = freMTPL2freq %>% 
  mutate(ClaimNb = ClaimNb/Exposure,
         VehAge = pmin(VehAge,50),
         ClaimNb = pmin(ClaimNb,quantile(ClaimNb,0.999))) %>% 
  select(-IDpol)

split = sample(c("train", "validate", "test"), size = nrow(mtpl), replace = TRUE, prob = c(0.7, 0.15, 0.15))
splits = lapply(c("train", "validate", "test"),FUN = function(x){mtpl[split==x,]}) %>% set_names(c("train", "validate", "test"))

predictors = colnames(splits$train)[-c(1,2)]
response = colnames(splits$train)[1]

# -------------------- glm --------------------

formula = as.formula(paste(response, "~", paste(predictors, collapse = " + ")))

base_glm = glm(formula, data = splits$train %>% select_at(c(response,predictors)), family = poisson())

# -------------------- XGB --------------------

XGB_model = train_XGB(x = splits$train %>% select_at(predictors),
                      y = splits$train$ClaimNb,
                      vdt = list(x = splits$validate %>% select_at(predictors),
                                 y = splits$validate$ClaimNb),
                      params = list(
                        objective = "count:poisson",
                        eval_metric = "poisson-nloglik"))

# -------------------- IBLM --------------------

IBLM = train_multipl_GLM_XGB(
  glm_model = base_glm,
  params = list(
    # eta = 0.25,
    # max_depth = 3,
    # subsample = 0.5,
    # colsample_bytree = 0.5,
    # base_score = 1,
    objective = "count:poisson",
    eval_metric = "poisson-nloglik"),
  x = splits$train %>% select_at(predictors),
  y = splits$train$ClaimNb,
  vdt = list(x_val = splits$validate %>% select_at(predictors),
             y_val = splits$validate$ClaimNb))

explainer = explain(x = IBLM,d = splits$test %>% select(-Exposure) %>% sample_frac(0.2))

# -------------------- EXHIBITS --------------------

test_results = splits$test %>% 
  mutate(homog = mean(splits$train$ClaimNb),
         GLM = predict(base_glm,splits$test %>% select_at(predictors),type="response") %>% as.vector(),
         XGB = predict(XGB_model,xgb.DMatrix(data.matrix(splits$test %>% select_at(predictors)))),
         IBLM = predict(model = IBLM,
                        dt = splits$test %>% select_at(predictors)))

# 4.2.1
get_pinball_scores(res = test_results,models = c("homog","GLM","XGB","IBLM"),return_both = T)

# 4.2.2.
ave_chart(df = test_results %>% mutate(DrivAge_TILES = cut(DrivAge,
                                                           breaks = (6:33)*3,
                                                           include.lowest = TRUE,
                                                           ordered_result = TRUE)),
          actual = "ClaimNb",
          models = c("GLM","XGB","IBLM"),
          exposure = "Exposure",
          x = "DrivAge_TILES")+
  geom_line()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  ggtitle("DrivAge - Actual vs Expected")+
  xlab("")+
  ylab("Frequancy")


# 4.3.1
extract_beta_corrections(n = 3,explainer = explainer)

# 4.4.1
explainer$overall_correction()

# 4.4.2
beta_corr_densities_cont = lapply(c("VehPower","DrivAge","BonusMalus","Density","VehAge"),
                                  explainer$shap_correction_density) %>% 
  lapply(function(x){x+xlim(-0.025,0.025)})

(beta_corr_densities_cont[[1]] | beta_corr_densities_cont[[2]]) /
  (beta_corr_densities_cont[[3]] | beta_corr_densities_cont[[4]]+xlim(-0.0005,0.0005)) /
  (beta_corr_densities_cont[[5]]+xlim(-0.1,0))

# 4.4.3
beta_corr_densities_area = lapply(names(explainer$betas)[2:6],explainer$shap_correction_density)
patchwork::wrap_plots(beta_corr_densities_area,ncol = 2,axis_titles = "collect")

# 4.4.4
beta_corr_densities_vehbrand = lapply(names(explainer$betas)[11:20],explainer$shap_correction_density) %>% 
  lapply(FUN = function(x){x+xlim(-0.5,0.65)})
patchwork::wrap_plots(beta_corr_densities_vehbrand,ncol = 2,axis_titles = "collect")

# 4.4.5
intercept_analysis = explainer$shap_intercept
intercept_analysis$overall_density

# 4.4.6.
intercept_analysis$grouped_density+xlim(-2.8,-2.4)

# 4.5.1.
explainer$shap_correction_scatter(varname = "DrivAge",color = "BonusMalus")

# 4.5.2.
explainer$shap_correction_scatter(varname = "VehAge",color = "VehGas")+scale_color_manual(values = c("red", "blue"))

# Appendix
# -------------------- trim vs AvE and performance --------------------
correction_corridor(ensemble = IBLM,
                    explainer = explainer,
                    var = "BonusMalus",
                    trim_vals = c(NA, 1, 0.1, 0))

plot_trimmed_ensembles(ensemble = IBLM,
                       explainer = explainer,
                       dt = splits$test,
                       trim_vals = c(NA, 1, 0.1, 0))

