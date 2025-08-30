library(patchwork)
library(tidyr)
library(purrr)

plot_trimmed_ensembles <- function(ensemble, explainer, dt, trim_vals = c(NA, 4, 1, 0.2, 0.15, 0.1, 0.05, 0)) {
  plots <- list()

  for (i in seq_along(trim_vals)) {
    trim_val <- trim_vals[i]

    input_mod <- dt %>%
      mutate(
        glm = predict(ensemble$glm_model, select_at(.,predictors), type = "response") %>% as.vector(),
        ens = predict(model = ensemble, dt = select_at(.,predictors), trim = trim_val),
        DrivAge_TILES = ntile(DrivAge, n = 9)
      )

    results <- data.frame(
      actual = dt$ClaimNb,
      homog = mean(dt$ClaimNb),
      glm = predict(ensemble$glm_model, dt %>% select_at(predictors), type = "response") %>% as.vector(),
      ens = predict(model = ensemble, dt = dt %>% select_at(predictors), trim = trim_val)
    ) %>% arrange(actual)

    pb_score <- get_pinball_scores(res = results, target = 'actual',models = colnames(results)) %>%
      pull(ens)

    trim_label <- ifelse(is.na(trim_val), "NA", as.character(trim_val))

    p <- ave_chart(
      df = input_mod,
      actual = "ClaimNb",
      models = c("glm", "ens"),
      x = "DrivAge_TILES",
      exposure = "Exposure"
    ) +
      ylim(0.1, 0.3) +
      geom_line() +
      labs(
        title = paste("Trim =", trim_label),
        subtitle = paste("Pinball (ens):", pb_score)
      )

    plots[[i]] <- p
  }

  # Combine plots into a grid with up to 4 plots per row
  n_cols <- min(2, length(plots))
  n_rows <- ceiling(length(plots) / n_cols)

  plot_grid <- wrap_plots(plots, ncol = n_cols, nrow = n_rows)
  return(plot_grid)
}


correction_corridor <- function(ensemble,
                                explainer,
                                trim_vals = c(NA, 4, 1, 0.2, 0.15, 0.1, 0.05, 0),
                                sample_perc = 0.2,
                                var = NA) {
  
  # Sample data
  df <- explainer$input_frame %>% sample_frac(sample_perc)
  
  # Store optional variable if given
  var_vals <- if (!is.na(var)) df[[var]] else NULL
  
  # Compute GLM predictions once
  glm_pred <- predict(ensemble$glm_model, df, type = "response") %>% as.vector()
  
  # Generate predictions for each trim value
  df_list <- map(trim_vals, function(trim_val) {
    ens_pred <- predict(
      model = ensemble,
      dt = df %>% select(-ClaimNb),
      trim = trim_val
    )
    
    out <- data.frame(
      glm = glm_pred,
      ens = ens_pred,
      trim = ifelse(is.na(trim_val), "NA", as.character(trim_val))
    )
    
    # Add var if provided
    if (!is.null(var_vals)) {
      out[[var]] <- var_vals
    }
    
    return(out)
  })
  
  # Combine all predictions
  df_all <- bind_rows(df_list)
  
  # Start ggplot
  p <- ggplot(df_all, aes(x = glm, y = ens)) +
    {
      if (!is.na(var)) {
        geom_point(aes(color = .data[[var]]), alpha = 0.4)
      } else {
        geom_point(alpha = 0.4)
      }
    } +
    facet_wrap(~ trim, ncol = min(2, length(trim_vals))) +
    labs(
      x = "GLM Prediction",
      y = "Ensemble Prediction",
      title = "Correction Corridor by Trim Value",
      color = if (!is.na(var)) var else NULL
    ) +
    geom_abline(slope = 1,intercept=0)+
    theme_minimal()
  
  return(p)
}

extract_beta_corrections = function(n,explainer){
  
  xvar = explainer$input_frame[n,]
  
  beta_corrections = explainer$shap_wide[n,]
  beta_corrections = beta_corrections[,beta_corrections!=0]
  
  betas = explainer$betas[c('(Intercept)',names(beta_corrections)[-1])] %>% set_names(names(beta_corrections))
  
  return(list(xvar = xvar,
              betas = betas,
              beta_corrections = beta_corrections))
  
}

