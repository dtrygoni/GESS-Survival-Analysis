library(prodlim)
################## Dataset ################
load('./Dataset.Rda')
data<-all_cause_SNP_filtered_6year
rm(all_cause_SNP_filtered_6year)
################## Load models ############
load('./Data_driven_Clinical_model.Rda')
data_driven_clinical<-final_cox

load('./Data_driven_SNP_model.Rda')
data_driven_snp<-final_cox

load('./SYNTAX_model.Rda')
syntax_model<-final_cox

load('./SYNTAX_SNP_model.Rda')
syntax_snp_model<-final_cox

load('./SYNTAXII_model.Rda')
syntaxII_model<-final_cox

load('./SYNTAXII_SNP_model.Rda')
syntaxII_snp_model<-final_cox


Models<-list('Data driven clinical'=data_driven_clinical,'Data driven clinical+SNP'=data_driven_snp,
             'SYNTAX'=syntax_model,'SYNTAX+SNP'=syntax_snp_model,'SYNTAXII'=syntaxII_model,'SYNTAXII+SNP'=syntaxII_snp_model)

# Fixed-formula bootstrap for the GESS survival analysis.
# Usage from the directory with the .Rda files:
# Rscript bootstrap_optimism.R [B=1000] [DEATH_LABEL]
# Supply DEATH_LABEL if Event is not coded 0/1 (for example, 2 for 1/2 coding).
# Requires: survival, survAUC, timeROC.

library(survival)

prepare_data <- function(data, death_label) {
  if (!is.data.frame(data) || !all(c("Time", "Event") %in% names(data))) {
    stop("Dataset must be a data frame with Time and Event columns.")
  }
  if (!is.numeric(data$Time) || any(!is.finite(data$Time)) || any(data$Time < 0)) {
    stop("Time must be finite, nonnegative follow-up in days.")
  }
  event_labels <- as.character(data$Event)
  labels <- sort(unique(event_labels))
  if (anyNA(event_labels) || length(labels) != 2L) {
    stop("Event must contain exactly two observed labels and no missing values.")
  }
  if (is.null(death_label) && identical(labels, c("0", "1"))) death_label <- "1"
  if (length(death_label) != 1L || !death_label %in% labels) {
    stop("Specify death_label (the second command-line argument). Observed: ",
         paste(labels, collapse = ", "))
  }
  data$Event <- as.integer(event_labels == death_label)
  message("Analysis data: ", nrow(data), " patients, ", sum(data$Event),
          " deaths (Event label: ", death_label, ").")
  if (nrow(data) != 529L || sum(data$Event) != 107L) {
    warning("These counts differ from the manuscript (529 patients, 107 deaths). ",
            "Confirm the data and event coding before reporting results.",
            call. = FALSE)
  }
  data
}

# These time settings match COX_model_comparison.R in the GESS repository.
auc_days <- c(360, 1080, 1800)
iauc_days <- seq(300, 2000, by = 100)
discrimination_metrics <- c("C_index", "iAUC", "AUC_1y", "AUC_3y", "AUC_5y")
metric_names <- c(discrimination_metrics, "IBS")

# Use the Additional_metrics_cox.R grid and explicitly include its IBS endpoint.
ibs_horizon <- 1800
ibs_days <- c(seq(60, ibs_horizon, by = 120), ibs_horizon)


prepare_scoring_sample <- function(data) {
  outcome <- Surv(data$Time, data$Event)
  km <- survfit(outcome ~ 1)
  list(
    data = data,
    outcome = outcome,
    survival = summary(km, times = iauc_days, extend = TRUE)$surv
  )
}

score_model <- function(lp_train, train, lp_eval, evaluation) {
  if (any(!is.finite(lp_train)) || any(!is.finite(lp_eval))) {
    stop("Non-finite predicted risk score.")
  }
  data <- evaluation$data
  c_index <- concordance(
    Surv(Time, Event) ~ lp_eval, data = data, reverse = TRUE, timewt = "n"
  )$concordance
  
  # AUC.cd takes the estimation sample and the scoring sample separately.
  auc_curve <- survAUC::AUC.cd(
    train$outcome, evaluation$outcome, lp_train, lp_eval, times = iauc_days
  )
  iauc <- survAUC::IntAUC(
    AUC = auc_curve$auc, times = auc_curve$times, S = evaluation$survival,
    tmax = max(iauc_days), auc.type = "cumulative"
  )
  roc <- timeROC::timeROC(
    T = data$Time, delta = data$Event, marker = lp_eval, cause = 1,
    weighting = "marginal", times = auc_days, ROC = FALSE, iid = FALSE
  )
  auc_at_horizons <- roc$AUC[match(auc_days, roc$times)]
  setNames(c(c_index, iauc, auc_at_horizons), discrimination_metrics)
}

fit_and_score <- function(original_fit, train, original = train) {
  fit <- withCallingHandlers(
    coxph(formula(original_fit), data = train$data, ties = original_fit$method,
          na.action = na.fail, singular.ok = FALSE, x = TRUE, y = TRUE, model = TRUE),
    warning = function(w) stop(conditionMessage(w), call. = FALSE)
  )
  if (any(!is.finite(coef(fit)))) stop("Non-finite Cox coefficient.")
  lp_train <- predict(fit, newdata = train$data, type = "lp", reference = "sample")
  in_sample <- score_model(lp_train, train, lp_train, train)
  
  if (identical(train, original)) {
    return(list(fit = fit, in_sample = in_sample, original = in_sample))
  }
  lp_original <- predict(
    fit, newdata = original$data, type = "lp", reference = "sample"
  )
  list(
    fit = fit,
    in_sample = in_sample,
    original = score_model(lp_train, train, lp_original, original)
  )
}
score_ibs_pair <- function(fits, train, evaluation) {
  if (max(evaluation$data$Time) < ibs_horizon) {
    stop("Evaluation follow-up does not reach the IBS horizon.")
  }
  # Preserve the original pair-specific Cox censoring model, using the
  # augmented formula for the weights of both prediction models.
  cox_formula <- formula(fits[[2]])
  names(fits) <- c("baseline", "augmented")
  curve <- withCallingHandlers(
    pec::pec(
      object = fits, formula = cox_formula, data = evaluation$data,
      traindata = train$data, times = ibs_days, exact = FALSE,
      cens.model = "cox", splitMethod = "none", reference = FALSE, verbose = FALSE
    ),
    warning = function(w) {
      if (grepl("converg|infinite|singular", conditionMessage(w), ignore.case = TRUE)) {
        stop(conditionMessage(w), call. = FALSE)
      }
    }
  )
  scores <- as.numeric(pec::crps(
    curve, models = names(fits), what = "AppErr", times = ibs_horizon, start = 0
  ))
  if (length(scores) != 2L || any(!is.finite(scores))) {
    stop("IBS is undefined for the baseline or augmented model.")
  }
  scores
}


bootstrap_optimism <- function(data, Models, B = 1000L, death_label = NULL,
                               seed = 123) {
  for (pkg in c("survAUC", "timeROC", "pec")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install R package: ", pkg)
  }
  if (length(B) != 1L || !is.finite(B) || B < 2 || B != floor(B)) {
    stop("B must be an integer of at least 2.")
  }
  pairs <- list(
    "Data-driven clinical" = c("Data driven clinical", "Data driven clinical+SNP"),
    "SYNTAX" = c("SYNTAX", "SYNTAX+SNP"),
    "SYNTAX II" = c("SYNTAXII", "SYNTAXII+SNP")
  )
  model_names <- unlist(pairs, use.names = FALSE)
  if (!all(model_names %in% names(Models))) {
    stop("Missing saved model(s): ",
         paste(setdiff(model_names, names(Models)), collapse = ", "))
  }
  models <- Models[model_names]
  if (!all(vapply(models, inherits, logical(1), "coxph"))) {
    stop("All six model objects must be Cox fits.")
  }
  data <- prepare_data(data, death_label)
  original <- prepare_scoring_sample(data)
  
  # Recompute apparent estimates on the exact dataset used for the bootstrap.
  apparent_scores <- lapply(models, fit_and_score, train = original)
  apparent_fits <- lapply(apparent_scores, `[[`, "fit")
  apparent <- rbind(vapply(apparent_scores, `[[`,
                           numeric(length(discrimination_metrics)), "in_sample"),
                    IBS = NA_real_)
  rownames(apparent) <- metric_names
  for (pair in pairs) {
    apparent["IBS", pair] <- score_ibs_pair(apparent_fits[pair], original, original)
  }
  if (any(!is.finite(apparent))) {
    stop("An apparent metric is undefined. Check event coding and time horizons.")
  }
  
  optimism_draws <- array(
    NA_real_, dim = c(length(metric_names), length(models), B),
    dimnames = list(metric_names, names(models), NULL)
  )
  issues <- matrix(NA_character_, nrow = B, ncol = length(models),
                   dimnames = list(NULL, names(models)))
  set.seed(seed)
  for (b in seq_len(B)) {
    train <- prepare_scoring_sample(
      data[sample.int(nrow(data), replace = TRUE), , drop = FALSE]
    )
    replicate_fits <- setNames(vector("list", length(models)), names(models))
    for (model_name in names(models)) {
      scores <- tryCatch(
        fit_and_score(models[[model_name]], train, original),
        error = function(e) e
      )
      if (inherits(scores, "error")) {
        issues[b, model_name] <- conditionMessage(scores)
      } else {
        replicate_fits[[model_name]] <- scores$fit
        difference <- scores$in_sample - scores$original
        undefined <- !is.finite(difference)
        if (any(undefined)) {
          issues[b, model_name] <- paste(
            "Undefined metric:", paste(discrimination_metrics[undefined], collapse = ", ")
          )
        }
        difference[undefined] <- NA_real_
        optimism_draws[discrimination_metrics, model_name, b] <- difference
      }
    }
    for (pair in pairs) {
      fits <- replicate_fits[pair]
      if (any(vapply(fits, is.null, logical(1)))) next
      ibs_difference <- tryCatch(
        score_ibs_pair(fits, train, train) - score_ibs_pair(fits, train, original),
        error = function(e) e
      )
      if (inherits(ibs_difference, "error")) {
        message_ibs <- paste("IBS:", conditionMessage(ibs_difference))
        existing <- issues[b, pair]
        issues[b, pair] <- ifelse(is.na(existing), message_ibs,
                                  paste(existing, message_ibs, sep = " | "))
      } else {
        optimism_draws["IBS", pair, b] <- ibs_difference
      }
    }
    if (b %% 100L == 0L || b == B) message("Bootstrap replicates: ", b, "/", B)
  }
  results <- do.call(rbind, lapply(names(pairs), function(pair_name) {
    baseline <- pairs[[pair_name]][1]
    augmented <- pairs[[pair_name]][2]
    do.call(rbind, lapply(metric_names, function(metric) {
      boot_baseline <- optimism_draws[metric, baseline, ]
      boot_augmented <- optimism_draws[metric, augmented, ]
      valid <- is.finite(boot_baseline) & is.finite(boot_augmented)
      apparent_baseline <- apparent[metric, baseline]
      apparent_augmented <- apparent[metric, augmented]
      optimism_baseline <- if (any(valid)) mean(boot_baseline[valid]) else NA_real_
      optimism_augmented <- if (any(valid)) mean(boot_augmented[valid]) else NA_real_
      # Positive gains favor SNP augmentation for every metric.
      gain_direction <- if (metric == "IBS") -1 else 1
      delta_apparent <- gain_direction * (apparent_augmented - apparent_baseline)
      delta_optimism <- gain_direction * (optimism_augmented - optimism_baseline)
      data.frame(
        comparison = pair_name, metric = metric,
        apparent_baseline = apparent_baseline, apparent_augmented = apparent_augmented,
        corrected_baseline = apparent_baseline - optimism_baseline,
        corrected_augmented = apparent_augmented - optimism_augmented,
        delta_apparent = delta_apparent, delta_optimism = delta_optimism,
        delta_corrected = delta_apparent - delta_optimism,
        successful_replicates = sum(valid), requested_replicates = B
      )
    }))
  }))
  failed <- which(!is.na(issues), arr.ind = TRUE)
  diagnostics <- data.frame(
    replicate = failed[, 1],
    model = colnames(issues)[failed[, 2]],
    issue = issues[failed]
  )
  if (any(results$successful_replicates < B)) {
    warning("Some paired metrics could not be calculated in all replicates. ",
            "Review the diagnostics and successful counts before reporting results.",
            call. = FALSE)
  }
  list(results = results, diagnostics = diagnostics)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) {
    stop("Usage: Rscript bootstrap_optimism.R [B=1000] [DEATH_LABEL]")
  }
  B <- if (length(args) >= 1L) as.numeric(args[1]) else 1000L
  death_label <- if (length(args) >= 2L) args[2] else NULL
  output <- bootstrap_optimism(data, Models, B = B, death_label = death_label)
  write.csv(output$results, "bootstrap_optimism_results.csv", row.names = FALSE)
  write.csv(output$diagnostics, "bootstrap_optimism_diagnostics.csv", row.names = FALSE)
  print(output$results, row.names = FALSE)
}



data<-read.csv("C:/Users/dtryg/Desktop/GitHub_code_SA_GESS/Data/bootstrap_optimism_results.csv")



data[3:11]<-round(data[3:11],3)
data
