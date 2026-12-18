library(tidyverse)
library(parallel)
library(ropls)
library(pROC)


balanced_split <- function(X, y, train_prop = 0.8) {
  X <- as.data.frame(X)

  labels <- as.character(y)
  classes <- unique(labels)
  class_indices <- lapply(classes, function(class) which(labels == class))
  smallest_class_n <- min(lengths(class_indices))

  n_train_per_class <- min(smallest_class_n - 1L,max(1L, floor(smallest_class_n * train_prop)))

  train_indices <- unlist(lapply(class_indices, function(indices) {sample(indices, size = n_train_per_class)}),use.names = FALSE)
  test_indices <- setdiff(seq_len(nrow(X)), train_indices)

  # Shuffle the row order within each returned split.
  train_indices <- sample(train_indices)
  test_indices <- sample(test_indices)

  list(
    train_X = X[train_indices, , drop = FALSE],
    test_X = X[test_indices, , drop = FALSE],
    train_y = y[train_indices],
    test_y = y[test_indices],
    train_indices = train_indices,
    test_indices = test_indices
  )
}

knn_inputation <- function(train_data, test_data) {
    library(tidyverse)
    library(recipes)
    # Check if there are any missing values in the training or test data, if not, return the original data
    if (!anyNA(train_data) && !anyNA(test_data)) {return(list(train_data, test_data))}
    # Make an inputation recipe using the training data and apply it to both training and test data
    recipe_obj <- recipe(~ ., data = train_data) %>%
        step_impute_knn(all_predictors(), neighbors = 5) %>%
        prep(training = train_data, retain = TRUE)
    train_data_imputed <- bake(recipe_obj, new_data = train_data)
    test_data_imputed <- bake(recipe_obj, new_data = test_data)
    return(list(train_data_imputed, test_data_imputed))
}

select_ortho_num <- function(train_X, train_y, cv=5, ortho_comps, seed = 1234) {
    library(tidyverse)
    library(ropls)
    library(pROC)

    # If only one orthogonal component number is provided, return it directly
    if (length(ortho_comps) == 1L) {return(ortho_comps[[1L]])}
    # Process the inner 5fold CV for each orthogonal component number and determine the best one
    # return the number of orthogonal components that gives the best average AUC
    aucs <- c()

    # Produce the splits for the inner cross-validation
    inner_split <- balanced_split(train_X, train_y, train_prop = 1 - 1/cv)
      # Fit imputation using only the inner training data, then reuse it.
    imputed <- knn_inputation(inner_split$train_X,inner_split$test_X)
    
    for (ortho in ortho_comps) {
            
        # Fit the OPLS-DA model with the current number of orthogonal components
        model <- opls(imputed[[1]], inner_split$train_y, predI = 1, orthoI = ortho,
                                permI = 0, scaleC = "standard", info.txtC = "none",
                                fig.pdfC = "none")
        
        # Predict on the test set
        predictions <- predict(model, newdata = imputed[[2]])
        
        # Calculate AUC for the current split
        roc_obj <- roc(inner_split$test_y, predictions, levels = c(0, 1), direction = "<", quiet=TRUE)
        auc_value <- auc(roc_obj)
        aucs <- c(aucs, auc_value)

    }
    #  Find the position of the best AUC and return the corresponding orthogonal component number
    best_ortho <- ortho_comps[which.max(aucs)]
    return(best_ortho)
    } 

make_mccv_round <- function(data_diag, outcome_col, id_col, train_size, ortho_comps, seed_base, cv = 5, permI = 50) {
    set.seed(seed_base)
    library(tidyverse)
    library(ropls)

    if (is.null(id_col)) {
        id_col <- tail(make.unique(c(names(data_diag), ".mccv_row_id")), 1L)
        ids <- seq_len(nrow(data_diag))
    } else {
        ids <- data_diag[[id_col]]
    }
    predictor_cols <- setdiff(names(data_diag), outcome_col)
    if ( ! is.null(x = id_col)) {
        predictor_cols <- setdiff(predictor_cols, id_col)   
    }
    # Split the data into training and testing sets
    split <- balanced_split(data_diag[, predictor_cols, drop = FALSE],data_diag[[outcome_col]],train_prop = train_size)    
    train_X <- split$train_X
    test_X <- split$test_X
    train_y <- split$train_y
    test_y <- split$test_y

    # Select the best number of orthogonal components using inner cross-validation
    best_ortho <- select_ortho_num(train_X, train_y, ortho_comps = ortho_comps, cv = cv, seed = seed_base)    
    
      
    # kNN inputation
    inputed <- knn_inputation(train_X, test_X)
    train_X <- inputed[[1]]
    test_X <- inputed[[2]]
    
    # Fit the OPLS-DA model with the best number of orthogonal components
    final_model <- opls(train_X, train_y, predI = 1, orthoI = best_ortho,
                                permI = permI, scaleC = "standard", info.txtC = "none",
                                fig.pdfC = "none")
    
    # Predict on the test set
    final_predictions <- predict(final_model, newdata = test_X)

    model_summary <- ropls::getSummaryDF(final_model)
        
    return(list(final_predictions = final_predictions, 
                test_y = test_y, 
                test_ids = ids[split$test_indices],
                train_ids = ids[split$train_indices],
                scores = final_model@scoreMN,
                ortho_scores = final_model@orthoScoreMN,
                best_ortho = best_ortho,
                q2p = final_model@modelDF$`Q2(cum)`[1],
                r2yp = final_model@modelDF$`R2Y(cum)`[1],
                r2xp = final_model@modelDF$`R2X(cum)`[1],
                signifp = final_model@modelDF$`Signif.`[1],
                q2o = final_model@modelDF$`Q2(cum)`[2],
                r2yo = final_model@modelDF$`R2Y(cum)`[2],
                r2xo = final_model@modelDF$`R2X(cum)`[2],
                q2cum  = model_summary[["Q2(cum)"]][1L],
                r2ycum = model_summary[["R2Y(cum)"]][1L],
                r2xcum = model_summary[["R2X(cum)"]][1L],
                signifo = final_model@modelDF$`Signif.`[2],
                pvalues = final_model@summaryDF$`Signif.`[1],
                vip = final_model@vipVn,
                orthovip = final_model@orthoVipVn))
}

run_mccv_parallel <- function(data_diag, outcome_col, id_col, train_size, 
                               ortho_comps, seed_base, 
                               rounds = 100, cv = 5, workers = 1, permI = 50) {

    if (workers > rounds) {
        workers <- rounds
    }
    labels <- as.character(data_diag[[outcome_col]])
    data_diag[[outcome_col]] <- as.integer(labels)

    # Set up parallel processing
    cluster <- makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    # parallel::clusterCall(cluster, function(path) {
    #     library(ropls)
    #     library(tidyverse)
    #     source(path, local = .GlobalEnv)
    #     NULL}, helper_file)
    
    # clusterExport(cluster, c("data_diag", "outcome_col", "train_size", "ortho_comps", "seed_base", 
    #                          "rounds", "cv", "balanced_split", "knn_inputation", "select_ortho_num", 
    #                          "make_mccv_round", "opls", "%>%", "select", "prep", 'step_impute_knn',
    #                          'recipe', 'all_predictors', 'bake', 'predict'), envir = environment())
    clusterExport(cluster, c("data_diag", "outcome_col", "id_col", "train_size", "ortho_comps", "seed_base", 
                             "rounds", "cv", "permI", "balanced_split", "knn_inputation", "select_ortho_num", 
                             "make_mccv_round"), envir = environment())
    
    # Run the MCCV rounds in parallel
    results <- parLapply(cluster, seq_len(rounds), function(i) {
        make_mccv_round(data_diag, outcome_col, id_col, train_size, ortho_comps, seed_base + i, cv = cv, permI = permI)
    })
        
    return(results)
}

collect_mccv_results <- function(results, train_size) {
    # Initialize lists to store results
    all_predictions <- list()
    all_test_y <- list()
    all_best_ortho <- c()
    all_q2p <- c()
    all_r2yp <- c()
    all_r2xp <- c()
    all_signifp <- c()
    all_q2o <- c()
    all_r2yo <- c()
    all_r2xo <- c()
    all_signifo <- c()
    all_pvalues <- list()
    all_vip <- list()
    all_orthovip <- list()
    all_train_ids <- list()
    all_scores <- list()
    all_ortho_scores <- list()
    all_q2cum <- c()
    all_r2ycum <- c()
    all_r2xcum <- c()
    
    # Collect results from each round
    for (res in results) {
        all_predictions <- append(all_predictions, list(res$final_predictions))
        all_test_y <- append(all_test_y, list(res$test_y))
        all_best_ortho <- c(all_best_ortho, res$best_ortho)
        all_q2p <- c(all_q2p, res$q2p)
        all_r2yp <- c(all_r2yp, res$r2yp)
        all_r2xp <- c(all_r2xp, res$r2xp)
        all_signifp <- c(all_signifp, res$signifp)
        all_q2o <- c(all_q2o, res$q2o)
        all_r2yo <- c(all_r2yo, res$r2yo)
        all_r2xo <- c(all_r2xo, res$r2xo)
        all_signifo <- c(all_signifo, res$signifo)
        all_pvalues <- append(all_pvalues, list(res$pvalues))
        all_vip <- append(all_vip, list(res$vip))
        all_orthovip <- append(all_orthovip, list(res$orthovip))
        all_train_ids <- append(all_train_ids, list(res$train_ids))
        all_scores <- append(all_scores, list(res$scores))
        all_ortho_scores <- append(all_ortho_scores, list(res$ortho_scores))
        all_q2cum <- c(all_q2cum, res$q2cum)
        all_r2ycum <- c(all_r2ycum, res$r2ycum)
        all_r2xcum <- c(all_r2xcum, res$r2xcum)
    }
    
    return(list(train_size = train_size,
                predictions = all_predictions,
                test_y = all_test_y,
                best_ortho = all_best_ortho,
                q2p = all_q2p,
                r2yp = all_r2yp,
                r2xp = all_r2xp,
                signifp = all_signifp,
                q2o = all_q2o,
                r2yo = all_r2yo,
                r2xo = all_r2xo,
                signifo = all_signifo,
                pvalues = all_pvalues,
                vip = all_vip,
                orthovip = all_orthovip,
                train_ids = all_train_ids,
                scores = all_scores,
                ortho_scores = all_ortho_scores,
                q2cum = all_q2cum,
                r2ycum = all_r2ycum,
                r2xcum = all_r2xcum))
}


collect_mccv_metrics <- function(results) {
    library(pROC)
    # Initialize vectors to store metrics
    senss <- c()
    specs <- c()
    f1s <- c()
    accs <- c()
    aucs <- c()
    q2ps <- c()
    r2yps <- c()
    r2xps <- c()
    signifps <- c()
    q2os <- c()
    r2yos <- c()
    r2xos <- c()
    signifos <- c()
    ortho_comps <- c()
    q2cums <- c()
    r2ycums <- c()
    r2xcums <- c()
    
    # Calculate metrics for each round
    for (i in seq_along(results$predictions)) {
        predictions <- results$predictions[[i]]
        test_y <- results$test_y[[i]]
        predictions_thrs <- ifelse(predictions > 0.5, 1, 0)
        
        tp <- sum(predictions_thrs == 1 & test_y == 1)
        tn <- sum(predictions_thrs == 0 & test_y == 0)
        fp <- sum(predictions_thrs == 1 & test_y == 0)
        fn <- sum(predictions_thrs == 0 & test_y == 1)
        
        # Calculate AUC
        roc_obj <- roc(test_y, predictions,  levels = c(0, 1), direction = "<", quiet = TRUE)
        auc_value <- auc(roc_obj)
        aucs <- c(aucs, auc_value)
        
        # Collect other metrics
        senss <- c(senss, tp / (tp + fn))
        specs <- c(specs, tn / (tn + fp))
        f1s <- c(f1s, 2 * tp / (2 * tp + fp + fn))
        accs <- c(accs, (tp + tn) / (tp + tn + fp + fn))
        q2ps <- c(q2ps, results$q2p[i])
        r2yps <- c(r2yps, results$r2yp[i])
        r2xps <- c(r2xps, results$r2xp[i])
        signifps <- c(signifps, results$signifp[i])
        q2os <- c(q2os, results$q2o[i])
        r2yos <- c(r2yos, results$r2yo[i])
        r2xos <- c(r2xos, results$r2xo[i])
        signifos <- c(signifos, results$signifo[i])
        ortho_comps <- c(ortho_comps, results$best_ortho[i])
        q2cums <- c(q2cums, results$q2cum[i])
        r2ycums <- c(r2ycums, results$r2ycum[i])
        r2xcums <- c(r2xcums, results$r2xcum[i])
    }
    
    # Return a data frame with the metrics
    metrics_df <- data.frame(
        Sensitivity = senss,
        Specificity = specs,
        F1_Score = f1s,
        Accuracy = accs,
        AUC = aucs,
        Q2P = q2ps,
        R2YP = r2yps,
        R2XP = r2xps,
        SignifP = signifps,
        Q2O = q2os,
        R2YO = r2yos,
        R2XO = r2xos,
        SignifO = signifos,
        Ortho_Components = ortho_comps,
        Q2CUM = q2cums,
        R2YCUM = r2ycums,
        R2XCUM = r2xcums
    )
    
    return(metrics_df)
}

collect_mccv_vips <- function(results) {
    # Make a data frame to store the VIP scores for each round
    vip_df <- data.frame()
    for (i in seq_along(results$vip)) {
        vip_scores <- results$vip[[i]]
        vip_df <- rbind(vip_df, data.frame(Round = i, Metabolite = names(vip_scores), VIP = vip_scores))
    }
    vip_df <- vip_df %>% pivot_wider(names_from = Metabolite, values_from = VIP)
    return(vip_df)
}

collect_mccv_scores <- function(results, data_ids, data_outcome) {
    scores_df <- data.frame(ids = data_ids,
                           outcome = data_outcome)
    round_results <- if (!is.null(results$train_ids)) {
                        Map(function(train_ids, scores, ortho_scores) {list(train_ids = train_ids, scores = scores, ortho_scores = ortho_scores)},
                            results$train_ids,
                            results$scores,
                            results$ortho_scores)} 
                    else {results}

    for (i in seq_along(round_results)) {
        round_result <- round_results[[i]]
        df_tmp = data.frame(ids = round_result$train_ids)
        df_tmp[[paste('p1_round',i,sep='')]] = round_result$scores[,1] %>% unname() %>% c()
        if (!is.null(round_result$ortho_scores)) {
            df_tmp[[paste('o1_round',i,sep='')]] = round_result$ortho_scores[,1] %>% unname() %>% c()}
        scores_df <- merge(scores_df, df_tmp, by = "ids", all.x = TRUE)}
    return(scores_df)
}

collect_mccv_roc_data <- function(results) {
    bind_rows(lapply(seq_along(results), function(i) {
        res <- results[[i]]
        scores <- as.numeric(res$final_predictions)
        n_test <- length(scores)

        data.frame(round = rep.int(i, n_test),
                   participant_id = res$test_ids,
                   truth = res$test_y,
                   score = scores)}))
}

run_oplsda_mccv <- function(data_diag, outcome_col, id_col, train_size,
                            ortho_comps, seed_base, rounds = 100, cv = 5,
                            workers = 1, permI = 50) {
    # Run the analysis 
    results <- run_mccv_parallel(data_diag, outcome_col, id_col, train_size, ortho_comps, seed_base, rounds, cv, workers, permI)

    # Collect and return the results
    collected_results <- collect_mccv_results(results, train_size)
    metrics_df <- collect_mccv_metrics(collected_results)
    vip_df <- collect_mccv_vips(collected_results)
    data_ids <- if (is.null(id_col)) seq_len(nrow(data_diag)) else data_diag[[id_col]]
    scores_df <- collect_mccv_scores(collected_results, data_ids, data_diag[[outcome_col]])

    list(source_data = data_diag,
         outcome_col = outcome_col,
         id_col = id_col,
         train_size = train_size,
         metrics = metrics_df,
         vip = vip_df,
         scores = scores_df,
         roc_data = collect_mccv_roc_data(results))
}
