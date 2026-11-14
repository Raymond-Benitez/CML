#' SNL Algorithm
#' 
#' `snl()` applies the SNL algorithm to a vector of target nodes in a
#' network structure and returns an estimated PDAG 
#' 
#' @inheritParams cml
#' @export

snl <- function(data=NULL,true_dag=NULL,targets,
                roots=NULL,node_names=NULL,lmax=3,
                tol=0.01,mb_tol=0.05,method="MMPC",
                test="testIndFisher",fo_list = NULL,                    
                full_list = NULL, verbose = TRUE){
  
  if (lmax < 0){
    stop("Invalid lmax value")
  }
  
  p <- ifelse(is.null(data),ncol(true_dag),ncol(data))
  if (is.null(node_names)){
    node_names <- paste0("V",0:(p-1))
  }
  
  data_means <- NA
  data_cov <- NA
  if (!is.null(data)){
    
    # Standardize the data (for only continuous data)
    if(test == "testIndFisher")
    {
      if (is.data.frame(data)){
        data <- as.matrix(data)
      }
      # Store data statistics
      data_means <- colMeans(data)
      data_cov <- stats::cov(data)
      data <- scale(data)
    }
    else if (test == "gSquare")
    {
      # Columns can be numeric discrete or categorical 
      # Not necessarily all are numeric, converting categorical to numeric
      # Assuming no ordinal characteristics 
      col_types <- sapply(data, class)
      if (any(!col_types %in% c('factor','numeric','integer'))) {
        stop("Columns are not either a factor or numeric discrete")
      }
      
      factor_cols <- as.numeric(which(col_types == 'factor'))
      data[factor_cols] <- lapply(data[factor_cols], function(x) as.numeric(x))
      data <- as.matrix(data)
      #get data stats after conversion to numeric
      data_means <- colMeans(data)
      data_cov <- stats::cov(data)
      data <- data - min(data)
    }
    
  }
  mb_num_tests <- 0
  if (is.null(true_dag)){
    # Find Markov Blankets (mbEst.R)
    result <- getAllMBs(targets,roots=NULL,data,mb_tol,lmax,method,test,
                        fo_list,full_list,verbose)
    mbList <- result$mb_list
    nodes_interest <- as.numeric(names(mbList))-1
    mb_num_tests <- result$num_tests
    # Create adjacency matrix based on Markov Blankets (mbEst.R)
    true_dag <- getEstInitialDAG(mbList,ncol(data),verbose)
    semi_sample_version <- FALSE
    estDAG <- TRUE
  } else {
    mbList <- list()
    semi_sample_version <- TRUE
    nodes_interest <- seq(0,p-1)
    estDAG <- FALSE
  }
  
  # Convert any data frame to a matrix
  if (is.data.frame(true_dag)){
    true_dag <- as.matrix(true_dag)
  }
  
  # To account for zero-indexing in C++
  cpp_targets <- targets-1 
  if (verbose){
    cat("The node value for the C++ function is",
        paste(cpp_targets,collapse = ","),
        "\n")
  }
  
  if (is.null(data)){
    if (verbose){
      cat("Population Version:\n")
    }
    results <- popSNL(true_dag,cpp_targets,nodes_interest,
                      node_names,lmax,verbose)
  } else {
    if (semi_sample_version & verbose){
      cat("Semi-Sample Version:\n")
    } else {
      if (verbose) cat("Sample Version:\n")
    }

    results <- sampleSNL(true_dag,data,cpp_targets,nodes_interest,
                         node_names,lmax,tol,verbose,test,estDAG)
  }
  
  # We change the target to target - 1 in order to accommodate change to C++
  return(list(
    "amat"=results$G,
    "S"=results$S,
    "NumTests"=results$NumTests+mb_num_tests,
    "MBNumTests"=mb_num_tests,
    "Nodes"=results$allNodes+1, # to convert to R numbering
    "targetSkeletonTimes"=results$targetSkeletonTimes,
    "totalTime"=results$totalTime,
    "referenceDAG"=true_dag,
    "mbList"=mbList,
    "rules_used"=results$rulesUsed,
    "data_means"=data_means,
    "data_cov"=data_cov)
  )
}
