clr <- function(data) {
  number_of_elements <- ncol(data)

  data[] <- lapply(data, function(col) {
    col[col == 0] <- 1
    return(col)
  })

  gz <- apply(data, 1, function(x) {
    # for each row, multiply columns 
    prod_val <- prod(x, na.rm = TRUE)
    # for each row take the nth root of the product above where n is the number of columns  
    nth_root <- prod_val^(1/number_of_elements)  
    return(nth_root)
  })

  clr_data <- data.frame(row.names = seq_len(nrow(data)))
  element_names <- names(data)
  for (col_name in element_names) {
    clr_element_name <- paste0("clr_", col_name)
    clr_data[[clr_element_name]] <- log(data[[col_name]] / gz)
  }

  clr_data
}

setup <- function(data_path, cols_to_remove, agedepth_path = Null, depth_units = "mm", file_formatting = "IRNS") {
  suppressPackageStartupMessages({
    library(FactoMineR)
    library(factoextra)
  })
  
  data <- read.csv(data_path)

  if (file_formatting != "IRNS"){
    stop("File Formatting Must Match IRNS Formatting")
  }

  data <- data[, !(names(data) %in% cols_to_remove)]

  start_idx <- which(names(data) == "MSE")
  end_idx <- which(names(data) == "Mo.inc")
  clr_input_data <- data[ , (start_idx + 1):(end_idx - 1)]

  clr_data <- clr(clr_input_data)

  clr_data$inccoh <- data$Mo.inc / data$Mo.coh

  pca <- PCA(clr_data,  graph = FALSE)
  pc1 <- pca$ind$coord[, "Dim.1"]  
  pc2 <- pca$ind$coord[, "Dim.2"]
  clr_data[pc1] <- pc1
  clr_data[pc2] <- pc2

  if (depth_units == 'mm') {
    depth <- (data$position..mm. / 10)
  } else {
    depth <- data$position..mm.
  }
  clr_data$depth <- depth

  if (!is.null(agedepth_path)) {
    age_depth <- read.csv(agedepth_path)
    age_depth <- age_depth[, c("depth", "mean")]
    clr_data <- merge(clr_data, age_depth, by = "depth", all.x = TRUE)
    names(clr_data)[names(clr_data) == "mean"] <- "x"
  } else {
    names(clr_data)[names(clr_data) == "depth"] <- "x"
  }
  
  clr_data
}






data <- setup('/home/tom/c/XRF-utils/data.csv', 
              c("Al", "P", "Cl", "V", "Cr","Fe", "Ni", "Ga", "Ge", "Se","Ba", "La", "Ce", "Ta", "Pb", "Bi"),
              '/home/tom/c/XRF-utils/agedepth.csv'
              )
