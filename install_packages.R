packages <- c("CASdatasets", "dplyr", "data.table", "MASS", "statmod", "ggplot2", "Matrix")
new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages, repos = "https://r-project.org")
