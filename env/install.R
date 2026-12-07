install.packages(c("ggplot2", "patchwork", "caret", "logistf", "brglm2", "pROC", "BiocManager"),
                 repos = "https://cran.r-project.org")
BiocManager::install(c("limma", "edgeR", "mixOmics", "EnhancedVolcano"), ask = FALSE, update = FALSE)
