#!/usr/bin/env Rscript
# miR-191-5p and unstable plaque: Firth logistic regression, OR per SD (Suppl. Table 2).

source("scripts/utils.R")
suppressPackageStartupMessages(library(logistf))

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  out_dir <- if (length(argv) >= 1) argv[1] else "results/association"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  d <- load_inputs()
  m <- d$meta
  m$miR191 <- as.numeric(scale(d$expression[CANDIDATE, ]))
  m$Age_z <- as.numeric(scale(m$Age))
  m$WBC_z <- as.numeric(scale(m$WBC))
  m$CHF <- factor(m$Congestive_heart_failure)
  m$smoking <- factor(m$Smoking_1)

  forms <- list(unadjusted = status ~ miR191,
                age_sex = status ~ miR191 + Age_z + Sex,
                smoking = status ~ miR191 + Age_z + Sex + smoking,
                WBC = status ~ miR191 + Age_z + Sex + WBC_z,
                CHF = status ~ miR191 + Age_z + Sex + CHF,
                onset_interaction = status ~ miR191 * age_group + Age_z + Sex)

  rows <- list()
  for (label in names(forms)) {
    f <- forms[[label]]
    dat <- m[complete.cases(model.frame(f, m, na.action = na.pass)), ]
    fit <- logistf(f, data = dat, pl = TRUE, control = logistf.control(maxit = 1000),
                   plcontrol = logistpl.control(maxit = 1000))
    for (term in grep("miR191", names(fit$coefficients), value = TRUE)) {
      rows[[length(rows) + 1]] <- data.frame(model = label, term = term, n = nrow(dat), events = sum(dat$status),
                                             OR = exp(fit$coefficients[term]), CI_low = exp(fit$ci.lower[term]),
                                             CI_high = exp(fit$ci.upper[term]), p = fit$prob[term])
    }
  }
  save_csv(do.call(rbind, rows), out_dir, "mir191_associations.csv")
}

main()
