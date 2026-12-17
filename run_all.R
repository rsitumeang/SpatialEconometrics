# run the full analysis
# usage: Rscript run_all.R

scripts <- c("R/01_spatial_regression_2023.R")

for (script in scripts) {
  cat("\n>>", script, "\n")
  sys.source(script, envir = new.env(parent = globalenv()))
}

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
cat("\nDone.\n")
