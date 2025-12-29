# Create user library directory
user_lib <- Sys.getenv('R_LIBS_USER')
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv('USERPROFILE'), 'R', paste0('R-', getRversion()$major, '.', getRversion()$minor))
}

cat("Creating library directory at:", user_lib, "\n")
dir.create(user_lib, showWarnings = FALSE, recursive = TRUE)

# Add to library paths
.libPaths(c(user_lib, .libPaths()))

cat("Current library paths:\n")
print(.libPaths())

cat("\nAttempting to install languageserver...\n")
install.packages('languageserver', repos='https://cran.r-project.org/', lib=user_lib)

cat("\nInstallation complete!\n")
