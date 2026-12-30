# Installs what the dependents in REVDEP_PACKAGES need for R CMD check, with the system libraries.
# A package that cannot be installed does not stop this script: check.R says which dependents
# could not be checked because of it.

dependents <- strsplit(trimws(Sys.getenv("REVDEP_PACKAGES")), "[[:space:],]+")[[1]]
pkg <- read.dcf("DESCRIPTION", fields = "Package")[[1]]

# setup-r has set the repositories with binary packages. Add Bioconductor, which some CRAN
# packages need (for example jackstraw)
repos <- getOption("repos")
setRepositories(ind = 1:3)   # CRAN, Bioconductor software and annotation
more <- getOption("repos")
options(repos = c(repos, more[setdiff(names(more), names(repos))]))
print(getOption("repos"))

db <- available.packages()
base <- rownames(installed.packages(priority = "base"))
direct <- function(p, which) unlist(tools::package_dependencies(p, db = db, which = which), use.names = FALSE)

# This package's own dependencies, the tools of check.R, and per dependent everything it lists.
# The package itself is installed by check.R, in both versions
wanted <- c("rcmdcheck", "jsonlite", direct(pkg, "strong"), direct(dependents, "most"))
all <- unique(c(wanted, unlist(tools::package_dependencies(wanted, db = db, recursive = TRUE), use.names = FALSE)))
all <- setdiff(all, c(base, pkg))
absent <- setdiff(all, rownames(db))
if (length(absent)) cat("In no repository:", paste(absent, collapse = ", "), "\n")
all <- intersect(all, rownames(db))
cat(length(all), "packages to install\n")

# System libraries (apt) of these packages, found by pak
install.packages("pak", repos = sprintf("https://r-lib.github.io/p/pak/stable/%s/%s/%s",
                                        .Platform$pkgType, R.Version()$os, R.Version()$arch))
sys <- unique(unlist(lapply(split(all, ceiling(seq_along(all) / 100)), function(p) {
  tryCatch(unlist(pak::pkg_sysreqs(p, dependencies = FALSE)$packages$system_packages),
           error = function(e) { message("System libraries not found for a group: ", conditionMessage(e)); NULL })
})))
if (length(sys)) {
  cat("System libraries:", paste(sys, collapse = " "), "\n")
  system("sudo apt-get update -qq")
  if (system(paste("sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq", paste(shQuote(sys), collapse = " "))) != 0) {
    for (s in sys) system(paste("sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq", shQuote(s)))
  }
}

# install.packages, not pak: it goes on when one package fails, and it uses the setting of
# setup-r that gives R-devel the binary packages of the R release
for (i in 1:2) {   # twice, because a download can fail for a moment
  missing <- setdiff(all, rownames(installed.packages()))
  if (length(missing)) install.packages(missing)
}
failed <- setdiff(all, rownames(installed.packages()))
if (length(failed)) cat("::warning::Not installed:", paste(failed, collapse = ", "), "\n")
if (any(c("rcmdcheck", "jsonlite") %in% failed)) stop("The tools for the checks could not be installed")
