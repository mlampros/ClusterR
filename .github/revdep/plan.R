# Finds the CRAN packages that use this package and splits them into groups.
# Input:  DESCRIPTION; REVDEP_PACKAGES (optional: only these); REVDEP_GROUP_SIZE; REVDEP_REPO
# Output: 'dependents' and 'groups' (the job matrix) in GITHUB_OUTPUT

repo <- Sys.getenv("REVDEP_REPO", "https://cloud.r-project.org")
size <- as.integer(Sys.getenv("REVDEP_GROUP_SIZE", "4"))
only <- strsplit(trimws(Sys.getenv("REVDEP_PACKAGES")), "[[:space:],]+")[[1]]

pkg <- read.dcf("DESCRIPTION", fields = "Package")[[1]]
db <- available.packages(repos = repo, type = "source")
if (!pkg %in% rownames(db)) stop(pkg, " is not on ", repo, ": there is no version to compare with")

# "most" = Depends, Imports, LinkingTo and Suggests. Suggests matters: tidyclust only suggests ClusterR
dependents <- sort(tools::package_dependencies(pkg, db = db, which = "most", reverse = TRUE)[[1]])

if (length(only)) {
  unknown <- setdiff(only, dependents)
  if (length(unknown)) stop("Not a dependent of ", pkg, " on CRAN: ", paste(unknown, collapse = ", "))
  dependents <- only
}

groups <- unname(split(dependents, ceiling(seq_along(dependents) / size)))
matrix <- lapply(seq_along(groups), function(i) {
  list(group = i, packages = paste(groups[[i]], collapse = " "))
})

cat(pkg, "has", length(dependents), "dependents on CRAN, in", length(groups), "groups:\n")
for (g in matrix) cat(" ", g$group, ":", g$packages, "\n")

out <- Sys.getenv("GITHUB_OUTPUT")
if (nzchar(out)) {
  cat("dependents=", paste(dependents, collapse = " "), "\n", sep = "", file = out, append = TRUE)
  cat("groups=", jsonlite::toJSON(matrix, auto_unbox = TRUE), "\n", sep = "", file = out, append = TRUE)
}
