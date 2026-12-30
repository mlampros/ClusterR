# Checks each dependent in REVDEP_PACKAGES twice, with the CRAN version of this package ("old")
# and with this commit ("new"), and writes the comparison to revdep-results/<dependent>.json
# (logs next to it). Input: REVDEP_PACKAGES, REVDEP_REPO (optional).
# If a dependent has new problems and .github/revdep/fixes/<dependent>.patch exists (a change for
# the dependent, made with git diff in its folder), the patch is tested with both versions too.

repo <- Sys.getenv("REVDEP_REPO", "https://cloud.r-project.org")
dependents <- strsplit(trimws(Sys.getenv("REVDEP_PACKAGES")), "[[:space:],]+")[[1]]
timeout_min <- as.numeric(Sys.getenv("REVDEP_TIMEOUT_MIN", "60"))   # per R CMD check

out_dir <- file.path(getwd(), "revdep-results")
work <- file.path(tempdir(), "revdep")
lib <- list(old = file.path(work, "lib_old"), new = file.path(work, "lib_new"))
for (d in c(out_dir, work, unlist(lib))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(
  "_R_CHECK_FORCE_SUGGESTS_" = "false",    # a missing suggested package is no error
  "_R_CHECK_CRAN_INCOMING_" = "false",
  "_R_CHECK_TESTS_NLINES_" = "0",          # the whole test output, not only the last lines
  NOT_CRAN = "false"                       # the same tests as on CRAN
)
Sys.unsetenv(c("CI", "GITHUB_ACTIONS"))    # CRAN does not set them either


# --- functions ---------------------------------------------------------------------------------

r_cmd <- function(...) {
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", ...))
  if (status != 0) stop("R CMD ", paste(..., collapse = " "), " failed", call. = FALSE)
}

download_source <- function(p) {
  # A download can fail for a moment, also with "404 Not Found": try up to 5 times, waiting a
  # little longer each time, and every second time from the main CRAN server
  from <- if (nzchar(Sys.getenv("REVDEP_REPO"))) repo else c(repo, "https://cran.r-project.org")
  for (i in 1:5) {
    file <- tryCatch(download.packages(p, work, repos = from[(i - 1) %% length(from) + 1], type = "source", quiet = TRUE),
                     error = function(e) matrix(character(), 0, 2))
    if (nrow(file)) return(file[1, 2])
    if (i < 5) { cat("  download of", p, "failed, trying again\n"); Sys.sleep(as.numeric(Sys.getenv("REVDEP_WAIT", "20")) * i) }
  }
  stop(p, " could not be downloaded from ", repo, call. = FALSE)
}

# testthat failures: "── Failure ('test-a.R:28:3'): name ───", then the message until the next rule
test_failures <- function(res) {
  lines <- unlist(strsplit(as.character(unlist(res$test_fail)), "\n"), use.names = FALSE)
  # the check log is the fallback when no .Rout.fail file was kept
  if (!length(lines)) lines <- unlist(strsplit(res$errors, "\n"), use.names = FALSE)
  lines <- sub("^  ", "", lines)
  head <- "^\\s*(?:\u2500\u2500|--) (Failure|Error) \\('([^':]+):([0-9]+)(?::[0-9]+)?'\\): (.*?)\\s*[\u2500-]*$"
  at <- grep(head, lines, perl = TRUE)
  stop_at <- grep("^\\s*(\u2500\u2500 |-- (Failure|Error|Warning|Skip)|\\[ FAIL|\u2550\u2550)", lines, perl = TRUE)
  unique(lapply(at, function(i) {
    m <- regmatches(lines[i], regexec(head, lines[i], perl = TRUE))[[1]]
    end <- min(c(stop_at[stop_at > i], length(lines) + 1)) - 1
    msg <- if (end > i) lines[(i + 1):end] else character()
    list(kind = m[2], file = m[3], line = as.integer(m[4]), test = m[5],
         message = trimws(paste(msg, collapse = "\n"), "right"))
  }))
}

# One entry per ERROR, WARNING and NOTE. 'text' without timings, so that two runs can be compared
problems <- function(res) {
  one <- function(x, level) lapply(x, function(p) {
    list(level = level,
         check = trimws(sub("\\s*\\.\\.\\..*", "", sub("\n.*", "", p))),
         text = gsub("\\[[0-9.]+[sm](/[0-9.]+[sm])?\\]", "", p))
  })
  c(one(res$errors, "ERROR"), one(res$warnings, "WARNING"), one(res$notes, "NOTE"))
}

# Problems of 'new' that 'old' does not have. In a check that already failed with the old
# version, only tests that did not fail before count
new_problems <- function(old, new) {
  rank <- c(NOTE = 1, WARNING = 2, ERROR = 3)
  id <- function(f) paste(f$file, f$test)
  old_p <- problems(old)
  old_id <- vapply(test_failures(old), id, "")
  fails <- Filter(function(f) !id(f) %in% old_id, test_failures(new))
  p <- Filter(function(n) {
    same <- Filter(function(o) o$check == n$check, old_p)
    if (!length(same)) return(TRUE)
    if (rank[[n$level]] > max(vapply(same, function(o) rank[[o$level]], 1))) return(TRUE)
    grepl("tests", n$check) && length(fails) > 0
  }, problems(new))
  list(problems = p, failures = if (length(p)) fails else list())
}

run_check <- function(tarball, which) {
  cat("  with", which, "version ...")
  t0 <- Sys.time()
  res <- rcmdcheck::rcmdcheck(
    tarball, args = "--no-manual", quiet = TRUE, error_on = "never",
    libpath = c(lib[[which]], .libPaths()),
    check_dir = file.path(work, paste0("check_", which)),
    timeout = as.difftime(timeout_min, units = "mins")
  )
  res$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  cat(" ", length(res$errors), "errors,", length(res$warnings), "warnings,",
      length(res$notes), "notes,", res$minutes, "min\n")
  if (isTRUE(res$timeout)) stop("R CMD check took more than ", timeout_min, " min", call. = FALSE)
  # The check never got to the package itself: nothing to compare
  cannot <- grep("^checking package dependencies", res$errors, value = TRUE)
  if (length(cannot)) {
    needs <- regmatches(cannot[1], gregexpr("[\u2018'][A-Za-z0-9.]+[\u2019']", cannot[1]))[[1]]
    stop("not installed on the runner: ", paste(gsub("[\u2018\u2019']", "", unique(needs)), collapse = ", "), call. = FALSE)
  }
  if (which == "old" && any(grepl("^checking whether package .* can be installed", res$errors))) {
    stop("it cannot be installed with the CRAN version either", call. = FALSE)
  }
  res
}

# Does the dependent pass with both versions after the patch in fixes/?
test_fix <- function(dep, src, old, patch) {
  dir <- file.path(work, "fixed")
  unlink(dir, recursive = TRUE)
  dir.create(dir)
  file.copy(src, dir, recursive = TRUE)
  here <- setwd(file.path(dir, dep))
  on.exit(setwd(here))
  if (system2("patch", c("-p1", "--forward", "-i", shQuote(patch))) != 0) return("does not apply")
  unlink("MD5")
  setwd(dir)
  r_cmd("build", "--no-build-vignettes", "--no-manual", dep)
  tar <- normalizePath(list.files(dir, "\\.tar\\.gz$", full.names = TRUE)[1])
  setwd(here)
  cat("  testing the fix in fixes/", basename(patch), "\n", sep = "")
  ok <- vapply(c("old", "new"), function(w) !length(new_problems(old, run_check(tar, w))$problems), NA)
  if (all(ok)) "passes with both" else if (ok[["new"]]) "passes with the new version only" else "still fails"
}

# The test_that() block around a failing line, with that line marked
test_code <- function(src, f) {
  file <- list.files(file.path(src, "tests"), pattern = paste0("^", gsub("([.+])", "\\\\\\1", f$file), "$"),
                     recursive = TRUE, full.names = TRUE)
  if (!length(file)) return(f)
  code <- readLines(file[1], warn = FALSE)
  starts <- grep("^\\s*(test_that|it|describe)\\(", code)
  from <- max(c(1, starts[starts <= f$line]))
  to <- min(c(starts[starts > f$line] - 1, length(code)))
  from <- max(from, f$line - 40); to <- min(to, f$line + 15)
  mark <- ifelse(from:to == f$line, ">> ", "   ")
  f$path <- substring(file[1], nchar(src) + 2)
  f$code <- paste0(mark, format(from:to), "  ", code[from:to], collapse = "\n")
  f
}

# Functions of this package that the dependent uses, and where ("package" or "tests")
used_functions <- function(src, exports) {
  read <- function(dir) {
    files <- list.files(file.path(src, dir), pattern = "\\.([Rr]|Rmd|qmd)$", recursive = TRUE, full.names = TRUE)
    code <- unlist(lapply(files, readLines, warn = FALSE))
    sub("^\\s*#.*", "", code)
  }
  ns <- paste(readLines(file.path(src, "NAMESPACE"), warn = FALSE), collapse = " ")
  attached <- grepl(paste0("import\\(\"?", pkg, "\"?\\)"), ns)
  imported <- Filter(function(f) grepl(paste0("importFrom\\(\"?", pkg, "\"?,[^)]*\\b", f, "\\b"), ns), exports)
  find <- function(code) Filter(function(f) {
    with_ns <- any(grepl(paste0("\\b", pkg, ":::?", f, "\\b"), code))
    bare <- attached || f %in% imported || any(grepl(paste0("(library|require)\\(\"?", pkg), code))
    with_ns || (bare && any(grepl(paste0("(?<![\\w.:$])", f, "\\("), code, perl = TRUE)))
  }, exports)
  list(package = I(find(read("R"))), tests = I(find(c(read("tests"), read("vignettes")))))
}

# Exported functions that were removed, or lost an argument, since the CRAN version
api_changes <- function() {
  api <- lapply(lib, function(l) {
    code <- sprintf("ns <- asNamespace(\"%s\"); e <- getNamespaceExports(ns); saveRDS(sapply(e, function(f) names(formals(args(get(f, ns)))), simplify = FALSE), \"%s\")", pkg, f <- tempfile())
    system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", shQuote(code)),
            env = paste0("R_LIBS=", paste(c(l, .libPaths()), collapse = ":")))
    readRDS(f)
  })
  removed <- setdiff(names(api$old), names(api$new))
  args <- unlist(lapply(intersect(names(api$old), names(api$new)), function(f) {
    gone <- setdiff(api$old[[f]], api$new[[f]])
    if (length(gone)) paste0("`", f, "()` lost the argument `", gone, "`")
  }))
  list(exports = names(api$old), changes = c(if (length(removed)) paste0("`", removed, "()` was removed"), args))
}


# --- this package, both versions ---------------------------------------------------------------

desc <- read.dcf("DESCRIPTION")
pkg <- desc[1, "Package"]

# The dependents' packages may have installed this package in the common library: remove it, so
# that only lib_old or lib_new can be used
for (l in .libPaths()) if (dir.exists(file.path(l, pkg))) remove.packages(pkg, lib = l)

cat("::group::Install", pkg, "from CRAN and from this commit\n")
old_tar <- download_source(pkg)
old_version <- sub(".*_(.*)\\.tar\\.gz$", "\\1", basename(old_tar))
r_cmd("INSTALL", "--no-docs", paste0("--library=", lib$old), old_tar)
src_dir <- getwd()
setwd(work)
r_cmd("build", "--no-build-vignettes", "--no-manual", shQuote(src_dir))
setwd(src_dir)
# The CRAN tarball can have the same name when the version was not changed yet
new_tar <- file.path(work, paste0(pkg, "_", desc[1, "Version"], ".tar.gz"))
r_cmd("INSTALL", "--no-docs", paste0("--library=", lib$new), new_tar)
api <- api_changes()
cat("::endgroup::\n")


# --- the dependents ----------------------------------------------------------------------------

for (dep in dependents) {
  cat("\n", dep, "\n", sep = "")
  result <- list(package = dep, tested = pkg, old_version = old_version, new_version = desc[1, "Version"],
                 r_version = R.version.string, api_changes = I(as.character(api$changes)))
  result <- tryCatch({
    tar <- download_source(dep)
    untar(tar, exdir = file.path(work, "src"))
    src <- file.path(work, "src", dep)
    d <- read.dcf(file.path(src, "DESCRIPTION"))
    field <- function(f) if (f %in% colnames(d)) gsub("\\s+", " ", d[1, f]) else ""
    result$version <- field("Version")
    result$maintainer <- trimws(sub("<.*", "", field("Maintainer")))
    result$bug_reports <- field("BugReports")
    result$uses_as <- I(Filter(function(f) grepl(paste0("(^|[ ,])", pkg, "([ ,(]|$)"), field(f)),
                               c("Depends", "Imports", "LinkingTo", "Suggests")))
    result$functions <- used_functions(src, api$exports)

    old <- run_check(tar, "old")
    new <- run_check(tar, "new")
    found <- new_problems(old, new)
    result$minutes <- old$minutes + new$minutes
    result$rerun <- FALSE

    # A new problem must appear twice: tests can also fail at random
    if (length(found$problems)) {
      cat("  new problems, checking again\n")
      again <- run_check(tar, "new")
      twice <- new_problems(old, again)
      result$minutes <- result$minutes + again$minutes
      result$rerun <- TRUE
      checks <- vapply(twice$problems, `[[`, "", "check")
      ids <- vapply(twice$failures, function(f) paste(f$file, f$test), "")
      found$problems <- Filter(function(p) p$check %in% checks, found$problems)
      found$failures <- Filter(function(f) paste(f$file, f$test) %in% ids, found$failures)
    }
    result$already_failing <- length(old$errors) > 0
    result$status <- if (length(found$problems)) "broken" else if (result$rerun) "random" else "ok"
    result$problems <- found$problems
    result$failures <- lapply(found$failures, function(f) test_code(src, f))
    patch <- file.path(getwd(), ".github", "revdep", "fixes", paste0(dep, ".patch"))
    if (result$status == "broken" && file.exists(patch)) {
      result$fix <- tryCatch(test_fix(dep, src, old, patch), error = function(e) paste("could not be tested:", conditionMessage(e)))
      cat("  fix:", result$fix, "\n")
    }
    if (result$status != "ok") {
      for (w in names(lib)) {
        log <- file.path(work, paste0("check_", w), paste0(dep, ".Rcheck"))
        to <- file.path(out_dir, "logs", dep, w)
        dir.create(to, recursive = TRUE, showWarnings = FALSE)
        file.copy(c(list.files(log, "^00.*\\.(log|out)$", full.names = TRUE),
                    list.files(file.path(log, "tests"), "\\.Rout(\\.fail)?$", full.names = TRUE)), to)
      }
    }
    result
  }, error = function(e) {
    result$status <- "not checked"
    result$reason <- conditionMessage(e)
    result
  })
  cat("  ->", result$status, if (!is.null(result$reason)) result$reason, "\n")
  jsonlite::write_json(result, file.path(out_dir, paste0(dep, ".json")), auto_unbox = TRUE, pretty = TRUE)
}
