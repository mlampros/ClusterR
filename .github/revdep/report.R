# Reads revdep-results/*.json, writes the summary of the run, and opens, updates or closes one
# issue per dependent (label 'revdep').
# Input: REVDEP_DEPENDENTS, REVDEP_R_VERSION, REVDEP_ISSUES (true/false), RUN_URL,
#        GITHUB_REPOSITORY, GH_TOKEN. With REVDEP_DRY_RUN set, the issues are only written to files.

env <- function(x, default = "") Sys.getenv(x, default)
expected <- strsplit(trimws(env("REVDEP_DEPENDENTS")), "\\s+")[[1]]
run_url <- env("RUN_URL")
dry_run <- nzchar(env("REVDEP_DRY_RUN"))

pkg <- read.dcf("DESCRIPTION", fields = "Package")[[1]]
version <- read.dcf("DESCRIPTION", fields = "Version")[[1]]

results <- lapply(setNames(expected, expected), function(d) {
  f <- file.path("revdep-results", paste0(d, ".json"))
  if (file.exists(f)) jsonlite::read_json(f)
  else list(package = d, status = "not checked", reason = "no result: its job stopped early, see the run")
})
status <- vapply(results, `[[`, "", "status")


# --- text --------------------------------------------------------------------------------------

# Output of other packages goes into code blocks only: no links, no @mentions, limited length
block <- function(x, lang = "", max = 6000) {
  x <- gsub("`{3,}", "'''", paste(x, collapse = "\n"))
  if (nchar(x) > max) x <- paste0(substr(x, 1, max), "\n... (shortened, the whole output is in the logs of the run)")
  paste0("```", lang, "\n", x, "\n```")
}
code_list <- function(x) if (length(x)) paste0("`", unlist(x), "()`", collapse = ", ") else "none found"

# Entries of the newest version in NEWS.md that name one of the functions
news_entries <- function(functions) {
  if (!file.exists("NEWS.md") || !length(functions)) return(character())
  news <- readLines("NEWS.md", warn = FALSE)
  heads <- grep("^#+ ", news)
  mine <- heads[grepl(version, news[heads], fixed = TRUE)]
  if (!length(mine)) return(character())
  news <- news[seq(mine[1] + 1, min(c(heads[heads > mine[1]] - 1, length(news))))]
  entry <- cumsum(grepl("^[*-] ", news))
  entries <- vapply(split(news[entry > 0], entry[entry > 0]), paste, "", collapse = "\n")
  hit <- vapply(entries, function(e) any(vapply(functions, function(f) {
    grepl(paste0("(?<![\\w.])", f, "(\\(|\\b)"), e, perl = TRUE)
  }, NA)), NA)
  trimws(unname(entries[hit]), "right")
}

# What kind of problem it is, from the messages, and the usual way to fix it on each side
diagnose <- function(r) {
  text <- paste(c(vapply(r$problems, `[[`, "", "text"), vapply(r$failures, `[[`, "", "message")), collapse = "\n")
  compare <- "(Expected .* to (equal|be identical|be equal)|not (equal|identical) to|Differences:)"
  only_compare <- length(r$failures) > 0 &&
    all(vapply(r$failures, function(f) f$kind == "Failure" && grepl(compare, f$message), NA))
  has <- function(p) grepl(p, text)
  if (length(r$api_changes) && has("could not find function|not an exported object|unused argument|not exported by")) {
    list(kind = "A function or an argument is gone",
         mine = "The old name or argument can stay for one more version, with a `lifecycle` deprecation warning.",
         theirs = "The code needs the new name or argument. A test of `utils::packageVersion(\"%s\")` makes it work with both versions.")
  } else if (has("caught segfault|memory not mapped|AddressSanitizer|\\*\\*\\* abort")) {
    list(kind = "R crashed",
         mine = "This is a bug in %s: a call from R code must never end the session.",
         theirs = "No change is needed, unless the crash is in its own compiled code (see the traceback).")
  } else if (has("compilation (terminated|failed)|fatal error:|undefined symbol|error: .* (was not declared|has no member)")) {
    list(kind = "The compiled code does not build or load",
         mine = "Functions, methods or arguments in `inst/include/` or `src/` were probably removed or renamed. The old ones can stay next to the new ones.",
         theirs = "The code needs the new C++ function or method, and `LinkingTo` the version that has it.")
  } else if (only_compare) {
    list(kind = "A result changed: the tests compare with fixed values",
         mine = "The change is then a bug in %s, and the failing check is a useful test case for the fix.",
         theirs = paste(
           "Tests that do not depend on the exact result pass with both versions of %s. Ways to get there:",
           "- a comparison with a direct call of the same %s function in the test, instead of numbers that were typed in,",
           "- a larger `tolerance` if the difference is only small,",
           "- a test of properties that always hold (size, names, range of the values),",
           "- the same numbering of the clusters on both sides before comparing, because cluster labels are arbitrary.", sep = "\n"))
  } else if (length(r$failures)) {
    list(kind = "A test stops with an error or fails in another way",
         mine = "A call that worked before and now stops, without an entry in NEWS.md, is a bug in %s. The test code above shows the call.",
         theirs = "The call in the code or test needs a change if the new error is intended, for example for invalid input.")
  } else {
    list(kind = "Another check got worse",
         mine = "The output above and the logs of both versions show the difference.",
         theirs = "Depends on the output below.")
  }
}

# One row per failing check: the fixed value in the test and the value it gets now
adjust_table <- function(r, mirror) {
  cell <- function(x) {
    x <- gsub("\\s+", " ", gsub("[`|<>@]", "", x))
    if (nchar(x) > 90) paste0(substr(x, 1, 87), "...") else x
  }
  rows <- vapply(r$failures, function(f) {
    m <- regmatches(f$message, regexec("^Expected (.*?) to (?:equal|be identical to|be equal to) (.*?)\\.\n", f$message, perl = TRUE))[[1]]
    now <- regmatches(f$message, regexec("`actual[^`]*`: *([^\n]*)", f$message))[[1]]
    was <- regmatches(f$message, regexec("`expected[^`]*`: *([^\n]*)", f$message))[[1]]
    where <- sprintf("%s, line %d", f$file, f$line)
    if (!is.null(f$path)) where <- sprintf("[%s](%s%s#L%d)", where, mirror, f$path, f$line)
    code <- function(x) if (length(x) == 2 && nzchar(x[2])) paste0("`", cell(x[2]), "`") else "see the details"
    sprintf("| %s | %s | %s | %s |", where, if (length(m)) paste0("`", cell(m[2]), "`") else cell(f$test), code(was), code(now))
  }, "")
  c(sprintf("| Test in %s | What it checks | Fixed value in the test | Value with %s %s |", r$package, pkg, r$new_version),
    "|---|---|---|---|", rows)
}

# What the authors of the dependent have to change: the checks, then the fix from fixes/ if there
# is one, otherwise general advice
to_adjust <- function(r, d, mirror) {
  patch <- file.path(".github", "revdep", "fixes", paste0(r$package, ".patch"))
  c(sprintf("## What %s has to adjust", r$package), "",
    sprintf("These adjustments are needed only if the change in %s is intended.", pkg), "",
    if (length(r$failures)) c(adjust_table(r, mirror), ""),
    if (!is.null(r$fix) && file.exists(patch)) c(
      switch(r$fix,
             "passes with both" = sprintf("**This change fixes it.** It was tested in this run: with it, %s passes with %s %s and %s, so it can be released before the new %s.",
                                          r$package, pkg, r$old_version, r$new_version, pkg),
             sprintf("**Proposed change.** Result of its test in this run: %s.", r$fix)),
      "", block(readLines(patch, warn = FALSE), "diff", 12000), "")
    else c(d$theirs, "", "_This is general advice for this kind of problem. No fix was tested._", ""))
}

issue_body <- function(r) {
  d <- lapply(diagnose(r), function(x) gsub("%s", pkg, x, fixed = TRUE))
  used <- unique(unlist(c(r$functions$package, r$functions$tests)))
  news <- news_entries(used)
  mirror <- sprintf("https://github.com/cran/%s/blob/%s/", r$package, r$version)
  tracker <- if (grepl("^https://", r$bug_reports)) sprintf("[where to report problems to them](%s)", r$bug_reports)
             else "contact address on its CRAN page"

  failures <- unlist(lapply(r$failures, function(f) c(
    sprintf("**%s**, line %d: \"%s\"%s", f$file, f$line, gsub("[`@<>\\[\\]]", "", f$test, perl = TRUE),
            if (!is.null(f$path)) sprintf(" ([code](%s%s#L%d))", mirror, f$path, f$line) else ""),
    "", block(f$message, max = 3000), "",
    if (!is.null(f$code)) c("<details><summary>The test (failing line marked with >>)</summary>", "", block(f$code, "r", 4000), "", "</details>", ""))))
  others <- Filter(function(p) !length(r$failures) || !grepl("tests", p$check), r$problems)

  c(sprintf("[%s](https://CRAN.R-project.org/package=%s) %s passes its checks with %s %s (CRAN) and has new problems with %s. Both checks of the new version showed them.",
            r$package, r$package, r$version, pkg, r$old_version, r$new_version),
    "",
    "## Which package needs a change", "",
    sprintf("- **%s**, if the change in %s is intended: %s the adjustments below, and %s stays as it is.",
            r$package, pkg, if (length(r$failures)) "its tests or code need" else "it needs", pkg),
    sprintf("- **%s**, if the change is not intended: it is then a bug in %s, and %s needs no change.", pkg, pkg, r$package),
    "",
    "\"Is the change intended?\" below lists the entries of NEWS.md that can explain it.",
    "",
    to_adjust(r, d, mirror),
    "## Details", "",
    "| | |", "|---|---|",
    sprintf("| Uses %s in | %s |", pkg, paste(unlist(r$uses_as), collapse = ", ")),
    sprintf("| %s functions in its code | %s |", pkg, code_list(r$functions$package)),
    sprintf("| %s functions in its tests | %s |", pkg, code_list(r$functions$tests)),
    sprintf("| Maintainer | %s (%s) |", gsub("[@|]", "", r$maintainer), tracker),
    sprintf("| Checked with | %s |", r$r_version),
    sprintf("| Run and logs | %s |", run_url),
    "",
    "### What broke", "",
    sprintf("**%s.**", d$kind), "",
    failures,
    unlist(lapply(others, function(p) c(sprintf("**%s**: %s", p$level, gsub("[`@<>]", "", p$check)), "", block(p$text), ""))),
    "### Is the change intended?", "",
    if (length(news)) c(
      sprintf("NEWS.md of %s has these entries for the functions that %s uses. If one of them explains the change, it is **intended** and the fix belongs in %s; if not, it is a **bug in %s**:",
              r$new_version, r$package, r$package, pkg), "", news, "")
    else c(sprintf("NEWS.md of %s has no entry for the functions that %s uses. The reason is not known; it can be a **bug in %s**.",
                   r$new_version, r$package, pkg), ""),
    if (length(r$api_changes)) c("Functions or arguments that are gone since the CRAN version:", "", paste("-", unlist(r$api_changes)), ""),
    sprintf("### If it is not intended: %s", pkg), "", d$mine, "",
    sprintf("This issue is updated by each run of `revdep-check` and closed when %s passes again.", r$package),
    # read back by the next run
    sprintf("<!-- revdep package=%s version=%s -->", r$package, r$new_version))
}


# --- summary of the run ------------------------------------------------------------------------

icon <- c(broken = "\U0001F534 new problems", random = "\U0001F7E1 failed once, then passed",
          "not checked" = "\u26AA not checked", ok = "\U0001F7E2 no change")
results <- results[order(match(status, names(icon)), names(results))]
status <- status[names(results)]
note <- vapply(results, function(r) {
  x <- switch(r$status, broken = sub("\\.$", "", diagnose(r)$kind), "not checked" = r$reason,
              if (isTRUE(r$already_failing)) "fails its checks with the CRAN version too" else "")
  substr(gsub("[|\n`@]", " ", x), 1, 200)
}, "")
minutes <- vapply(results, function(r) if (is.null(r$minutes)) "" else format(r$minutes), "")
summary <- c(
  sprintf("## Reverse dependencies of %s %s (R %s)", pkg, version, env("REVDEP_R_VERSION", "release")), "",
  sprintf("%d dependents: %d with new problems, %d without, %d not checked", length(status),
          sum(status == "broken"), sum(status %in% c("ok", "random")), sum(status == "not checked")), "",
  "| Package | Result | Minutes | |", "|---|---|---|---|",
  sprintf("| [%s](https://CRAN.R-project.org/package=%s) | %s | %s | %s |", names(results), names(results), icon[status], minutes, note))
file <- env("GITHUB_STEP_SUMMARY")
if (nzchar(file)) cat(summary, sep = "\n", file = file, append = TRUE) else cat(summary, sep = "\n")
for (p in names(status)[status == "broken"]) cat("::warning title=", p, "::new problems with ", pkg, " ", version, "\n", sep = "")


# --- issues ------------------------------------------------------------------------------------

title <- function(r) sprintf("Reverse dependency %s has new problems with %s %s", r$package, pkg, r$new_version)

if (dry_run) {
  dir.create("revdep-issues", showWarnings = FALSE)
  for (r in results[status == "broken"]) {
    writeLines(c(paste("#", title(r)), "", issue_body(r)), file.path("revdep-issues", paste0(r$package, ".md")))
  }
  quit(status = 0)
}
if (!identical(tolower(env("REVDEP_ISSUES", "true")), "true")) quit(status = 0)

gh <- function(...) {
  out <- system2("gh", shQuote(c(...)), stdout = TRUE)
  if (!is.null(attr(out, "status"))) stop("gh ", ..1, " ", ..2, " failed", call. = FALSE)
  out
}
repo <- env("GITHUB_REPOSITORY")
# 'pinned' keeps the stale workflow (stale-actions.yml) from closing the issues
gh("label", "create", "revdep", "--repo", repo, "--color", "D93F0B", "--force",
   "--description", "A CRAN package that uses this one has new problems")
gh("label", "create", "pinned", "--repo", repo, "--color", "0E8A16", "--force", "--description", "Not closed as stale")

open <- jsonlite::fromJSON(paste(gh("issue", "list", "--repo", repo, "--label", "revdep", "--state", "open", "--limit", "200", "--json", "number,body"),
                                 collapse = ""), simplifyVector = FALSE)
marker <- "<!-- revdep package=(\\S+) version=(\\S+) -->"
for (i in seq_along(open)) {
  m <- regmatches(open[[i]]$body, regexec(marker, open[[i]]$body))[[1]]
  open[[i]]$package <- if (length(m)) m[2] else ""
  open[[i]]$version <- if (length(m)) m[3] else "0"
}

for (r in results) {
  mine <- Filter(function(i) i$package == r$package, open)
  # A run on older code (another branch) says nothing about an issue of a newer version
  if (length(mine) && package_version(version) < package_version(mine[[1]]$version)) next
  if (r$status == "broken") {
    body <- tempfile(fileext = ".md")
    text <- paste(issue_body(r), collapse = "\n")
    if (nchar(text) > 60000) {   # GitHub's limit is 65536; the marker at the end must stay
      text <- paste0(substr(text, 1, 59000), "\n```\n\n</details>\n\n(shortened, see the logs of the run)\n",
                     tail(issue_body(r), 1))
    }
    writeLines(text, body, useBytes = TRUE)
    if (length(mine)) {
      gh("api", "--silent", "--method", "PATCH", sprintf("repos/%s/issues/%s", repo, mine[[1]]$number),
         "-f", paste0("title=", title(r)), "-F", paste0("body=@", body))
      cat("Updated issue", mine[[1]]$number, "for", r$package, "\n")
    } else {
      cat("Opened", gh("issue", "create", "--repo", repo, "--title", title(r), "--body-file", body,
                       "--label", "revdep", "--label", "pinned"), "\n")
    }
  } else if (r$status == "ok" && length(mine)) {
    gh("issue", "close", mine[[1]]$number, "--repo", repo, "--comment",
       sprintf("%s %s passes its checks with %s %s: %s", r$package, r$version, pkg, version, run_url))
    cat("Closed issue", mine[[1]]$number, "for", r$package, "\n")
  }
}
