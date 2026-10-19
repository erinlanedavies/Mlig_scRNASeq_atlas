#!/usr/bin/env Rscript
# Safely extend an existing renv.lock without dropping recorded packages.
#
# Usage (from project root, after installing packages with renv::install()):
#   ./biowulf/run_r.sh scripts/UpdateRenvLock.R hdf5r
#   ./biowulf/run_r.sh scripts/UpdateRenvLock.R newPackage anotherPackage
#
# Newly installed packages (including dependencies) are added automatically.
# Existing package records are preserved, except for packages explicitly named
# on the command line, whose records are updated to installed versions.
# No packages are installed or removed by this script.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L || any(args %in% c("-h", "--help"))) {
  cat("Usage: Rscript scripts/UpdateRenvLock.R PACKAGE [PACKAGE ...]\n",
      "Install packages first with renv::install().\n",
      "Adds newly installed packages and updates only named packages.\n", sep = "")
  quit(status = if (length(args) == 0L) 2L else 0L)
}
requested <- unique(args)
if (any(!grepl("^[A-Za-z][A-Za-z0-9.]*$", requested))) {
  stop("Invalid package name in arguments.")
}

if (!requireNamespace("renv", quietly = TRUE)) {
  stop("The renv package is unavailable. Activate the project environment first.")
}

# The launcher starts in the repository root. Do not guess a different project.
project <- normalizePath(getwd(), mustWork = TRUE)
lock_path <- file.path(project, "renv.lock")
if (!file.exists(lock_path) || !file.exists(file.path(project, "renv", "activate.R"))) {
  stop("Run this script from the root of an existing renv project.")
}
if (!identical(normalizePath(renv::project(), mustWork = TRUE), project)) {
  stop("The active renv project differs from the working directory. Refusing to modify lockfile.")
}

original <- renv::lockfile_read(lock_path)
old_names <- names(original$Packages)
if (length(old_names) == 0L) stop("Existing lockfile has no packages; refusing to proceed.")

# Snapshot ALL installed packages to a temporary file only; never snapshot
# directly over the original lockfile. This also captures installed dependencies.
tmp_snapshot <- tempfile(pattern = "renv-installed-", fileext = ".lock")

renv::snapshot(project = project, type = "all", lockfile = tmp_snapshot,
               prompt = FALSE)
installed <- renv::lockfile_read(tmp_snapshot)
unlink(tmp_snapshot)
installed_names <- names(installed$Packages)

missing_requested <- setdiff(requested, installed_names)
if (length(missing_requested)) {
  stop("Requested package(s) absent from installed-package snapshot: ",
       paste(missing_requested, collapse = ", "),
       ". Install them in this renv project first.")
}

# Add every newly installed package (including dependencies); do not silently
# change the pinned versions of unrelated packages already in the lockfile.
added <- setdiff(installed_names, old_names)
updated <- intersect(requested, old_names)
merged <- original
for (pkg in union(added, updated)) {
  merged$Packages[[pkg]] <- installed$Packages[[pkg]]
}

# Prevent producing a lockfile that omits any prior records.
stopifnot(all(old_names %in% names(merged$Packages)))

# Detect pinned packages that are absent or differ from installed versions.
# These are not overwritten without an explicit request.
unchanged <- setdiff(intersect(old_names, installed_names), updated)
drift <- unchanged[vapply(unchanged, function(pkg) {
  old <- original$Packages[[pkg]]
  now <- installed$Packages[[pkg]]
  !identical(old$Version, now$Version)
}, logical(1))]

if (length(added) == 0L && length(updated) == 0L) {
  cat("No new packages or requested updates to record. Lockfile unchanged.\n")
  quit(status = 0L)
}

# Write and validate a staged lockfile before touching the original.
staged <- tempfile(pattern = ".renv-staged-", tmpdir = project, fileext = ".lock")

renv::lockfile_write(merged, staged)
verified <- renv::lockfile_read(staged)
if (!all(old_names %in% names(verified$Packages)) ||
    !all(union(added, requested) %in% names(verified$Packages))) {
  stop("Staged lockfile failed package-inventory validation.")
}

backup <- paste0(lock_path, ".backup-", format(Sys.time(), "%Y%m%d-%H%M%S"))
if (!file.copy(lock_path, backup, overwrite = FALSE)) {
  stop("Could not back up existing renv.lock; original was not modified.")
}
if (!file.copy(staged, lock_path, overwrite = TRUE)) {
  stop("Could not replace renv.lock; restore backup from: ", backup)
}

unlink(staged)
cat("Updated: ", lock_path, "\n", sep = "")
cat("Backup:  ", backup, "\n", sep = "")
cat("Original packages: ", length(old_names), "\n", sep = "")
cat("Final packages:    ", length(verified$Packages), "\n", sep = "")
cat("Added:   ", if (length(added)) paste(sort(added), collapse = ", ") else "(none)", "\n", sep = "")
cat("Updated: ", if (length(updated)) paste(sort(updated), collapse = ", ") else "(none)", "\n", sep = "")
if (length(drift)) {
  cat("WARNING: Installed versions differ from pinned versions for: ",
      paste(sort(drift), collapse = ", "), "\n",
      "These records were preserved. Review renv::status() and update explicitly if needed.\n", sep = "")
}
cat("Review: git diff -- renv.lock\n")

