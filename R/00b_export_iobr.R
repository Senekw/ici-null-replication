#!/usr/bin/env Rscript
# Step 00b -- export IOBR's signature_collection and sig_group to JSON.
#
# The as-published reconstruction rebuilds the original 90-set IOBR roster
# from IOBR's own group definitions, so it needs both objects. They ship as
# .rda files in the IOBR repository; this converts them once to
# signatures/.cache/iobr_signature_collection.json and iobr_sig_group.json.
#
# Usage:  Rscript R/00b_export_iobr.R

suppressPackageStartupMessages(library(jsonlite))

cache <- file.path("signatures", ".cache")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
options(timeout = 300)
base <- "https://raw.githubusercontent.com/IOBR/IOBR/master/data/"

for (f in c("signature_collection.rda", "sig_group.rda")) {
  dest <- file.path(cache, f)
  if (!file.exists(dest)) download.file(paste0(base, f), dest, mode = "wb", quiet = TRUE)
  load(dest)
}

write_json(lapply(signature_collection, as.character),
           file.path(cache, "iobr_signature_collection.json"), auto_unbox = FALSE)
write_json(lapply(sig_group, as.character),
           file.path(cache, "iobr_sig_group.json"))

desc <- readLines("https://raw.githubusercontent.com/IOBR/IOBR/master/DESCRIPTION")
writeLines(grep("^Version", desc, value = TRUE), file.path(cache, "iobr_version.txt"))
message(length(signature_collection), " signatures, ", length(sig_group),
        " groups; IOBR ", sub("^Version: *", "", grep("^Version", desc, value = TRUE)))
