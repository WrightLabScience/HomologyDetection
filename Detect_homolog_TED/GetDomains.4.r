#!/usr/bin/env Rscript

# Usage:
# Rscript GetDomains.3.r 1 100 UP000000805_243232_METJA_v6

ARGS <- commandArgs(trailingOnly=TRUE)
print(ARGS)
batch_i <- as.integer(ARGS[1])
batch_size <- as.integer(ARGS[2])
lookup_file <- ARGS[3]
max_wait <- as.integer(ARGS[4])

options(timeout=999999999)

######################## main ########################
lookup <- read.table(lookup_file, sep='\t', header=FALSE, col.names=c('ted_id', 'idx', 'cath'), quote='', comment.char='')

idx_start <- batch_i * batch_size + 1 # OSG ProcId starts from 0
if (idx_start > nrow(lookup)) {
	cat(sprintf("# batch_i %d exceeds total rows (%d), exiting\n", batch_i, nrow(lookup)))
	quit(status=0)
}
idx_end <- min((batch_i + 1) * batch_size, nrow(lookup))

# subset to this job's batch
batch <- lookup[idx_start:idx_end, ]
cat(sprintf("# Processing rows %d-%d of %d total\n", idx_start, idx_end, nrow(lookup)))

for (i in seq_len(nrow(batch))) {
	ted_id <- batch[i,'ted_id']
	fname  <- paste0(batch[i,'idx'], '.pdb')

	if (file.exists(fname)) {
		cat(sprintf("  already exists locally, skipping: %s\n", fname))
		next
	}
	
	# download with retry
	url <- paste0("https://ted.cathdb.info/api/v1/files/", ted_id, ".pdb")
	t <- simpleError("init")
	max_retries <- 10
	for (retry in 1:max_retries) {
		t <- try(download.file(url, fname, quiet=TRUE), silent=TRUE)
		if (!is(t, "try-error")) break
		wait <- min(2^retry, max_wait)  # 2, 4, 8, 16, 32, 64, 128, 256, 512, 600 sec
		cat(sprintf("  retry %d/%d, waiting %ds...\n", retry, max_retries, wait))
		Sys.sleep(wait)
	}

	if (is(t, "try-error")) {
		cat(sprintf("  ERROR: failed to download %s\n", ted_id))
	} else {
		# verify file has ATOM records
		pdb_content <- readLines(fname, warn=FALSE)
		if (any(grepl("^ATOM|^HETATM", pdb_content))) {
			cat(sprintf("  [%d/%d] %s -> %s\n", i, nrow(batch), ted_id, fname))
		} else {
			cat(sprintf("  WARNING: %s has no ATOM records, removing\n", ted_id))
			file.remove(fname)
		}
	}
}
cat("# Done\n")