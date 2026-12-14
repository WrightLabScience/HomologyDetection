#!/usr/bin/env Rscript

# Usage:
# Rscript score_percentile.1.r <dir_path> <ext> <n_iter>

ARGS <- commandArgs(trailingOnly=TRUE)
print(ARGS)
dir_path <- ARGS[1]
ext <- ARGS[2]
n_iter <- as.integer(ARGS[3])

options(timeout=999999999)

######################## funtions ########################

# helper: shuffle the residue order within a sequence,
# preserving length and amino acid composition, destroying positional signal
shuffle_seq <- function(x) {
	chars <- strsplit(as.character(x), "")[[1]]
	paste(sample(chars), collapse = "")
}

# process a single fasta file, return a result row (as a string)
process_file <- function(fasta_path, n_iter) {
	AAs <- readAAStringSet(fasta_path)
	AAs <- RemoveGaps(AAs)

	AAs_ali.0 <- AlignSeqs(AAs, verbose=FALSE)
	score.0 <- ScoreAlignment(AAs_ali.0)
	PID.0 <- 1-DistanceMatrix(AAs_ali.0, type='dist', verbose=FALSE)[1]

	iter = 1
	scores.p <- c()
	while (iter <= n_iter) {
		# permute seqs in AAs
		AAs.p <- AAStringSet(sapply(AAs, shuffle_seq))

		AAs_ali.p <- AlignSeqs(AAs.p, verbose=FALSE)
		score.p <- ScoreAlignment(AAs_ali.p)
		scores.p <- c(scores.p, score.p)
		iter = iter + 1
	}

	# get percentile of score.0 in scores.p
	percentile <- mean(scores.p <= score.0) * 100        # what % of null scores it exceeds

	paste(basename(fasta_path), paste(names(AAs), collapse='\t'), PID.0, score.0, percentile, sep='\t')
}

######################## main ########################
library(DECIPHER, quietly = TRUE, verbose=FALSE)

set.seed(123)

fasta_files <- list.files(dir_path, pattern=paste0("\\.", ext, "$"), full.names=TRUE)

if (length(fasta_files) == 0) {
	stop(paste0("No *.fasta files found in ", dir_path))
}

cat('file\tnames\tPID\tscore\tpercentile\n')

for (f in fasta_files) {
	result <- tryCatch({
		process_file(f, n_iter)
	}, error = function(e) {
		cat('  ERROR:', conditionMessage(e), '\n', file=stderr())
		paste(basename(f), NA, NA, NA, NA, sep='\t')
	})
	cat(result, '\n')
}