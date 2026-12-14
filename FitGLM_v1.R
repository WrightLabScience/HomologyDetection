# https://h2o-release.s3.amazonaws.com/h2o/rel-3.46.0/11/index.html
# https://docs.h2o.ai/h2o/latest-stable/h2o-docs/data-science/glm.html

cutoff <- 0.95 # threshold for prediction
partial <- 0.05 # pAUROC integration range (> 0 and <<= 1)
MAX_COUNT <- 10L # maximum attempts at fitting
MAX_FEATS <- 31L # maximum number of features in model
colors <- c("#C80026", "#F2B209", "#10704D", "black")

r1 <- read.table("~/Desktop/Orthology/data/AlphaFoldBench/data/CATH/out_inter_pairs_v4.txt",
	sep="\t",
	header=TRUE)
r2 <- read.table("~/Desktop/Orthology/data/AlphaFoldBench/data/CATH/out_intra_pairs_v4.txt",
	sep="\t",
	header=TRUE)

r <- rbind(cbind(r1, homology=FALSE),
	cbind(r2, homology=TRUE))

layout(matrix(1:20, 4, 5))
for (i in 1:20 + 10) {
	plot(ecdf(r[[i + 2L]][r$homology]),
		col="green", verticals=TRUE, pch=NA,
		main=colnames(r)[i + 2L])
	plot(ecdf(r[[i + 2L]][!r$homology]),
		col="red", verticals=TRUE, pch=NA,
		add=TRUE)
}

r <- cbind(globalpid=100*r$nIdentali/r$Lall, # includes gaps
	localpid=100*r$nIdentali/r$Lali, # excludes gaps
	localwpid=100*r$nIdentwali/r$Lwali,
	TMmin=pmin(r$TMS, r$TML),
	TMmax=pmax(r$TMS, r$TML),
	alicov=r$Lali/r$Lall,
	aliwcov=r$Lwali/r$Lall,
	Ldiff=abs(r$LS - r$LL)/pmin(r$LS, r$LL),
	Lmin=pmin(r$LS, r$LL),
	Lmax=pmax(r$LS, r$LL),
	gaps=r$Lall - r$Lali,
	r)

################################################################################

library(h2o)

h2o.init()

# remove collinear and redundant columns (needed for h2o)
w <- which(sapply(r, is, "character"))
qr_decomp <- qr(r[, -w], pivot = TRUE)
collinear <- qr_decomp$pivot[seq(qr_decomp$rank + 1, ncol(r) - length(w))]
m <- match(c("TMS", "TML", # redundant with TMmax/TMmin
		"LS", "LL"), # redudant with Lmin/Lmax
	colnames(r))
train <- r[, -c(w, seq_along(r)[-w][collinear], m)]

#aml <- h2o.automl(y="homology",
#	training_frame=as.h2o(train),
#	max_runtime_secs=1*60,
#	seed=123L)
#lb <- as.data.frame(h2o.get_leaderboard(aml, extra_columns="all"))

feats <- character()
VALs <- numeric(min(MAX_FEATS, ncol(train) - 1L))
AICs <- rep(NA_real_, length(VALs))
models <- vector("list", length(VALs))

for (i in seq_along(VALs)) {
	print(i)
	for (j in seq_along(VALs)) {
		if (colnames(train)[j] %in% feats)
			next
		
		count <- 0L
		repeat {
			temp <- try(h2o.glm(y="homology",
				training_frame=as.h2o(train[, c(feats[seq_len(i - 1L)], colnames(train)[j], "homology")]),
				interactions=c(feats[seq_len(i - 1L)], colnames(train)[j]),
				family="binomial",
				compute_p_values=TRUE,
				alpha=0.5, # 0=ridge regression, 1=LASSO
				lambda_search=TRUE,
				lambda_min_ratio=1e-10,
				nfolds=5,
				calc_like=TRUE,
				seed=i + count),
				silent=TRUE)
			count <- count + 1L
			if (!is(temp, "try-error") || # done
				i == 1L || # no interactions allowed
				count == MAX_COUNT) # too many tries
				break
		}
		if (is(temp, "try-error")) {
			repeat {
				temp <- try(h2o.glm(y="homology",
					training_frame=as.h2o(train[, c(feats[seq_len(i - 1L)], colnames(train)[j], "homology")]),
					family="binomial",
					compute_p_values=TRUE,
					alpha=0.5, # 0=ridge regression, 1=LASSO
					lambda_search=TRUE,
					lambda_min_ratio=1e-10,
					nfolds=5,
					calc_like=TRUE,
					seed=i + count),
					silent=TRUE)
				count <- count + 1L
				if (!is(temp, "try-error"))
					break
				if (count == MAX_COUNT)
					stop("Problem.")
			}
		}
		
		perf <- h2o.performance(temp, xval=TRUE)
		FPR <- perf@metrics$thresholds_and_metric_scores$fpr
		TPR <- perf@metrics$thresholds_and_metric_scores$tpr
		VAL <- integrate(approxfun(c(0, FPR, 1), c(0, TPR, 1)),
			lower=0, upper=partial)$value/partial # pAUROC
		#VAL <- h2o.performance(temp, xval=TRUE)
		#VAL <- AUC@metrics$Gini # AUC, pr_auc, Gini, r2
		print(colnames(train)[j])
		print(VAL)
		
		if (VAL > VALs[i]) {
			VALs[i] <- VAL
			feats[i] <- colnames(train)[j]
			models[[i]] <- temp # best model
			AICs[i] <- h2o.aic(temp)
		}
	}
	print(feats)
}

dev.new(height=3, width=3)
par(mar=c(4, 4, 1, 1))
plot(VALs,
	xlab="Number of features",
	ylab="Partial AUROC", ylim=c(0.86, 0.94))

points(1:3, VALs[1:3], pch=16, col=colors)
choice <- which.min(AICs)
points(choice, VALs[choice], pch=16)

dev.new(height=3, width=3)
par(mar=c(4, 4, 1, 1))
plot(NA,
	xlim=c(0, 0.01),
	ylim=c(0, 1),
	bty="n",
	xaxs="i",
	yaxs="i",
	type="l",
	lwd=2,
	ylab="True positive rate",
	xlab="False positive rate",
	panel.first={
		#abline(a=0, b=1, lty=2, col="gray")
	},
	xpd=NA)

for (i in c(1:3, choice)) { # note: ends on the chosen model
	model <- models[[i]]
	
	perf <- h2o.performance(model, xval=TRUE)
	FPR <- perf@metrics$thresholds_and_metric_scores$fpr
	TPR <- perf@metrics$thresholds_and_metric_scores$tpr
	thresh <- perf@metrics$thresholds_and_metric_scores$threshold
	
	lines(c(0, FPR, 1), c(0, TPR, 1), lwd=2, col=colors[ifelse(i > 3L, 4L, i)])
	w <- which.min(abs(thresh - cutoff))
	points(FPR[w], TPR[w], xpd=NA, pch=4, col=colors[ifelse(i > 3L, 4L, i)])
}
legend("bottomright",
	paste(c(1:3, choice), ifelse(seq_along(colors) == 1L, "feature", "features")),
	lty=1,
	lwd=2,
	col=colors,
	bty="n")

# look at variable importance
# A 1-standard-deviation increase in the predictor variable multiplies the odds of the outcome occurring by \(\exp(\beta)\).
# where \beta is the standardized coefficient

std_coefs <- model@model$standardized_coefficient_magnitudes # standardized coefficients
std_coefs <- setNames(std_coefs[, "coefficients"], std_coefs[, "names"])
coefs <- model@model$coefficients_table
pvals <- model@model$coefficients_table$p_value
pvals <- setNames(pvals, coefs$names)
coefs <- setNames(coefs$coefficients, coefs$names)

vals <- cbind(coefs, pvals, std_coefs=std_coefs[names(coefs)])

save(vals, coefs, pvals, std_coefs, FPR, TPR, thresh, feats, file="~/Desktop/Orthology/data/AlphaFoldBench/data/CATH/coefs_v2.RData", compress="xz")

dev.new(height=3, width=3)
par(mar=c(4, 10, 1, 1))
o <- order(vals[, "pvals"], na.last=NA)
o <- o[!is.na(vals[o, "std_coefs"])]
barplot((vals[, "std_coefs"]*sign(vals[, "coefs"]))[o],
	xlab="Standardized coefficient",
	horiz=TRUE,
	las=2)

# plot major variables

vars <- c('Minimum TM-score'="TMmin",
	'Substitution Z-score'="zscoreali",
	'Average RMSD (\u00c5)'="RMSD",
	'Well-aligned residues'="Lwali",
	'Bootstrap p-value'="pvalali",
	'Local percent identity (%)'="localpid")
dev.new(height=5, width=7)
layout(matrix(seq_along(vars), nrow=2L, byrow=TRUE))
for (i in seq_along(vars)) {
	if (i %% 3L == 1L) {
		par(mar=c(4, 3, 1, 1))
	} else if (i %% 3L == 2L) {
		par(mar=c(4, 2, 1, 2))
	} else {
		par(mar=c(4, 1, 1, 3))
	}
	plot(ecdf(r[[vars[i]]][train$homology]),
		col="darkgreen", verticals=TRUE, pch=NA,
		xlab="",
		ylab="",
		xlim=range(r[[vars[i]]]),
		main="",
		col.01line=NA)
	plot(ecdf(r[[vars[i]]][!train$homology]),
		col="darkorchid3", verticals=TRUE, pch=NA,
		add=TRUE,
		col.01line=NA)
	mtext(names(vars)[i], 1, line=2, cex=par("cex"))
	if (i %% 3L == 1L)
		mtext("Empirical CDF", 2, line=2, cex=par("cex"))
}
legend("bottomright",
	c("Homologous", "Non-homologous"),
	lty=1, col=c("darkgreen", "darkorchid3"),
	bty="n")

# construct model prediction function

pred <- rep(unname(coefs[1L]), nrow(train))
for (i in seq_along(coefs)[-1L]) {
	nms <- names(coefs)[i]
	if (nms %in% colnames(train)) {
		pred <- pred + coefs[i]*train[[nms]]
	} else {
		nms1 <- colnames(train)[startsWith(nms, paste0(colnames(train), "_"))]
		nms2 <- colnames(train)[endsWith(nms, paste0("_", colnames(train)))]
		if (length(nms1) != 1L || length(nms2) != 1L)
			stop("Naming problem.")
		pred <- pred + coefs[i]*train[[nms1]]*train[[nms2]]
	}
}
pred <- exp(pred)
pred <- pred/(1 + pred)

write.table(cbind(r, pred=pred),
	"~/Desktop/Orthology/data/AlphaFoldBench/data/CATH/all_pairs.tsv",
	sep="\t",
	row.names=FALSE,
	quote=FALSE)

# output table

cat(paste(seq_along(feats), feats, sep="\t"), sep="\n")

cat("Feature\tCoefficient\tStandardized coefficient\tp-value\n")
cat("Intercept",
	"\t",
	coefs[1L],
	"\t\t",
	pvals[1L],
	"\n",
	sep="")
for (i in seq_along(coefs)[-c(1, which(coefs == 0))]) {
	nms <- names(coefs)[i]
	if (nms %in% colnames(train)) {
		cat(nms)
	} else {
		nms1 <- colnames(train)[startsWith(nms, paste0(colnames(train), "_"))]
		nms2 <- colnames(train)[endsWith(nms, paste0("_", colnames(train)))]
		cat(nms1, "*", nms2)
	}
	cat("\t")
	cat(formatC(coefs[i], digits=6, width=1))
	cat("\t")
	cat(formatC(std_coefs[i - 1L], digits=6, width=1))
	cat("\t")
	cat(formatC(pvals[i], digits=6, width=1))
	cat("\n")
}
