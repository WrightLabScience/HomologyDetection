library(DECIPHER)

path <- "~/Desktop/Orthology/data/AlphaFoldBench/data/MULTI/20260901/"
labels <- "~/Desktop/Orthology/data/AlphaFoldBench/data/CATH/cath-b-newest-names.txt"
taxa_tree <- "phyliptree.phy" # https://www.ncbi.nlm.nih.gov/Taxonomy/CommonTree/wwwcmt.cgi

threshold <- 0.05 # alpha for statistical significance (> 0 && << 1)
terms <- 1e6L # number of terms to compute in the Horwitz zeta function (>> 0L)
MAXIT <- 1e4 # maximum optimization iterations (>> 0L)
keep <- 20L # number of top domains to show in heatmap
MIN_COM <- 90 # minimum BUSCO completion (%)
MAX_DUP <- 5 # maximum BUSCO duplication (%)
palette("Classic Tableau") # selected color palette

kingdoms <- c("Archaea"="Archaea",
	"Bacteria"="Bacteria",
	"Eukarya"="Plantae",
	"Eukarya"="Fungi",
	"Eukarya"="Protista",
	"Eukarya"="Animalia")

ls <- list.files(path, pattern="\\.out\\.tsv\\.gz$")
spp <- gsub("^.+\\.([0-9]+)\\.out\\.tsv\\.gz$", "\\1", ls)

species <- read.table(paste0(path, "proteomes_v3.txt"), sep="\t", header=TRUE)
if (any(!spp %in% species$taxid))
	stop("Missing species in proteomes file.")

DUP <- gsub("^.* D:([0-9.]+)%.*$", "\\1", species$BUSCO)
COM <- gsub("^C:([0-9.]+)%.*$", "\\1", species$BUSCO)
w <- which(as.numeric(COM) > MIN_COM &
	as.numeric(DUP) < MAX_DUP &
	species$taxid %in% spp) # data exists
w <- match(species$taxid[w], spp)
ls <- ls[w]
spp <- spp[w]

species <- species[species$taxid %in% spp,]
species_nms <- strsplit(species$species, " ", fixed=TRUE)
species_nms <- sapply(species_nms,
	function(x)
		paste(substring(x[1L], 1L, 1L), x[2L], sep=". "))
cat(species$taxid, sep="\n") # for generating the taxonomic tree

labs <- readLines(labels)
labs <- regmatches(labs,
	gregexpr("^.*? ", labs),
	invert=NA)
labs <- setNames(sapply(labs, `[`, 3L),
	gsub(" +$", "", sapply(labs, `[`, 2L)))
labs <- c(labs, `-`="Unannotated")

getCurve <- function(params, PMF=TRUE, n=terms) {
	a <- params[1L] # exponent
	if (length(params) > 1L) {
		b <- params[2L]
	} else {
		b <- 0 # baseline preference
	}
	if (length(params) > 2L) {
		c <- params[3L]
	} else {
		c <- Inf
	}
	
	y <- seq_len(n)
	y <- exp(-(y/c))*(y + b)^-a
	y <- y/sum(y)
	
	if (PMF) {
		y
	} else { # cumulative function: CDF(x > t)
		1 - cumsum(c(0, y[-length(y)]))
	}
}

fitParams <- function(counts, parameters) {
	# input is tabulated counts (may include zeros)
	# parameters is the number of parameters
	# output is parameters of fitted object
	
	if (!length(parameters) %in% 1:3)
		stop("Invalid number of parameters.")
	
	N <- sum(counts) # total number of datapoints
	counts <- counts/seq_along(counts) # frequencies of family sizes
	counts <- counts/sum(counts) # normalize
	
	values <- which(counts > 0L)
	counts <- counts[values]
	
	lik <- function(params) {
		if (params[1L] <= 1) # a
			return(Inf)
		if (length(params) > 1L && params[2L] <= -1) # b
			return(Inf)
		if (length(params) > 2L && params[3L] <= 0) # c
			return(Inf)
		
		y <- getCurve(params)
		
		-N*sum(log(y[values])*counts) # N*sum(p*log(lik))
	}
	
	if (length(parameters) > 1L) {
		o <- optim(parameters, lik, control=list(maxit=MAXIT))
	} else { # single exponent
		o <- optimize(lik, c(0.1, 5))
		o <- list(par=o$minimum, value=o$objective)
	}
}

getLogNormal <- function(params, PMF=TRUE, n=terms) {
	mu <- params[1L]
	sigma <- params[2L]
	
	y <- seq_len(n)
	y <- plnorm(y, mu, sigma, lower.tail=FALSE, log.p=TRUE)
	y <- c(0, y[-length(y)]) + log1p(-exp(y - c(0, y[-length(y)])))
	y <- exp(y)
	
#	y <- plnorm(y - 0.5, mu, sigma, lower.tail=FALSE, log.p=TRUE)
#	y <- y[-length(y)] + log(1 - exp(y[-1L] - y[-length(y)])) - y[1L]
#	y <- exp(y)
	
	if (PMF) {
		y
	} else { # cumulative function: CDF(x > t)
		1 - cumsum(c(0, y[-length(y)]))
	}
}

fitLogNormal <- function(counts, parameters) {
	# input is tabulated counts (may include zeros)
	# parameters is the initial mu and sigma
	# output is parameters of fitted object
	
	N <- sum(counts) # total number of datapoints
	counts <- counts/seq_along(counts) # frequencies of family sizes
	counts <- counts/sum(counts) # normalize
	
	values <- which(counts > 0L)
	counts <- counts[values]
	
	lik <- function(params) {
		if (params[2L] < 0) # sigma
			return(Inf)
		
		y <- getLogNormal(params)
		if (sum(y) > 1)
			return(Inf)
		
		-N*sum(log(y[values])*counts) # N*sum(p*log(lik))
	}
	
	o <- optim(parameters, lik, control=list(maxit=MAXIT))
}

getWeibull <- function(params, PMF=TRUE, n=terms) {
	alpha <- params[1L]
	beta <- params[2L]
	
	y <- seq_len(n)
	#y <- exp(-((y - 1)/beta)^alpha) - exp(-(y/beta)^alpha) # numerically unstable
	A <- ((y - 1)/beta)^alpha
	B <- (y/beta)^alpha
	y <- -expm1(-(B - A))*exp(-A) # already normalized
	
	if (PMF) {
		y
	} else { # cumulative function: CDF(x > t)
		1 - cumsum(c(0, y[-length(y)]))
	}
}

fitWeibull <- function(counts, parameters) {
	# input is tabulated counts (may include zeros)
	# parameters is the initial a and b
	# output is parameters of fitted object
	
	N <- sum(counts) # total number of datapoints
	counts <- counts/seq_along(counts) # frequencies of family sizes
	counts <- counts/sum(counts) # normalize
	
	values <- which(counts > 0L)
	counts <- counts[values]
	
	lik <- function(params) {
		if (params[1L] <= 0) # shape (alpha)
			return(Inf)
		if (params[2L] <= 0) # scale (beta)
			return(Inf)
		
		y <- getWeibull(params)
		
		-N*sum(log(y[values])*counts) # N*sum(p*log(lik))
	}
	
	o <- optim(parameters, lik, control=list(maxit=MAXIT))
}

res <- matrix(NA_real_,
	nrow=length(spp),
	ncol=12L,
	dimnames=list(spp,
		c("total", "singletons", "mean", "max",
			"a", "b", "c",
			"LnL1", "LnL2", "LnL3", "LnL_LN", "LnL_DW")))
CATH <- t <- fit1 <- fit2 <- fit3 <- fitLN <- fitDW <- setNames(vector("list", length(ls)), spp)
pBar <- txtProgressBar(style=3L)
for (i in seq_along(ls)) {
	domains <- read.table(paste0(path, "lookupCATH_", spp[i], ".tsv"))
	if (any(domains$V2 != seq_len(nrow(domains))))
		stop("Unexpected domain order.")
	pairs <- read.table(paste0(path, "pred.", spp[i], ".out.tsv.gz"), header=TRUE)
	
	rS <- tapply(rep(ifelse(is.infinite(exp(pairs$pred)),
			0,
			1 - exp(pairs$pred)/(1 + exp(pairs$pred))), 2L),
		factor(domains$V1[c(pairs$PDBS, pairs$PDBL)],
			levels=domains$V1),
		p.adjust,
		method="fdr",
		n=nrow(domains) - 1L) # total tests - self
	rS <- sapply(rS, function(x) sum(x < threshold)) # rowSums
	CATH[[i]] <- tapply(rS, gsub("^([0-9]+\\.[0-9]+\\.[0-9]+)\\.[0-9]+$", "\\1", domains$V3), max)
	t[[i]] <- tabulate(rS + 1L) # counts
	
	fit1[[i]] <- fitParams(t[[i]],
		1) # only exponent (~ Pareto)
	fit2[[i]] <- fitParams(t[[i]],
		c(fit1[[i]]$par, 0)) # add shift (~ generalized Pareto)
	fit3[[i]] <- fitParams(t[[i]],
		c(fit2[[i]]$par, length(t[[i]]))) # add exponential cutoff
	fitLN[[i]] <- fitLogNormal(t[[i]],
		c(mean(log(rS + 1L)), sd(log(rS + 1L)))) # lognormal
	fit <- cumsum(t[[i]]/sum(t[[i]]))
	fit <- fit[fit < 1]
	fit <- lm(log(-log(1 - fit))~log(seq_along(fit)))
	fit <- unname(coef(fit))
	fitDW[[i]] <- fitWeibull(t[[i]],
		c(fit[2L], exp(-fit[1L]/fit[2L]))) # discrete Weibull
	
	setTxtProgressBar(pBar, i/length(ls))
}
close(pBar)

# verify PMFs sum to one over 1:terms
all.equal(sapply(fit1, function(x) sum(getCurve(x$par))), rep(1, length(ls)), check.attributes=FALSE)
all.equal(sapply(fit2, function(x) sum(getCurve(x$par))), rep(1, length(ls)), check.attributes=FALSE)
all.equal(sapply(fit3, function(x) sum(getCurve(x$par))), rep(1, length(ls)), check.attributes=FALSE)
all.equal(sapply(fitLN, function(x) sum(getLogNormal(x$par))), rep(1, length(ls)), check.attributes=FALSE)
all.equal(sapply(fitDW, function(x) sum(getWeibull(x$par))), rep(1, length(ls)), check.attributes=FALSE)

for (i in seq_along(ls)) {
	counts <- t[[i]]
	counts <- counts/seq_along(counts)
	values <- which(counts != 0)
	
	pdf(paste0(path, "plot_", spp[i], ".pdf"),
		height=7, width=3)
	layout(matrix(1:3))
	
	par(mar=c(3, 4, 1, 1), cex=0.8)
	plot(seq_along(t[[i]]) - 1L,
		100*t[[i]]/sum(t[[i]]),
		pch=NA,
		xlab="",
		ylab="")
	segments(seq_along(t[[i]]) - 1L, 0, seq_along(t[[i]]) - 1L, 100*t[[i]]/sum(t[[i]]))
	mtext("Homologs per domain", 1, line=2, cex=par("cex"))
	mtext("Relative frequency (%)", 2, line=2, cex=par("cex"))
	text(0L, 100*t[[i]][1L]/sum(t[[i]]),
		paste("\n\u2190 Singleton domains (", round(100*t[[i]][1L]/sum(t[[i]]), 1), "%)", sep=""),
		pos=4L)
	legend("bottomright",
		paste("Mean =", round(sum(t[[i]]*(seq_along(t[[i]]) - 1L))/sum(t[[i]]), 1)),
		bty="n",
		inset=c(0, 0.05))
	
	# PMF
	par(mar=c(2, 4, 2, 1), cex=0.8)
	plot(values,
		counts[values],
		log="xy",
		xlab="",
		ylab="",
		pch=4,
		col="#00000088")
	lines(getCurve(fit1[[i]]$par)*sum(counts),
		col=1, lwd=2)
	lines(getCurve(fit2[[i]]$par)*sum(counts),
		col=2, lwd=2)
	lines(getCurve(fit3[[i]]$par)*sum(counts),
		col=3, lwd=2)
	lines(getLogNormal(fitLN[[i]]$par)*sum(counts),
		col=4, lwd=2)
	lines(getWeibull(fitDW[[i]]$par)*sum(counts),
		col=5, lwd=2)
	points(values,
		counts[values],
		pch=16,
		cex=0.2) # add small points on top of curves
	mtext(bquote("Frequency in" ~ italic(.(species_nms[match(spp[i], species$taxid)]))),
		2, line=2, cex=par("cex"))
	legend("topright",
		legend=c("a", "a+b", "a+b+c"),
		title=expression(underline("Parameters")),
		lwd=2,
		col=1:3,
		bty="n")
	legend("bottomleft",
		legend=c("Log-normal", "Weibull"),
		lwd=2,
		col=4:5,
		bty="n")
	
	# CDF
	par(mar=c(3, 4, 1, 1))
	plot(values,
		1 - cumsum(c(0, counts[-length(counts)]/sum(counts)))[values],
		log="xy",
		xlab="",
		ylab="",
		pch=4,
		col="#00000088")
	lines(getCurve(fit1[[i]]$par, PMF=FALSE),
		col=1, lwd=2)
	lines(getCurve(fit2[[i]]$par, PMF=FALSE),
		col=2, lwd=2)
	lines(getCurve(fit3[[i]]$par, PMF=FALSE),
		col=3, lwd=2)
	lines(getLogNormal(fitLN[[i]]$par, PMF=FALSE),
		col=4, lwd=2)
	lines(getWeibull(fitDW[[i]]$par, PMF=FALSE),
		col=5, lwd=2)
	mtext("Survival function",
		2, line=2, cex=par("cex"))
	mtext("Domain family size", 1, line=2, cex=par("cex"))
	
	dev.off()
	
	res[spp[i], "singletons"] <- t[[i]][1L] # number of singletons
	res[spp[i], "mean"] <- sum(t[[i]]*(seq_along(t[[i]]) - 1L))/sum(t[[i]]) # average homologs per domain
	res[spp[i], "max"] <- length(t[[i]]) - 1L # maximum homologs per domain
	res[spp[i], "total"] <- sum(t[[i]]) # total domains
	res[spp[i], "a"] <- fit3[[i]]$par[1L] # a
	res[spp[i], "b"] <- fit3[[i]]$par[2L] # b
	res[spp[i], "c"] <- fit3[[i]]$par[3L] # c
	res[spp[i], "LnL1"] <- fit1[[i]]$value
	res[spp[i], "LnL2"] <- fit2[[i]]$value
	res[spp[i], "LnL3"] <- fit3[[i]]$value
	res[spp[i], "LnL_LN"] <- fitLN[[i]]$value
	res[spp[i], "LnL_DW"] <- fitDW[[i]]$value
}

################################################################################

kingdom <- species[match(rownames(res), species$taxid), "kingdom"]
realm <- names(kingdoms)[match(kingdom, kingdoms)]

dev.new(height=7, width=5)
layout(matrix(c(1, 1, 2:7), nrow=4L, byrow=TRUE), height=c(0.1, 1, 1, 1))

par(mar=c(0, 0, 0, 0))
plot(NA, xlim=c(0, 1), ylim=c(0, 1), xlab="", ylab="", bty="n", xaxt="n", yaxt="n")
legend("bottomleft",
	legend=unique(names(kingdoms)),
	text.col=seq_along(unique(names(kingdoms))),
	col=seq_along(unique(names(kingdoms))),
	pch=seq_along(unique(names(kingdoms))) - 1L,
	bty="n",
	ncol=length(unique(names(kingdoms))),
	inset=c(0.3, -1.5),
	xpd=NA)

par(mar=c(1, 4, 3, 1))
plot(res[, "total"],
	res[, "mean"],
	xlab="",
	ylab="",
	log="xy",
	col=match(realm, names(kingdoms)),
	pch=match(realm, names(kingdoms)) - 1L)
mtext("Mean homologs per domain", 2, line=2, cex=par("cex"))
fit <- lm(log(res[, "mean"])~log(res[, "total"]))
print(fit) # slope is the polynomial degree
rho <- summary(fit)$r.squared
print(coef(fit)[2L]) # slope of best fit line
rho <- cor(res[, "mean"], res[, "total"], method="spearman")
legend("topleft",
	legend=bquote(italic("\u03c1") == .(round(rho, 2L))),
	bty="n",
	inset=c(-0.05, 0))

plot(res[, "max"],
	res[, "b"],
	xlab="",
	ylab="",
	log="x",
	col=match(realm, names(kingdoms)),
	pch=match(realm, names(kingdoms)) - 1L)
mtext(expression("Power-law shift ("*italic("b")*")"), 2, line=2, cex=par("cex"))
rho <- cor(res[, "b"], res[, "max"], method="spearman")
print(rho)
legend("topright",
	legend=bquote(italic("\u03c1") == .(round(rho, 2L))),
	bty="n",
	inset=c(0.02, 0))

par(mar=c(2, 4, 2, 1))
plot(res[, "total"],
	res[, "a"],
	xlab="",
	ylab="",
	log="xy",
	col=match(realm, names(kingdoms)),
	pch=match(realm, names(kingdoms)) - 1L)
mtext(expression("Power-law exponent ("*italic("a")*")"), 2, line=2, cex=par("cex"))
rho <- cor(res[, "a"], res[, "total"], method="spearman")
print(rho)
legend("topright",
	legend=bquote(italic("\u03c1") == .(round(rho, 2L))),
	bty="n",
	inset=c(0.02, 0))

plot(res[, "max"],
	res[, "c"],
	xlab="",
	ylab="",
	log="xy",
	col=match(realm, names(kingdoms)),
	pch=match(realm, names(kingdoms)) - 1L,
	panel.first={
		abline(a=0, b=1, lty=2)
	})
mtext(expression("Exponential cutoff ("*italic("c")*")"), 2, line=2, cex=par("cex"))
rho <- cor(res[, "c"], res[, "max"], method="spearman")
print(rho)
legend("topleft",
	legend=bquote(italic("\u03c1") == .(round(rho, 2L))),
	bty="n",
	inset=c(-0.05, 0))

par(mar=c(3, 4, 1, 1))
plot(res[, "total"],
	res[, "max"],
	xlab="",
	ylab="",
	log="xy",
	col=match(realm, names(kingdoms)),
	pch=match(realm, names(kingdoms)) - 1L)
mtext("Total domains in proteome", 1, line=2, cex=par("cex"))
mtext("Maximum homologs per domain", 2, line=2, cex=par("cex"))
rho <- cor(res[, "max"], res[, "total"], method="spearman")
print(rho)
legend("topleft",
	legend=bquote(italic("\u03c1") == .(round(rho, 2L))),
	bty="n",
	inset=c(-0.05, 0))

plot(res[, "max"],
	res[, "singletons"]/res[, "total"],
	xlab="",
	ylab="",
	log="x",
	col=match(realm, names(kingdoms)),
	pch=match(realm, names(kingdoms)) - 1L)
mtext("Maximum homologs per domain", 1, line=2, cex=par("cex"))
mtext("Singleton domains (%)", 2, line=2, cex=par("cex"))
rho <- cor(res[, "singletons"]/res[, "total"], res[, "max"], method="spearman")
print(rho)
legend("bottomleft",
	legend=bquote(italic("\u03c1") == .(round(rho, 2L))),
	bty="n",
	inset=c(-0.05, 0))

################################################################################

tree <- ReadDendrogram(paste0(path, taxa_tree))
tree <- dendrapply(tree,
	function(x) {
		if (is.leaf(x)) {
			attr(x, "label") <- gsub("^([A-Z])[a-z]+ (sp. )*([a-z]+).*?$",
				"\\1. \\3",
				attr(x, "label"))
			x[] <- match(attr(x, "label"), species_nms)
		}
		attr(x, "edgetext") <- NULL
		x
	})

LnLs <- res[, c("LnL1", "LnL2", "LnL3", "LnL_LN", "LnL_DW")]
LnLs <- apply(LnLs, 1L, function(x) x - min(x))

# reorder with taxonomic tree
o <- unlist(tree)
LnLs <- LnLs[, match(species[, "taxid"], colnames(LnLs))[o]]

dev.new(height=7, width=4)

par(mar=c(3, 10, 4, 1), cex=0.8)
plot(sqrt(LnLs),
	rep(seq_len(ncol(LnLs)), each=nrow(LnLs)),
	ylim=c(ncol(LnLs), 0),
	xlab="",
	ylab="",
	xaxt="n",
	yaxt="n",
	col=rep(seq_len(nrow(LnLs)), ncol(LnLs)))
points(sqrt(rowMeans(LnLs)), # average deviation
	rep(0, nrow(LnLs)),
	col=rep(seq_len(nrow(LnLs)), ncol(LnLs)))
ticks1 <- c(0, 10, 100, 1000)
axis(1, sqrt(ticks1), ticks1, tck=-0.04)
ticks2 <- c(1:10, seq(10, 100, 10), seq(100, 1000, 100), seq(1e3, 1e4, 1e3))
ticks2 <- unique(ticks2)
ticks2 <- ticks2[!ticks2 %in% ticks1]
axis(1, sqrt(ticks2), FALSE, line=NA, tck=-0.02)
axis(2, c(0, seq_along(species_nms)), c("", species_nms[o]), font=3, las=2)
axis(2, 0, "Average", las=2, font=2, line=NA, tick=FALSE)
mtext("\u0394ln(Likelihood)", 1, cex=par("cex"), line=2)

methods <- c("LnL1"="Power-law",
	"LnL2"="+ shift",
	"LnL3"="+ shift + cutoff",
	"LnL_LN"="Log-normal",
	"LnL_DW"="Weibull")

legend(-3, -ncol(LnLs)/6,
	methods[rownames(LnLs)],
	pch=1,
	col=seq_len(nrow(LnLs)),
	ncol=2,
	bty="n",
	xpd=NA)

rowMeans(LnLs == 0) # fraction winner

################################################################################

# print results table
write.table(cbind(species[match(rownames(res), species$taxid),
			c("species", "proteome.ID", "taxid", "downloaded", "total")],
		round(res[, c("singletons", "mean")], 1),
		round(res[, c("max", "a", "b")], 2),
		round(res[, c("c")], 0)),
	sep="\t",
	quote=FALSE,
	row.names=FALSE,
	file="~/Downloads/temp.tsv")

################################################################################
# tabulate annotations
print("tabulating annotations")
################################################################################

nms <- sort(unique(unlist(sapply(CATH, names))))
nms <- matrix(0L,
	length(nms),
	length(CATH),
	dimnames=list(nms, names(CATH)))
for (i in seq_along(CATH))
	nms[names(CATH[[i]]), names(CATH)[i]] <- CATH[[i]]

vals <- t(t(nms)/res[, "max"])
rownames(vals) <- paste0(gsub("^(.+?) (.+?)[ ;,].+$",
		"\\1 \\2",
		labs[rownames(vals)]),
	" (",
	rownames(vals),
	")")
colnames(vals) <- gsub("^([A-Z])[a-z]+ (.+)$",
	"\\1. \\2",
	species$species[match(colnames(vals), species$taxid)])
rownames(vals) <- gsub("Ruva", "RuvA", rownames(vals)) # fix capitalization
vals <- vals[!startsWith(rownames(vals), "Unannotated"),]
o <- order(rowMeans(apply(vals, 2L, rank)), decreasing=TRUE)
vals <- vals[head(o, keep),] # top by average rank

tree <- ReadDendrogram(paste0(path, taxa_tree))
tree <- dendrapply(tree,
	function(x) {
		if (is.leaf(x)) {
			attr(x, "label") <- gsub("^([A-Z])[a-z]+ (sp. )*([a-z]+).*?$",
				"\\1. \\3",
				attr(x, "label"))
			x[] <- match(attr(x, "label"), colnames(vals))
		}
		attr(x, "edgetext") <- NULL
		x
	})

# reorder taxonomic tree consistent with domain content tree
d <- dist(t(nms > 0))
attr(d, "Labels") <- gsub("^([A-Z])[a-z]+ (.+)$",
	"\\1. \\2",
	species$species[match(attr(d, "Labels"), species$taxid)])
temp <- Treeline(myDistMatrix=d, method="UPGMA", verbose=FALSE)
.reorder <- function(x) {
	if (!is.leaf(x)) {
		x[] <- x[order(sapply(x, function(x) mean(match(labels(x), labels(temp)))))]
		for (i in seq_along(x))
			x[[i]] <- .reorder(x[[i]])
	}
	x
}
tree <- .reorder(tree)
tree[[6]][] <- rev(tree[[6]])

library(phytools)

phy <- read.tree(paste0(path, taxa_tree))
phy$tip.label <- gsub("^'([A-Z])[a-z]+ (sp. )*([a-z]+).*?'$",
	"\\1. \\3",
	phy$tip.label)
set.seed(123L)
pvals <- Ks <- setNames(rep(NA_real_, nrow(vals)), rownames(vals))
for (i in seq_along(pvals)) {
	temp <- phylosig(phy, vals[i,], test=TRUE, nsim=1e4L)
	pvals[i] <- temp$P
	Ks[i] <- temp$K
}

colors <- colorRampPalette(c("white", "darkblue"))(101)

dev.new(height=6, width=9)
heatmap(vals,
	Rowv=NA,
	Colv=tree,
	scale="none",
	col=colors,
	margins=c(8, 4),
	zlim=c(0, 1),
	cexRow=0.8,
	cexCol=0.8,
	labCol=as.expression(lapply(colnames(vals),
		function(x) bquote(italic(.(x))))))
X <- seq(0, 1, 0.01)*0.22 + 0.72
Y <- c(1.05, 1.07)
rect(X[-length(X)],
	Y[1L],
	X[-1L],
	Y[2L],
	border=NA,
	col=colors,
	xpd=NA)
rect(X[1L], Y[1L], X[length(X)], Y[2L], xpd=NA)
segments(c(X[1L], X[length(X)]), Y[2L],
	c(X[1L], X[length(X)]), Y[2L] + diff(Y)/2,
	xpd=NA)
text(X[1L], Y[2L], "0", pos=3L, xpd=NA, cex=0.8)
text(X[length(X)], Y[2L], "max", pos=3L, xpd=NA, cex=0.8)
text(mean(X), Y[2L], "homologs", pos=3L, xpd=NA, cex=0.8)

text(0.12,
	seq(0.125, 0.925, length.out=length(pvals)),
	sprintf("%1.3f", round(pvals, 3)),
	pos=1,
	xpd=NA,
	cex=0.8,
	family="mono")
text(0.12, 0.94, expression(underline("p-value")), cex=0.8)
