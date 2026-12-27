# Public teaching data distributed with R. Do not infer the measurement unit.
args <- commandArgs(trailingOnly=TRUE)
d <- datasets::PlantGrowth
groups <- split(d$weight, d$group)
stopifnot(identical(names(groups), c("ctrl","trt1","trt2")),
          all(lengths(groups) == 10), all(is.finite(d$weight)))
if (identical(args, "--stream")) {
    write.table(d, stdout(), sep="\t", quote=FALSE, row.names=FALSE)
    quit(status=0)
}
source_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- normalizePath(file.path(dirname(source_file), "../.."))
out <- file.path(root, "results/tables")
dir.create(out, showWarnings=FALSE, recursive=TRUE)
pairs <- combn(names(groups), 2, simplify=FALSE)
result <- do.call(rbind, lapply(pairs, function(pair) {
    a <- groups[[pair[1]]]
    b <- groups[[pair[2]]]
    fit <- t.test(b, a, paired=FALSE, var.equal=FALSE, conf.level=.95)
    data.frame(contrast=paste(rev(pair), collapse="-"), difference=mean(b)-mean(a),
               se=fit$stderr, df=fit$parameter, lower=fit$conf.int[1],
               upper=fit$conf.int[2], raw_p=fit$p.value, row.names=NULL)
}))
result$holm_p <- p.adjust(result$raw_p, method="holm")
result[-1] <- lapply(result[-1], function(v) sprintf("%.8f", v))
write.table(result, file.path(out, "plant_welch.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(result, row.names=FALSE)

# Independent exact implementation for the synthetic library example.
x <- read.delim(file.path(root, "datasets/synthetic/library_qc.tsv"))
stopifnot(nrow(x)==12L, sum(x$group=="treated")==6L, sum(x$group=="control")==6L)
scores <- 2 * combn(x$total_reads, 6, sum) - sum(x$total_reads)
observed <- sum(x$total_reads[x$group=="treated"]) - sum(x$total_reads[x$group=="control"])
stopifnot(length(scores)==924, sum(abs(scores)>=abs(observed))==2)
cat("Synthetic contrast", observed/6, "exact P", mean(abs(scores)>=abs(observed)), "\n")
