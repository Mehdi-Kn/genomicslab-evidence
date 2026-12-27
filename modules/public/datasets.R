key <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(key %in% c("ChickWeight", "ToothGrowth", "iris", "PlantGrowth", "means"))
if (key == "means") {
    d <- datasets::ToothGrowth
    counts <- table(d$dose, d$supp)
    stopifnot(all(counts == 10))
    means <- with(d, tapply(len, list(dose, supp), mean))
    out <- data.frame(dose = rownames(means), means,
                      difference = round(means[, "OJ"] - means[, "VC"], 2))
} else {
    out <- getExportedValue("datasets", key)
}
write.table(out, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
