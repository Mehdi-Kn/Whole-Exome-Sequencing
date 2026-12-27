# Run from the project root with Rscript --vanilla.
calculate <- function(d) {
    stopifnot(nrow(d) > 0L, !anyNA(d))
    stopifnot(!anyDuplicated(d[c("profile","depth")]), all(d$depth >= 0), all(d$bases > 0))
    do.call(rbind, lapply(split(d, d$profile), function(g) {
        cut <- c(1, 10, 20, 30, 40, 50)
        pct <- sapply(cut, function(k) 100 * sum(g$bases[g$depth >= k]) / sum(g$bases))
        data.frame(profile=g$profile[1], mean_depth=weighted.mean(g$depth,g$bases),
                   threshold=cut, percent=pct)
    }))
}

main <- function() {
    d <- read.delim("data/example/input.tsv", stringsAsFactors = FALSE)
    out <- calculate(d)
    for (folder in c("results/tables", "results/figures"))
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    write.table(out, "results/tables/breadth.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
    png("results/figures/breadth.png", width = 1650, height = 990, res = 165)
    on.exit(dev.off())
    par(mar = c(4, 5, 4, 2), las = 1, fg = "#153c50", col.main = "#153c50")
    cols <- c("#116b69", "#a64b26")

    vals <- rbind(out$percent[out$profile=="Even"],out$percent[out$profile=="Uneven"])
    pos <- barplot(vals, beside=TRUE, names.arg=unique(out$threshold), ylim=c(0,125),
                   col=cols, border=NA, main="Target bases meeting each depth threshold (%)", yaxt="n")
    axis(2,at=seq(0,100,25))
    legend("top",c("Even","Uneven"),fill=cols,horiz=TRUE,bty="n")
    text(pos,vals+4,as.vector(vals),cex=.8)
    mtext("Minimum depth (×)   |   Simulated profiles, 1,000 bases each",1,2.5)
}

if (sys.nframe() == 0L) main()
