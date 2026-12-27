source("pipeline/example.R")
d <- read.delim("data/example/input.tsv")
x <- calculate(d)
stopifnot(file.size("results/figures/breadth.png") > 5000)
stopifnot(all(x$mean_depth == 30), all(x$percent[x$threshold == 20] == c(100,75)),
          all(x$percent[x$threshold == 40] == c(0,75)))
stopifnot(inherits(try(calculate(rbind(d,d[1,])), silent=TRUE), "try-error"))
message("Counts and duplicate rejection passed")
