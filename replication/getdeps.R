options(repos = c(CRAN = "https://cran.r-project.org"))
ap <- available.packages(contriburl = "https://cran.r-project.org/src/contrib")
db <- as.data.frame(ap, stringsAsFactors = FALSE)
target <- c("PSor")
installed <- rownames(installed.packages())
base_pkgs <- rownames(installed.packages(priority = c("base", "recommended")))

parse_deps <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character())
  parts <- trimws(unlist(strsplit(x, ",")))
  parts <- sub("\\(.*\\)", "", parts)
  parts <- trimws(parts)
  parts[nzchar(parts)]
}

needed <- character()
queue <- target
while (length(queue)) {
  p <- queue[1]; queue <- queue[-1]
  if (p %in% needed) next
  needed <- c(needed, p)
  row <- db[db$Package == p, , drop = FALSE]
  if (nrow(row) == 0) { message("NOT IN DB: ", p); next }
  deps <- unique(c(parse_deps(row$Depends), parse_deps(row$Imports), parse_deps(row$LinkingTo)))
  deps <- setdiff(deps, c("R", needed, installed, base_pkgs))
  queue <- c(queue, deps)
}
missing <- setdiff(needed, installed)
cat("MISSING:\n"); cat(missing, sep = "\n")
writeLines(missing, "/tmp/missing_pkgs.txt")
