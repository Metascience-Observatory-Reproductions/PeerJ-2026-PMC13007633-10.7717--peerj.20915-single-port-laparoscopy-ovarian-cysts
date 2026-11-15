# Regenerate the supplementary dataset of PMC13007633 (PeerJ 14, e20915) from R's set.seed(123).
# Base R only; exits non-zero on any mismatch.  Same recipe as replay.py, using R's own generator.
#
# Every column is a slice of the same stream: set.seed(123); runif(9400) / rnorm(4567).  The start of each
# slice (u = index into the runif stream, z = index into the rnorm stream, both 0-based) is given explicitly.

pub <- read.csv("PeerJ-2026-PMC13007633-10.7717--peerj.20915-single-port-laparoscopy-ovarian-cysts.csv",
                check.names = FALSE, encoding = "UTF-8", stringsAsFactors = FALSE)
stopifnot(nrow(pub) == 260)
G <- 130

set.seed(123); Z <- rnorm(4567)          # normal k uses uniforms 2k and 2k+1 of the runif stream
set.seed(123); U <- runif(9400)

# a + b * z, n values from normal `start`, optionally skipping draws below 0
nblock <- function(start, n, a, b, drop_negative = FALSE) {
  v <- a + b * Z[(start + 1):length(Z)]
  if (drop_negative) v <- v[v >= 0]
  v[1:n]
}
# sample(codes, n, TRUE, prob = p) from uniform `start`: skip `start` draws, then call R's own sample()
cblock <- function(start, n, codes, p) {
  set.seed(123); if (start > 0) invisible(runif(start))
  sample(codes, n, replace = TRUE, prob = p)
}
two <- function(s1, s2, a1, b1, a2, b2, neg = FALSE)
  c(nblock(s1, G, a1, b1, neg), nblock(s2, G, a2, b2, neg))

gen <- list(); dec <- list()
set.seed(123); gen[["Age"]] <- sample(18:55, 260, replace = TRUE); dec[["Age"]] <- 0
gen[["Tumor diameter (cm)"]] <- pmin(pmax(nblock(0, 260, 7.5, 1.5), 5), 10); dec[["Tumor diameter (cm)"]] <- 1
gen[["Operation time(min)"]] <- 85 + 30 * U[429:688];      dec[["Operation time(min)"]] <- 1
gen[["PreoperativeAMH"]] <- 2.5 + 2.5 * U[689:948];        dec[["PreoperativeAMH"]] <- 2
gen[["Postoperative 1 monthAMH"]] <- 2.5 + 2.5 * U[949:1208]; dec[["Postoperative 1 monthAMH"]] <- 2
gen[["BMI"]] <- two(260, 390, 28.76, 3.71, 29.46, 3.86); dec[["BMI"]] <- 1
gen[["Intraoperative bleeding(ml)"]] <- two(1177, 1311, 30.3, 14.97, 27.32, 17.01, TRUE); dec[["Intraoperative bleeding(ml)"]] <- 0
gen[["VAS score at 24 h after surgery"]] <- two(1451, 1581, 2.28, 0.96, 3.66, 1.05); dec[["VAS score at 24 h after surgery"]] <- 0
gen[["Time to the first exhaust after surgery(h)"]] <- two(1711, 1841, 15.094, 2.984, 20.715, 3.646); dec[["Time to the first exhaust after surgery(h)"]] <- 0
gen[["Time to the first ambulation after surgery(h)"]] <- two(1971, 2101, 13.839, 2.606, 21.22, 3.51); dec[["Time to the first ambulation after surgery(h)"]] <- 0
gen[["Postoperative hospital stay(day)"]] <- two(2231, 2361, 4.06, 0.67, 5.33, 1.44); dec[["Postoperative hospital stay(day)"]] <- 1
gen[["Total inpatient costs (yuan)"]] <- two(2491, 2621, 16807.6, 3667.26, 19544.23, 4616.71); dec[["Total inpatient costs (yuan)"]] <- 0
gen[["CRP"]] <- two(0, 130, 22, 5, 28, 6); dec[["CRP"]] <- 2
gen[["IL6"]] <- two(260, 390, 26, 5, 31, 6); dec[["IL6"]] <- 2
gen[["Procalcitonin"]] <- two(3458, 3600, 0.06, 0.04, 0.17, 0.22, TRUE); dec[["Procalcitonin"]] <- 2
gen[["Three months after surgeryAMH"]] <- two(4301, 4433, 3.09, 1.4, 3.07, 1.51, TRUE); dec[["Three months after surgeryAMH"]] <- 2
SAT <- "Subjective satisfaction with scars (not satisfied, 2 satisfied, 3 very satisfied, full Intent = Very satisfied rate + Satisfaction rate"
SHO <- "The incidence of postoperative shoulder pain (1 To have, 0 For no)"
gen[["Pathology type"]] <- c(cblock(1574, G, 1:4, c(.27, .24, .27, .22)), cblock(1704, G, 1:4, c(.28, .27, .24, .21)))
gen[[SHO]] <- c(cblock(5502, G, 0:1, c(.22, .78)), cblock(5632, G, 0:1, c(.64, .36)))
gen[[SAT]] <- c(cblock(9134, G, 1:3, c(.07, .30, .63)), cblock(9264, G, 1:3, c(.33, .49, .18)))
gen[["Total satisfaction"]] <- as.numeric(gen[[SAT]] >= 2)

cols <- setdiff(names(pub), c("sheet_row", "Group"))
stopifnot(setequal(cols, names(gen)))
tot <- 0
for (cn in cols) {
  d <- dec[[cn]]; g <- gen[[cn]]
  ok <- if (is.null(d)) pub[[cn]] == g else pub[[cn]] == round(g, d)
  tot <- tot + sum(ok)
  cat(sprintf("%3d / 260  %s\n", sum(ok), cn))
}
n <- 260 * length(cols)
cat(sprintf("\n%d of %d published cells reproduced exactly in R (%d columns x 260 rows).\n", tot, n, length(cols)))
quit(status = if (tot == n) 0 else 1)
