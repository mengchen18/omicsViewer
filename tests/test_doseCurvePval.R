# p-value of dose-response curves against a flat line (extractParamDC / extractParamDCList)
#
# Regression guard for the likelihood-ratio test that replaced the correlation test between
# fitted and observed values. The former test treated the fitted curve as a fixed predictor
# and was anti-conservative: under no dose effect 12-20 % of the features had p < 0.05 with
# 4-5-parameter log-logistic models. The p-value must also not depend on the magnitude of the
# response: drc reports mod$predres on a rescaled response for LL.2 and LL.3u when the
# response is not of magnitude 1-10.
#
# Also guarded: the curve is rebuilt with the values fixed in the model function (c, d, f of
# drc objects passed directly, e.g. LL.4(fixed = ...)), and the p-value is NA where the test
# does not apply: weighted and robust fits, curves whose fixed value cannot be read.
#
# Run: Rscript tests/test_doseCurvePval.R   (against the installed package)
library(unittest)
library(drc)
library(omicsViewer)

ns <- asNamespace("omicsViewer")
extractParamDC <- get("extractParamDC", ns)
extractParamDCList <- get("extractParamDCList", ns)
noEffectTest <- get(".dcNoEffectTest", ns)
fixedParm <- get(".dcFixedParm", ns)

dose <- c(0.01, 0.1, 1, 10, 100)
curve <- function(x, top, bottom, e = 1, b = 1.2) bottom + (top - bottom) / (1 + (x / e)^b)
fit <- function(x, ...) suppressWarnings(suppressMessages(omicsViewer:::drmMat(x, ...)))
isFit <- function(x) vapply(x, inherits, logical(1), "drc")
P <- "ResponseCurve|(Intercept)|pval"
LP <- "ResponseCurve|(Intercept)|log.pval"
# log p-value of the reference implementation, on log scale because
# drc::noEffect itself rounds small p-values through 1 - pchisq
logP <- function(p) log(p)
logNoEffect <- function(m) { ne <- drc::noEffect(m); unname(pchisq(ne[1], ne[2], lower.tail = FALSE, log.p = TRUE)) }

# ======================= the test itself ========================
fitv <- c(5.1, 4.9, 4.6, 3.2, 1.9, 1.1, 0.7, 0.5, 0.45, 0.5)
obsv <- fitv + c(0.1, -0.05, 0.2, -0.3, 0.15, -0.1, 0.05, -0.2, 0.1, 0)
r <- noEffectTest(fitv, obsv, 4)
rss1 <- sum((obsv - fitv)^2)
rss0 <- sum((obsv - mean(obsv))^2)
pref <- pchisq(10 * log(rss0 / rss1), 3, lower.tail = FALSE)
ok(ut_cmp_equal(unname(r[1:3]), c(pref, -log10(pref), cor(fitv, obsv)^2), tolerance = 1e-12),
   "noEffectTest: p is n*log(RSS0/RSS1) on npar-1 df, log.p = -log10(p), pseudo.rsq = cor^2")
ok(ut_cmp_equal(unname(noEffectTest(fitv, obsv, 2)[1]), pchisq(10 * log(rss0 / rss1), 1, lower.tail = FALSE), tolerance = 1e-12),
   "noEffectTest: the degrees of freedom follow the number of curve parameters")

ok(all(is.na(noEffectTest(1:3, 1:3 + 0.1, 3)[1:2])) && ut_cmp_equal(unname(noEffectTest(1:3, 1:3 + 0.1, 3)[3]), 1),
   "noEffectTest: no residual degrees of freedom -> p NA, pseudo.rsq kept")
ok(ut_cmp_equal(unname(noEffectTest(c(4, 4, 4, 4), c(5, 2, 2, 3), 2)[1:2]), c(1, 0)),
   "noEffectTest: a fit worse than the flat line -> p = 1")
ok(all(is.na(noEffectTest(c(1, 2, 3, 4), rep(2, 4), 2))),
   "noEffectTest: constant response -> NA")
pr <- noEffectTest(1:5, 1:5, 2)
ok(all(is.finite(pr)) && pr[2] > 10 && pr[1] > 0,
   "noEffectTest: an exactly reproducing fit gives a finite log.pval, not Inf")
ok(all(is.na(noEffectTest(1, 1.1, 2))),
   "noEffectTest: a single observation -> NA")
ok(ut_cmp_equal(unname(noEffectTest(c(1:5, NA), c(1.1:5.1, 7), 2)), unname(noEffectTest(1:5, 1.1:5.1, 2))),
   "noEffectTest: non-finite pairs are dropped")

# =================== single curve: drc::noEffect ====================
set.seed(1)
for (f in c("LL.4()", "LL.5()", "LL.3()", "LL2.4()")) {
  res <- t(replicate(12, {
    y <- rnorm(15, 5, 0.3) + 0.5 / (1 + (rep(dose, 3) / 1)^-1.2) * rbinom(1, 1, 0.6)
    m <- fit(matrix(y, 1), fitvar = rep(dose, 3), fct.name = f)[[1]]
    if (!inherits(m, "drc")) c(NA, NA) else c(extractParamDC(m)[[P]], logNoEffect(m))
  }))
  good <- is.finite(res[, 1])
  ok(sum(good) >= 6, sprintf("%s: enough fits converged (%d of 12)", f, sum(good)))
  ok(ut_cmp_equal(max(abs(logP(res[good, 1]) - res[good, 2])), 0, tolerance = 1e-9),
     sprintf("%s: pval equals drc::noEffect", f))
}

# ============ small response: predres is on a rescaled response ============
set.seed(2)
y <- 0.3 + 0.7 / (1 + (rep(dose, 3) / 1)^1.2) + rnorm(15, 0, .02)   # 1 -> 0.3, median below 1
for (z in list(list("LL.3u()", y), list("LL.2()", y - 0.3))) {
  m <- fit(matrix(z[[2]], 1), fitvar = rep(dose, 3), fct.name = z[[1]])[[1]]
  ok(inherits(m, "drc"), sprintf("%s: fit of a small response converged", z[[1]]))
  if (inherits(m, "drc")) {
    p <- extractParamDC(m)[[P]]
    ok(p < 1e-6, sprintf("%s: a clear effect in a small response is detected (p = %.2g)", z[[1]], p))
    ok(ut_cmp_equal(logP(p), logNoEffect(m), tolerance = 1e-9),
       sprintf("%s: pval equals drc::noEffect although mod$predres is on a rescaled response", z[[1]]))
  }
}

# ===================== column layout unchanged =====================
set.seed(3)
m <- fit(matrix(curve(rep(dose, 3), 5, 4) + rnorm(15, 0, .1), 1), fitvar = rep(dose, 3), fct.name = "LL.4()")[[1]]
suffix <- c("b_hill.slope", "c_min.response", "d_max.response", "e_inflection", "pval", "log.pval", "pseudo.rsq", "range")
ok(ut_cmp_equal(names(extractParamDC(m)), paste("ResponseCurve|(Intercept)", suffix, sep = "|")),
   "extractParamDC: same columns in the same order as before the fix (no columns added)")
ok(ut_cmp_equal(unname(extractParamDC(m)[[LP]]), -log10(extractParamDC(m)[[P]]), tolerance = 1e-12),
   "extractParamDC: log.pval = -log10(pval)")

# ================= null calibration and power =================
set.seed(4)
x <- matrix(rnorm(300 * 15, 5, .2), 300)                                  # no dose effect at all
m <- fit(x, fitvar = rep(dose, 3), fct.name = "LL.4()")
okf <- isFit(m)
r <- suppressWarnings(extractParamDCList(m))
ok(sum(okf) >= 200, sprintf("null: most fits converge (%d of 300)", sum(okf)))
rate <- mean(r[okf, P] < .05)
ok(rate > 0.01 && rate < 0.09,
   sprintf("null: %.1f %% false positives at 0.05 (about 5 %% expected; 13-20 %% with the former test)", 100 * rate))
old <- vapply(m[okf], function(u) suppressWarnings(cor.test(u$predres[, 1], rowSums(u$predres))$p.value), 0)
ok(mean(old < .05) > 0.09,
   sprintf("null: the former correlation test rejects %.0f %% of the same features", 100 * mean(old < .05)))

x <- matrix(rnorm(300 * 15, 0, .2), 300) +
  matrix(5 - 0.6 / (1 + (rep(dose, 3) / 1)^-1.2), 300, 15, byrow = TRUE)  # 5 -> 4.4, noise sd 0.2
m <- fit(x, fitvar = rep(dose, 3), fct.name = "LL.4()")
okf <- isFit(m)
r <- suppressWarnings(extractParamDCList(m))
ok(mean(r[okf, P] < .05) > 0.8,
   sprintf("effect of three noise standard deviations: %.0f %% detected at 0.05", 100 * mean(r[okf, P] < .05)))

# ========================= two curves =========================
# one p-value per curve, each from the samples of that curve only
set.seed(5)
ma <- fit(matrix(curve(rep(dose, 3), 5, .2) + rnorm(15, 0, .1), 1), fitvar = rep(dose, 3), fct.name = "LL.4()")[[1]]
mb <- fit(matrix(5 - curve(rep(dose, 3), 5, .2) + rnorm(15, 0, .1), 1), fitvar = rep(dose, 3), fct.name = "LL.4()")[[1]]
two <- ma                                                           # a two-curve object built from two single fits
two$parmMat <- cbind(ma$parmMat[, 1], mb$parmMat[, 1])
two$parNames[[2]] <- rep(c("b", "c", "d", "e"), each = 2)           # drc lists parameters first, curves second
two$parNames[[3]] <- rep(c("a", "b"), 4)
two$predres <- rbind(ma$predres, mb$predres)
for (v in c("resp", "dose", "origResp", "weights")) two$dataList[[v]] <- c(ma$dataList[[v]], mb$dataList[[v]])
two$dataList$curveid <- rep(c("a", "b"), each = 15)
p2 <- extractParamDC(two)
ok(ut_cmp_equal(c(logP(p2[["ResponseCurve|a|pval"]]), logP(p2[["ResponseCurve|b|pval"]])),
                c(logNoEffect(ma), logNoEffect(mb)), tolerance = 1e-9),
   "two curves: p of each curve equals noEffect of that curve fitted alone")
ok(ut_cmp_equal(names(p2)[grep("\\|pval$", names(p2))], c("ResponseCurve|a|pval", "ResponseCurve|b|pval")),
   "two curves: one pval column per curve")

for (nm in c("character", "factor", "numeric")) {
  x <- rbind(curve(rep(dose, 6), 5, .2), 5 - curve(rep(dose, 6), 5, .2)) + matrix(rnorm(60, 0, .1), 2)
  id <- switch(nm, character = rep(c("a", "b"), each = 15), factor = factor(rep(c("a", "b"), each = 15)), numeric = rep(1:2, each = 15))
  m <- fit(x, fitvar = rep(dose, 6), curveid = id, fct.name = "LL.4()")
  r <- suppressWarnings(extractParamDCList(m))
  pv <- r[, grep("\\|pval$", colnames(r))]
  ok(all(is.finite(pv)) && all(pv < 1e-4),
     sprintf("two curves with %s ids: pval of both curves computed", nm))
}

# ==================== extractParamDCList ====================
x <- rbind(noise = rnorm(15, 5, .2) + .5 / (1 + (rep(dose, 3) / 1)^-1.2),
           constant = rep(5, 15), withNA = replace(rnorm(15, 5, .2), 1, NA))
m <- fit(x, fitvar = rep(dose, 3), fct.name = "LL.4()")
r <- suppressWarnings(extractParamDCList(m))
ok(is.numeric(r) && identical(rownames(r), rownames(x)), "extractParamDCList: numeric matrix, one row per feature")
ok(ut_cmp_equal(colnames(r), names(extractParamDC(m[[1]]))),
   "extractParamDCList: columns are those of extractParamDC")
ok(all(is.na(r[!isFit(m), , drop = FALSE])), "extractParamDCList: features whose fit failed are NA in every column")
ok(is.finite(r["withNA", P]), "extractParamDCList: an NA in the response does not prevent the test")
if (!inherits(m[["constant"]], "drc")) {
  a <- withCallingHandlers(extractParamDCList(m["constant"]), warning = function(w) invokeRestart("muffleWarning"))
  ok(is.null(a), "extractParamDCList: NULL when every fit failed")
}

# ==================== a perfect fit ====================
set.seed(6)
y <- curve(rep(dose, 3), 5, .2)
m <- fit(matrix(y, 1), fitvar = rep(dose, 3), fct.name = "LL.4()")[[1]]
if (inherits(m, "drc")) {
  r <- extractParamDC(m)
  ok(is.finite(r[[LP]]) && r[[LP]] > 50 && r[[P]] > 0,
     sprintf("perfect fit: log.pval finite (%.1f) and pval > 0", r[[LP]]))
} else {
  ok(FALSE, "perfect fit: drm converged")
}

# ========== model without normal errors: only the p-values change ==========
yp <- c(19, 18, 10, 3, 1, 20, 17, 9, 2, 1, 21, 19, 11, 4, 1)
mp <- suppressWarnings(drc::drm(yp ~ dose, data = data.frame(dose = rep(dose, 3)), fct = drc::LL.3(), type = "Poisson"))
r <- extractParamDC(mp)
ok(inherits(mp, "drc") && is.na(r[[P]]) && is.na(r[[LP]]) &&
     isTRUE(all.equal(unname(r[["ResponseCurve|(Intercept)|pseudo.rsq"]]),
                      suppressWarnings(cor(mp$predres[, 1], rowSums(mp$predres)))^2, tolerance = 1e-12)),
   "Poisson model: p-values NA (the test assumes normal errors), every other column as before")

# ===== parameters fixed in the model function (direct drc input) =====
# the model estimates only some of b, c, d, e, f; the curve is rebuilt with the value fixed
# in the model function, not with the default (c = 0, d = 1, f = 1) of the drmMat functions
set.seed(7)
x <- rep(dose, 3)
yLow <- 2 + 3 / (1 + x^1.2) + rnorm(length(x), 0, .05)      # lower limit 2
yUp <- 0.5 + 4.5 / (1 + x^1.2) + rnorm(length(x), 0, .05)    # upper limit 5
y0 <- 5 / (1 + x^1.2) + rnorm(length(x), 0, .05)             # limits 0 and 5
RG <- "ResponseCurve|(Intercept)|range"
RS <- "ResponseCurve|(Intercept)|pseudo.rsq"
m <- suppressWarnings(drc::drm(yLow ~ x, fct = drc::LL.4(fixed = c(NA, 2, NA, NA))))
r <- extractParamDC(m)
ok(inherits(m, "drc") && r[[P]] < 1e-10,
   sprintf("LL.4 with the lower limit fixed at 2: the effect is detected (p = %.2g; 1 with the default c = 0)", r[[P]]))
ok(ut_cmp_equal(fixedParm(m, "c", c(b = 1.2, d = 5, e = 1)), 2),
   "fixedParm: the value is read from the model function")

fixedCases <- list(
  list("LL.4, c fixed at 2", drc::LL.4(fixed = c(NA, 2, NA, NA)), yLow),
  list("LL.3, c fixed at 2", drc::LL.3(fixed = c(NA, 2, NA)), yLow),
  list("LL.5, f fixed at 1.3", drc::LL.5(fixed = c(NA, NA, NA, NA, 1.3)), yLow),
  list("LL.3u, upper = 5", drc::LL.3u(upper = 5), yUp),
  list("LL.2, upper = 5", drc::LL.2(upper = 5), y0),
  list("LL2.4, d fixed at 5", drc::LL2.4(fixed = c(NA, NA, 5, NA)), yUp),
  list("LL2.3u, upper = 5", drc::LL2.3u(upper = 5), yUp),
  list("LL2.2, upper = 5", drc::LL2.2(upper = 5), y0)
)
for (z in fixedCases) {
  m <- suppressWarnings(drc::drm(z[[3]] ~ x, fct = z[[2]]))
  ok(inherits(m, "drc"), sprintf("%s: converged", z[[1]]))
  if (!inherits(m, "drc")) next
  r <- extractParamDC(m)
  ok(ut_cmp_equal(logP(r[[P]]), logNoEffect(m), tolerance = 1e-9),
     sprintf("%s: pval equals drc::noEffect (curve rebuilt with the fixed value)", z[[1]]))
  f <- m$fct
  free <- setNames(as.vector(m$parmMat[, 1]), m$parNames[[2]])
  lim <- f[c("lowerAs", "upperAs")]
  rng <- (lim$lowerAs(unname(free[f$names])) - lim$upperAs(unname(free[f$names]))) * sign(free[["b"]])
  ok(ut_cmp_equal(unname(r[[RG]]), unname(rng), tolerance = 1e-12),
     sprintf("%s: range is that of the fitted curve (%.3f, not from the default limits)", z[[1]], rng))
}

# the default functions fitted with drm directly: the fixed values are read as well.
# The constructors are called indirectly (as with drc::LL2.4()): drc derives the name
# of the model function from the call, so the name is no way to tell LL2.4 from LL2.5
set.seed(8)
y <- 1 / (1 + x^1.2) + rnorm(length(x), 0, .01)              # exactly LL.2 (c = 0, d = 1)
for (f in c("LL.2()", "LL.3()", "LL.3u()", "LL.4()", "LL.5()", "LL2.2()", "LL2.3()", "LL2.3u()", "LL2.4()", "LL2.5()")) {
  m <- suppressWarnings(drc::drm(y ~ x, fct = get(sub("\\(\\)$", "", f), "package:drc")()))
  r <- if (inherits(m, "drc")) extractParamDC(m) else NA
  ok(inherits(m, "drc") && !identical(m$fct$name, sub("\\(\\)$", "", f)) &&
       all(is.finite(r)) && ut_cmp_equal(logP(r[[P]]), logNoEffect(m), tolerance = 1e-9),
     sprintf("%s called indirectly: name is not the plain one, still pval equals drc::noEffect and no column NA", f))
}

# ===== the test does not apply: NA p-values, other columns as before =====
rsqBefore <- function(m) suppressWarnings(cor(m$predres[, 1], rowSums(m$predres)))^2   # as in 2.1.86
naP <- function(r, tag) ok(is.na(r[[P]]) && is.na(r[[LP]]) && is.finite(r[[RG]]) &&
                            ut_cmp_equal(unname(r[[RS]]), rsqBefore(m), tolerance = 1e-12), tag)

m <- suppressWarnings(drc::drm(yLow ~ x, fct = drc::W1.4()))
r <- extractParamDC(m)
ok(is.na(fixedParm(m, "c", c(b = 1, c = 2, d = 5, e = 1))), "fixedParm: NA for a model function that is not log-logistic")
naP(r, "Weibull model: p-values NA (not a log-logistic curve), pseudo.rsq and range as before")

m <- suppressWarnings(drc::drm(yUp ~ x, fct = drc::LL.3u(upper = 5)))
bare <- m
bare$fct[c("fixed", "lowerAs", "upperAs")] <- list(NULL, NULL, NULL)   # as with a drc version that keeps less
bare$fct$fct <- local({                                    # ... and a model function that closes over nothing
  names <- bare$fct$names
  function(dose, parm) dose * parm[, 1]
})
r <- extractParamDC(bare)
ok(is.na(fixedParm(bare, "d", c(b = 1, c = 0.5, e = 1))) && is.na(r[[P]]) && is.na(r[[LP]]) && is.finite(r[[RG]]),
   "upper limit fixed at 5 but not readable: NA, not a p-value for the default d = 1")

m <- suppressWarnings(drc::drm(yLow ~ x, fct = drc::LL2.5(fixed = c(NA, NA, NA, NA, 1.3))))
r <- extractParamDC(m)
ok(inherits(m, "drc") && is.null(m$fct$fixed) && ut_cmp_equal(fixedParm(m, "f", c(b = 1, c = 2, d = 5, e = 1)), 1.3) &&
     ut_cmp_equal(logP(r[[P]]), logNoEffect(m), tolerance = 1e-9),
   "LL2.5 with f fixed at 1.3: the LL2.X functions do not keep 'fixed', the value is still read (not f = 1)")

m <- fit(matrix(y, 1), fitvar = x, fct.name = "LL.3u()")[[1]]
r <- extractParamDC(m)
pm <- m$parmMat
rownames(pm) <- unique(m$parNames[[2]])
ok(ut_cmp_equal(unname(r[RG]), unname((pm["c", 1] - 1) * sign(pm["b", 1])), tolerance = 1e-12),
   "drmMat fit (LL.3u): range from the default d = 1, as before")
ok(is.finite(r[[P]]) && r[[P]] < 1e-6, "drmMat fit (LL.3u): pval computed with the default d = 1")
m$fct <- "W1.4()"   # not one of the functions of drmMat
r <- extractParamDC(m)
ok(is.na(r[[P]]) && is.na(r[[LP]]), "unknown model function name: NA")

# ===== weighted fits =====
# the test compares unweighted residual sums of squares
set.seed(22)
x6 <- rep(c(0, .01, .1, 1, 10, 100), 3)
yw <- 5 / (1 + x6^1.2) + rnorm(length(x6), sd = .2)
w <- rep(c(1, 1, 1, 1, 100, 100), 3)
m <- suppressWarnings(drc::drm(yw ~ x6, fct = drc::LL.4(), weights = w))
r <- extractParamDC(m)
ok(inherits(m, "drc") && any(w != w[1]) && !is.na(rsqBefore(m)), "weighted fit: converged, with varying weights")
naP(r, "weighted fit: p-values NA (was 3.9e-18 from unweighted sums of squares), other columns as before")

mc <- suppressWarnings(drc::drm(yw ~ x6, fct = drc::LL.4(), weights = rep(3, length(x6))))
mu <- suppressWarnings(drc::drm(yw ~ x6, fct = drc::LL.4()))
ok(ut_cmp_equal(logP(extractParamDC(mc)[[P]]), logP(extractParamDC(mu)[[P]]), tolerance = 1e-3),
   "constant weights do not change the fit: pval as unweighted")

id <- rep(c("a", "b"), each = length(x6))
m <- suppressWarnings(drc::drm(c(yw, yw) ~ rep(x6, 2), curveid = id, fct = drc::LL.4(), weights = c(rep(3, length(x6)), w)))
r <- extractParamDC(m)
ok(inherits(m, "drc") && is.finite(r[["ResponseCurve|a|pval"]]) && r[["ResponseCurve|a|pval"]] < 1e-6 &&
     is.na(r[["ResponseCurve|b|pval"]]) && is.na(r[["ResponseCurve|b|log.pval"]]) && is.finite(r[["ResponseCurve|b|pseudo.rsq"]]),
   "two curves: the weights are checked per curve (a constant, b varying)")

# ===== robust fits =====
# the curve does not minimise the residual sum of squares
m <- suppressWarnings(drc::drm(yw ~ x6, fct = drc::LL.4(), robust = "median"))
r <- extractParamDC(m)
naP(r, "robust fit: p-values NA, other columns as before")

# ===== logDose and bcVal arguments of drm =====
# the doses are stored on a log scale / the response is Box-Cox transformed: the
# curve must be rebuilt on the scale of the fit (it gave p = 1 for clear effects)
set.seed(9)
x <- rep(dose, 3)
y <- curve(x, 5, 2) + rnorm(15, 0, .05)
mp <- suppressWarnings(drc::drm(y ~ x, fct = drc::LL.4()))
m <- suppressWarnings(drc::drm(y ~ log10(x), fct = drc::LL.4(), logDose = 10))
r <- extractParamDC(m)
ok(inherits(m, "drc") && r[[P]] < 1e-10 && ut_cmp_equal(logP(r[[P]]), logNoEffect(mp), tolerance = 1e-9),
   sprintf("logDose = 10: pval is that of the same model fitted on the dose scale (%.2g)", r[[P]]))

bcFct <- function(v, lam, add) if (abs(lam) > 0.02) ((v + add)^lam - 1) / lam else log(v + add)
for (z in list(c(lambda = 0.5, bcAdd = 0), c(lambda = 0, bcAdd = 0), c(lambda = -0.5, bcAdd = 1))) {
  m <- suppressWarnings(drc::drm(y ~ x, fct = drc::LL.4(), bcVal = z[["lambda"]], bcAdd = z[["bcAdd"]]))
  ok(inherits(m, "drc") && ut_cmp_equal(unname(boxcox <- get(".dcBoxCox", ns)(c(1, 2, 5), m$boxcox)),
                                         unname(bcFct(c(1, 2, 5), z[["lambda"]], z[["bcAdd"]])), tolerance = 1e-12),
     sprintf("Box-Cox lambda = %g, bcAdd = %g: the transformation of drc", z[["lambda"]], z[["bcAdd"]]))
  if (!inherits(m, "drc")) next
  r <- extractParamDC(m)
  ok(r[[P]] < 1e-10 && ut_cmp_equal(logP(r[[P]]), logNoEffect(m), tolerance = 1e-9),
     sprintf("Box-Cox lambda = %g, bcAdd = %g: pval equals drc::noEffect (%.2g)", z[["lambda"]], z[["bcAdd"]], r[[P]]))
}
