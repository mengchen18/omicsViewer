#' Fitting dose-response models for omics data matrix
#' @description A convenient function to fit dose response models for every row in 
#'   an omics matrix using \code{drm} function in the \code{drc} package. 
#' @param x a numerical matrix where the rows are features and columns are samples.
#' @param fitvar a numerical variable has the same length as \code{ncol(x)} to 
#'   indicate the dose/time/concentration conditions. 
#' @param fitvar.name the name of the \code{fitvar}, a length one character. Will be used as the
#'   label for x-axis when drawing the dose curve. 
#' @param curveid a numeric vector or factor containing the grouping of the columns in x. 
#' @param fct.name the function name, e.g. "LL.4()", "LL.3()", "LL.2()" and "LL.5()", 
#'   which are defined in the \code{drc} package. 
#' @importFrom drc drm LL.2 LL2.2 LL.3 LL.3u LL2.3 LL2.3u LL.4 LL2.4 LL.5 LL2.5
#' @importFrom stats as.formula
#' @return a list of \code{drc} object
#' @examples
#' # simulate a small dose-response matrix: 3 features, 10 doses
#' set.seed(1)
#' dd <- 2^(-(9:0))
#' m <- t(sapply(1:3, function(i) {
#'   y <- 1 / (1 + (dd / 0.005)^(-1))
#'   y + rnorm(length(dd), sd = 0.001)
#' }))
#' fit <- drmMat(m, fitvar = dd, fitvar.name = "Dose", fct.name = "LL.4()")
#' length(fit)
#' @export

drmMat <- function(
    x, fitvar, fitvar.name = c("Dose", "Time", "Concentration")[1], curveid = NA, 
    fct.name = c("LL.4()", "LL.3()", "LL.2()", "LL.5()")[1]
) {
  
  # fct.name <- match.arg(fct.name, choices = c("LL.4()", "LL.3()", "LL.2()", "LL.5()"))
  
  fitvar.name <- make.names( fitvar.name[[1]] )
  
  if (inherits(x, "data.frame")) {
    rn <- rownames(x)
    x <- apply(x, 2, as.numeric)
    rownames(x) <- rn
  }
  
  if (!inherits(x, "matrix"))
    stop("x needs to be a numeric matrix!")
  
  if (length(fitvar) != ncol(x))
    stop("Length of fitvar should be the same as ncol(x)!")
  
  if (length(curveid) == 1 && is.na(curveid))
    curveid <- rep("Observed", ncol(x))
  
  if (length(curveid) != length(fitvar))
    stop("curveid should be the same length as the fitvar!")
  
  df <- data.frame(
    v1 = fitvar,
    curveid = curveid,
    feature = NA
  )
  colnames(df)[1] <- fitvar.name

  form <- as.formula(sprintf("feature ~ %s", fitvar.name))

  # Use switch statement instead of eval(parse()) for security
  fct <- switch(fct.name,
    "LL.4()" = LL.4(),
    "LL.3()" = LL.3(),
    "LL.3u()" = LL.3u(),
    "LL.2()" = LL.2(),
    "LL.5()" = LL.5(),
    "LL2.2()" = LL2.2(),
    "LL2.3()" = LL2.3(),
    "LL2.3u()" = LL2.3u(),
    "LL2.4()" = LL2.4(),
    "LL2.5()" = LL2.5(),
    stop("Invalid fct.name. Must be one of: LL.2(), LL.3(), LL.3u(), LL.4(), LL.5(), LL2.2(), LL2.3(), LL2.3u(), LL2.4(), LL2.5()")
  )
  
  l <- apply(x, 1, function(x1, dat) {
    dat$feature <- x1
    rr <- try( drm(form, curveid = curveid, data = dat, fct = fct), silent = TRUE)
    if (inherits(rr, "drc"))
      rr$fct <- fct.name else
        rr <- NA
    rr
  }, dat = df, simplify = FALSE)
  
  if (!is.null(rownames(x)))
    names(l) <- rownames(x)
  l
}

#' Draw dose-response curves
#' @param mod an \code{drc} object
#' @param ylab ylab in plot function
#' @param lty lty in plot function
#' @param pch pch in plot function
#' @param cex cex in plot function
#' @param logx whether the x-axis should be in log scale
#' @return Invisibly \code{NULL}; called for its side effect of drawing the
#'   fitted dose-response curve.
#' @importFrom graphics lines
#'
plotDC <- function(mod, ylab = "Abundance", lty = 2, pch = 19, cex = 1, logx = FALSE) {
  
  lx <- ""
  if (logx)
    lx <- "x"
  if (!inherits(mod, "drc"))
    stop("mod needs to be an object of drc!")
  
  op <- par(no.readonly = TRUE)
  on.exit(op)

  # Convert character fct name to actual function using switch
  if (is.character(mod$fct)) {
    mod$fct <- switch(mod$fct,
      "LL.4()" = LL.4(),
      "LL.3()" = LL.3(),
      "LL.3u()" = LL.3u(),
      "LL.2()" = LL.2(),
      "LL.5()" = LL.5(),
      "LL2.2()" = LL2.2(),
      "LL2.3()" = LL2.3(),
      "LL2.3u()" = LL2.3u(),
      "LL2.4()" = LL2.4(),
      "LL2.5()" = LL2.5(),
      stop("Invalid fct name: ", mod$fct)
    )
  }
  
  nl <- length(unique( mod$origData[, mod$curveVarNam] ))
  cc <- nColors( nl )
  pl <- try(
    plot( mod, type = c("confidence"), col = cc, legend = FALSE, ylab = ylab, lty = lty, log = lx),
    silent = TRUE
  )
  if (inherits(pl, "try-error"))
    plot( mod, type = "none", col = cc, legend = FALSE, ylab = ylab, lty = lty, log = lx)
  ya <- par()$yaxp
  abline(h = seq(ya[1], ya[2], length.out = ya[3]+1), lty = 3, col = "gray85")
  plot( mod, type = c("obs"), col = cc, pch = pch, add = TRUE, legend = TRUE, cex = cex, log = lx)
}

#' convert e (inflection point) to EC50
#' @param b Hill's slope. The Hill's slope refers to the steepness of the curve. It could either be positive or negative.
#' @param d Hihgest response value. 
#' @param e Inflection point. The inflection point is defined as the point on the curve where the curvature changes direction or signs. 
#'   In models where f = 1 (2-4 parameter models), e is EC50. 
#' @param f Asymmetry factor. When f=1 we have a symmetrical curve around inflection point and so we have a four-parameters logistic equation.
#' @note
#' Only has an effect when using LL.5 and LL2.5 model
#' @return A numeric scalar: the effective EC50 dose.
.e2EC50 <- function(b, d, e, f) {
  e * (2^(1/f) - 1) ^ (1/b)
}

#' model fitted by drc
#' @details 
#' func(x) = c + (d - c) / (1 + (x/e)^b)^f
#' @param x numerical vector of doses/time points/concentrations
#' @param d Hihgest response value. 
#' @param c Lowest response value. 
#' @param e Inflection point. The inflection point is defined as the point on the curve where the curvature changes direction or signs. 
#'   In models where f = 1 (2-4 parameter models), e is EC50. 
#' @param b Hill's slope. The Hill's slope refers to the steepness of the curve. It could either be positive or negative.
#' @param f Asymmetry factor. When f=1 we have a symmetrical curve around inflection point and so we have a four-parameters logistic equation.
#' @return A numeric vector of predicted responses.
.modelFormula <- function(x, b, c = 0, d = 1, e, f = 1) {
  c + (d - c) / (1 + (x/e)^b)^f
}

#' Fixed value of a curve parameter that the model does not estimate
#' @description
#' A \code{drc} model function estimates only some of the five parameters of
#' the log-logistic curve (b, c, d, e, f); the others are fixed in its
#' definition: f = 1 in LL.4, c = 0 in LL.3, d = 1 in LL.3u, or the value
#' given to the \code{fixed} argument of the model function. This function
#' reads the fixed value from the model function stored in the \code{drc}
#' object. The objects returned by \code{\link{drmMat}} carry the name of
#' the default model function instead of the function itself; for them the
#' default (c = 0, d = 1, f = 1) is returned.
#' @param mod a \code{drc} object
#' @param parm the parameter, one of \code{"c"}, \code{"d"} and \code{"f"}
#' @param free the estimated parameters of one curve, a named vector
#' @return A numeric scalar: the fixed value, or \code{NA} when the model
#'   function is not log-logistic or does not reveal the value.
#' @keywords internal
.dcFixedParm <- function(mod, parm, free) {
  f <- mod$fct
  if (is.character(f)) {
    # drmMat replaces the model function by its name
    known <- f %in% c("LL.2()", "LL.3()", "LL.3u()", "LL.4()", "LL.5()",
                      "LL2.2()", "LL2.3()", "LL2.3u()", "LL2.4()", "LL2.5()")
    return(if (known) c(c = 0, d = 1, f = 1)[[parm]] else NA_real_)
  }
  if (!inherits(f, c("llogistic", "llogistic2")))
    return(NA_real_)
  # the LL.X functions keep the complete vector of fixed values (b, c, d, e,
  # f; NA for estimated parameters), the LL2.X functions only close over it.
  # It is only used when its NA's are exactly the estimated parameters
  all5 <- c("b", "c", "d", "e", "f")
  fixed <- f$fixed
  if (!is.numeric(fixed) || length(fixed) != 5L) {
    fixed <- if (is.function(f$fct)) environment(f$fct)$fixed else NULL
  }
  if (is.numeric(fixed) && length(fixed) == 5L && identical(all5[is.na(fixed)], f$names))
    return(switch(parm, c = fixed[2], d = fixed[3], f = fixed[5], NA_real_))
  # without it: the accessors of the model function return the fixed or the
  # fitted limit (f cannot be read then)
  if (parm %in% c("c", "d")) {
    acc <- f[[switch(parm, c = "lowerAs", d = "upperAs")]]
    if (is.function(acc)) {
      v <- tryCatch(acc(unname(free[f$names])), error = function(e) NA_real_, warning = function(w) NA_real_)
      if (length(v) == 1L && is.numeric(v))
        return(as.numeric(v))
    }
  }
  NA_real_
}

#' Box-Cox transformation of the response in drc models
#' @description
#' With the \code{bcVal} argument of \code{drm} the response is
#' Box-Cox transformed before the model is fitted; the transformation applied
#' by drc (logarithm for a lambda close to zero).
#' @param x a numeric vector
#' @param bc the \code{boxcox} element of a \code{drc} object
#' @return A numeric vector, \code{NA} when the transformation parameter is
#'   not available.
#' @keywords internal
.dcBoxCox <- function(x, bc) {
  lam <- if (is.list(bc)) bc$lambda else bc
  if (!is.numeric(lam) || length(lam) != 1L || is.na(lam))
    return(rep(NA_real_, length(x)))
  add <- if (is.list(bc) && !is.null(bc$bcAdd)) bc$bcAdd else 0
  if (abs(lam) > 0.02) ((x + add)^lam - 1) / lam else log(x + add)
}


#' P-value of one fitted dose-response curve against a flat line
#' @description
#' Likelihood-ratio test of a fitted curve against a flat line (no dose
#'   effect) on the samples of that curve. With normal errors and the
#'   maximum-likelihood variance the statistic is \code{n * log(RSS0 / RSS1)}
#'   (\code{RSS1}: residual sum of squares of the curve, \code{RSS0}: of the
#'   flat line at the mean of the observed values), referred to a chi-square
#'   distribution with \code{npar - 1} degrees of freedom. For a model with a
#'   single curve this is the test of \code{drc::noEffect}.
#' @param fit fitted values of the curve, in the units of the response.
#' @param obs observed values, in the units of the response.
#' @param npar number of free parameters of the curve.
#' @return Named numeric vector of length three: \code{Pval}, \code{log.Pval}
#'   (-log10 of the p-value) and \code{Pseudo.rsq} (squared correlation of
#'   fitted and observed values). The p-values are \code{NA} when the test
#'   cannot be carried out (no residual degrees of freedom, constant response
#'   or non-finite values); all three are \code{NA} with fewer than two finite
#'   observations.
#' @note
#' The chi-square reference is asymptotic. Under the null hypothesis some
#'   curve parameters are not identified (the slope and the inflection point
#'   of a flat log-logistic curve), so the calibration is approximate: in
#'   simulations it is slightly liberal with few samples and conservative
#'   with many. For models with a fixed limit (LL.2, LL.3, LL.3u) a flat line
#'   at the observed level may lie outside the model family; the test is then
#'   conservative and a fit that is worse than the flat line gives p = 1.
#' @keywords internal
.dcNoEffectTest <- function(fit, obs, npar) {
  na <- c(Pval = NA_real_, log.Pval = NA_real_, Pseudo.rsq = NA_real_)
  ok <- is.finite(fit) & is.finite(obs)
  fit <- fit[ok]
  obs <- obs[ok]
  n <- length(obs)
  if (n < 2)
    return(na)
  r2 <- suppressWarnings(cor(fit, obs))^2
  rss1 <- sum((obs - fit)^2)
  rss0 <- sum((obs - mean(obs))^2)
  if (n <= npar || !is.finite(rss1) || !is.finite(rss0) || rss0 <= 0)
    return(c(na[1:2], Pseudo.rsq = r2))
  # a perfect fit (rss1 = 0) is capped at the resolution of rss0, so that
  # log.Pval stays finite
  rss1 <- max(rss1, .Machine$double.eps * rss0)
  # log.Pval is taken from the log-scale tail probability: Pval may round to
  # 0 for very large statistics, log.Pval never becomes Inf
  log.p <- pchisq(max(n * log(rss0 / rss1), 0), df = npar - 1, lower.tail = FALSE, log.p = TRUE)
  c(Pval = exp(log.p), log.Pval = -log.p / log(10), Pseudo.rsq = r2)
}

#' Extracting parameters from drc models
#' @param mod a drc object
#' @param prefix for column header, the column will be named as prefix|curveid|curveparameter
#' @note
#' when LL2.X is used, e is estimated as log(e), this function will return e in linear scale instead.
#'   The model is assumed to be a log-logistic curve fitted as unweighted
#'   least squares with normal errors (\code{type = "continuous"}), as by
#'   \code{\link{drmMat}}. Parameters that the model does not estimate (f = 1
#'   in LL.4, c = 0 in LL.3, d = 1 in LL.3u, or the value given to the
#'   \code{fixed} argument of the model function) have the value fixed in the
#'   model function. The p-values are \code{NA} for other drc model types,
#'   for weighted and robust fits and for curves whose fixed parameter
#'   cannot be read from the model function. With the \code{logDose} or
#'   \code{bcVal} argument of \code{drm} the curve is rebuilt on the scale
#'   of the fit.
#'   Beside the curve parameters, three columns are returned for every curve:
#'   \code{pval} and \code{log.pval} are the p-value (-log10) of the
#'   likelihood-ratio test of the curve against a flat line (no dose effect,
#'   see \code{.dcNoEffectTest}); \code{pseudo.rsq} is the squared correlation
#'   of the fitted and the observed values, a descriptive measure of the fit
#'   that is not adjusted for the number of curve parameters.
#' @return A named numeric vector of model parameters; names are constructed
#'   as \code{prefix|curveid|parameter}.
extractParamDC <- function(mod, prefix = "ResponseCurve") {
  
  pm <- mod$parmMat
  rownames(pm) <- unique(mod$parNames[[2]])
  
  # if using LL2 model (e is in the form of log(e) ), transform back
  ee <- pm["e", ]
  if (is.character(mod$fct)) {
    if (grepl("LL2.", mod$fct))
      ee <- exp( pm["e", ] )
  } else {
    if (is.null(mod$fct$scaleFct))
      ee <- exp( pm["e", ])
  }
  pm["e", ] <- ee
  
  mod_parName = mod$parNames[[2]]
  mod_id = mod$parNames[[3]]
  mod_par <- c(t(pm))
  
  uv <- unique(iv <- mod_id)
  # free parameters of one curve (the columns of parmMat are the curves)
  npar <- nrow(pm)

  # parameters the model does not estimate have the value fixed in the model
  # function (c = 0, d = 1, f = 1 for the default functions of drmMat)
  dflt <- c(c = 0, d = 1, f = 1)
  fxd <- lapply(names(dflt), function(p)
    if (p %in% rownames(pm)) NULL else .dcFixedParm(mod, p, setNames(pm[, 1], rownames(pm))))
  names(fxd) <- names(dflt)
  # the curve can only be rebuilt when every fixed value is known
  known <- all(vapply(fxd, function(v) is.null(v) || is.finite(v), logical(1)))
  # the fixed value where it is known, otherwise the former default
  pmv <- function(p) {
    if (is.null(fxd[[p]])) return(pm[p, ])
    rep(if (is.na(fxd[[p]])) dflt[[p]] else fxd[[p]], length(uv))
  }
  pmc <- pmv("c")
  pmd <- pmv("d")
  pmf <- pmv("f")

  dl <- mod$dataList
  wall <- dl$weights
  # robust fits do not minimise the residual sum of squares
  robust <- length(mod$robust) > 0L && !all(mod$robust == "none")
  m2 <- sapply(seq_along(uv), function(k) {
    # the observations of curve k; the single curve of a model fitted without
    # curveid has the id "(Intercept)" and no matching value in dataList$curveid
    idx <- if (length(uv) == 1 && all(uv == "(Intercept)") && length(unique(dl$curveid)) == 1)
      seq_len(nrow(mod$predres)) else
        which(suppressWarnings(dl$curveid == uv[k]))
    # the test applies to a log-logistic curve fitted as unweighted least
    # squares with normal errors. Other models (binomial, Poisson, ...),
    # weighted and robust fits and curves with an unknown fixed parameter
    # keep the former descriptive pseudo.rsq and get NA p-values
    w <- if (is.null(wall)) 1 else wall[idx]
    if (!identical(mod$type, "continuous") || !known || robust || anyNA(w) || any(w != w[1])) {
      d <- mod$predres[idx, , drop = FALSE]
      return(c(Pval = NA_real_, log.Pval = NA_real_,
               Pseudo.rsq = if (nrow(d) >= 2) suppressWarnings(cor(d[, 1], rowSums(d)))^2 else NA_real_))
    }
    # fitted values are rebuilt from the parameters of the curve, as plotDCMat
    # draws them: drc reports mod$predres on a rescaled response for LL.2 and
    # LL.3u when the response is not in the range 1-10. The doses are on a
    # log scale with the logDose argument of drm, the response is Box-Cox
    # transformed with its bcVal argument
    dx <- as.vector(dl$dose)[idx]
    if (!is.null(mod$logDose) && is.numeric(mod$logDose))
      dx <- mod$logDose[1]^dx
    fit <- .modelFormula(dx, b = pm["b", k], c = pmc[k], d = pmd[k], e = pm["e", k], f = pmf[k])
    if (!is.null(mod$boxcox))
      fit <- .dcBoxCox(fit, mod$boxcox)
    # test of the curve against a flat line; replaces the former correlation
    # test between fitted and observed values, which was anti-conservative
    .dcNoEffectTest(fit, as.vector(dl$resp)[idx], npar)
  })
  colnames(m2) <- uv

  m2 <- rbind(m2, range = pmc - pmd)
  
  n <- length(uv)
  mod_parName <- c(mod_parName, rep(c("Pval", "log.Pval", "Pseudo.rsq", "range"), each = n))
  mod_id <- c(mod_id, rep(mod_id[1:n], 4))
  mod_par <- c(mod_par, c(t(m2)))
  
  if (any(mod$parNames[[2]] == "f")) { # calculate EC50
    ec50 <- .e2EC50(pm["b", ], pm["d", ], pm["e", ], pm["f", ])
    mod_parName <- c(mod_parName, rep("ec50", n))
    mod_id <- c(mod_id, mod_id[1:n])
    mod_par <- c(mod_par, ec50)
  }
  dfp <- data.frame(
    parName = mod_parName,
    id = mod_id,
    par = mod_par
  )
  rn <- c(b = "b_hill.slope", c = "c_min.response", d = "d_max.response", e = "e_inflection", 
          f = "f_asym.factor", ec50 = "EC50", Pval = "pval", log.Pval = "log.pval", 
          Pseudo.rsq = "pseudo.rsq", range = "range" )
  dfp$parName <- rn[dfp$parName]
  dfp <- dfp[order(dfp$id), ]
  dfp$par[dfp$parName == "range"] <- dfp$par[dfp$parName == "range"] * sign(dfp$par[dfp$parName == "b_hill.slope"])
  structure(dfp$par, names = paste(prefix, dfp$id, dfp$parName, sep = "|"))
}

#' Extracting parameter from a list of drc object
#' @description
#' Extracting parameter from a list of drc object (e.g. the return value of
#' \code{\link{drmMat}}) and return a numeric matrix: one row per feature,
#' one column per curve parameter (see \code{\link{extractParamDC}}). The
#' matrix can be incorporated into the feature data of the object visualized
#' by omicsViewer. Features whose fit failed have \code{NA} in every column.
#' @param x a list of drc object
#' @param prefix for column header
#' @return a numeric matrix, or \code{NULL} when all fittings failed
extractParamDCList <- function(x, prefix = "ResponseCurve") {
  tx <- lapply(x, function(x) {
    if (!inherits(x, "drc"))
      return(NA)
    extractParamDC(x, prefix = prefix)
  })
  if (all(is.na(tx))) {
    warning("All fittings were failed!")
    return(NULL)
  }
  uu <- unique( c(unlist(sapply(tx, names), recursive = TRUE) ))
  res <- t(sapply(tx, "[", uu))
  colnames(res) <- uu
  res
}

#' Draw dose response curve given parameters in the omicsViewer object
#' @description
#' Draw dose response curve given the feature Data/rowData, phenotype data/colData 
#' and expression matrix. The function is usually used in shinyApp. 
#' @param expr expression matrix
#' @param pd phenotype data or colData
#' @param fd feature data or rowData
#' @param featid feature id to be visualized
#' @param dose.var the column header indicating the dose/time/concentration
#' @param curve.var the column header indicating the curve ids
#' @param only.par logical value. If true, no plot generated,
#'   the function only returns the parameters of models.
#' @param ... other parameters passed to \code{plot} function, except \code{col},
#'   \code{pch}, \code{xlab}, \code{ylab}
#' @return When \code{only.par = TRUE}, a list with elements \code{par}
#'   (parameter data.frame) and \code{featInfo}; otherwise invisibly
#'   \code{NULL}, called for its plotting side effect.
plotDCMat <- function(expr, pd, fd, featid, dose.var, curve.var=NULL, only.par = FALSE, ...) {
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  
  v <- grep("ResponseCurve", colnames(fd), value = TRUE, ignore.case = TRUE)
  vs <- sub("ResponseCurve\\|", "", v)
  se <- str_split_fixed(vs, pattern = "\\|", n = 2)
  rd <- data.frame(
    se, unlist( fd[featid, v] )
  )
  colnames(rd) <- c("group", "param", "value")
  rdl <- split(rd, rd$group)
  
  if (only.par) {
    ll <- list(
      par = data.frame(
        param = rdl[[1]]$param, 
        sapply(rdl, "[[", "value"),
        check.names = FALSE
      ),
      featInfo = fd[featid, ]
    )
    return(ll)
  }
  
  cid <- rep("(Intercept)", nrow(pd))
  if (curve.var %in% colnames(pd)) {
    tmp <- pd[, curve.var]
    if (length(unique(tmp)) > 1)
      cid <- tmp
  }

  dose <- pd[, dose.var]
  dd <- data.frame(
    feat = expr[featid, ],
    dose = dose,
    curve = cid
  )
  fdl <- split(dd, dd$curve)
  cc <- nColors( length(fdl) )
  names(cc) <- unique(unique(rd$group))
  ###
  plot(dd$dose, dd$feat, col = cc[dd$curve], pch = 19, 
       xlab = dose.var, ylab = "Response / abundance", ...)
  ya <- par()$yaxp
  abline( h = seq(ya[1], ya[2], length.out = ya[3]+1), lty = 3, col = "gray")
  
  lc <- seq( min(dose, na.rm = TRUE), max(dose, na.rm = TRUE), length.out = 1000 )
  i <- 1
  leg <- c()
  gid <- c()
  
  for (i in seq_along(fdl)) {
    d1 <- fdl[[i]]
    d2 <- rdl[[i]]
    ss <- structure(d2$value, names = d2$param)
    c = 0
    d = 1
    f = 1
    b <- ss[["b_hill.slope"]]
    if (any(grepl("c_min.response", names(ss))))
      c <- ss[["c_min.response"]]
    if (any(grepl("d_max.response", names(ss))))
      d <- ss[["d_max.response"]]
    e <- ss[["e_inflection"]]
    if (any(grepl("f_asym.factor", names(ss))))
      f <- ss[["f_asym.factor"]]
    lg <- paste(
      d2$group[[1]],
      sprintf("p-value=%s", signif(ss[["pval"]], 2)),
      sprintf("pseudo.rsq=%s", signif(ss[["pseudo.rsq"]], 2)),
      sprintf("range=%s", signif(ss[["range"]], 2)),
      sep = ";"
    )
    leg <- c(leg, lg)
    gid <- c(gid, d2$group[[1]])
    yy <- .modelFormula( lc, b = b, c = c, d = d, e = e, f = f )
    lines(lc, yy, type = "l", lty = 2, col = cc[d1$curve[1]], lwd = 2)
  }
  par(xpd = TRUE)
  legend(
    y = par("usr")[4],
    x = par()$xaxp[1], legend = leg, col = cc[gid], pch = 15,
    yjust = 0,
    bty = "n")
}

