#' Create a nx3 matrix that can be use for triselector given a meta and expression table
#' @description only used inside reactive
#' @param meta a meta data, usually either phenotype data or feature data
#' @param expr expression matrix, optional.
#' @param combine how the meta and expression to be combined. Should be either 
#'  "pheno" or "feature' or "none".
#' @return a nx3 matrix
#' @importFrom shiny req
#' @importFrom stringr str_split_fixed
#' @return a \code{data.frame} with 3 columns

trisetter <- function(meta, expr=NULL, combine) {
  req(meta)
  nm <- colnames(meta)
  cgs <- attr(meta, "GS")
  if (!is.null(cgs))
    cgs <- paste("GS", "All", unique(cgs$gsId), sep = "|")
  if (!is.null(expr)) {
    combine <- combine[1]
    combine <- match.arg(combine, choices = c("pheno", "feature", "none"))
    if (combine == "feature") {
      if (nrow(expr) != nrow(meta))
        stop("nrow(meta) needs to equal nrow(expr) when combined by 'feature'!")
      rt <- paste0('Sample|Auto|', colnames(expr))
    } else if (combine == "pheno") {
      if (ncol(expr) != nrow(meta))
        stop("nrow(meta) needs to equal ncol(expr) when combined by 'pheno'!")
      rt <- paste0('Feature|Auto|', rownames(expr))
    } else {
      rt <- NULL
    }
    nm <- c(nm, cgs, rt)
  }
  v <- str_split_fixed(nm, "\\|", n = 3)
  attr(v, "seed") <- Sys.time()
  v
}

#' variable selector 
#' @param x variable return by triselector, a list of length three named as "analysis",
#'  "subset" and "variable'
#' @param expr the expression matrix
#' @param meta a meta matrix
#' @param alternative alternative value to be returned when nothing to select
#' @return the selected values in input argument \code{x}

varSelector <- function(x, expr, meta, alternative = NULL) {
  if (is.null(x))
    return(NULL)
    
  if (x$variable %in% c("--select--", "")) {
    if (is.null(alternative))
      return(NULL)
    if (alternative %in% c("", "--select--"))
      return(NULL)
    return(alternative)
  }
  lab <- paste(x, collapse = "|")
  
  if (x$analysis == "GS") {
    gs <- attr(meta, "GS")
    if (is.null(gs))
      return(NULL)
    id1 <- gs[which(gs$gsId == x$variable), ]
    if (nrow(id1) == 0)
      return(NULL)
    vec <- rep(0, nrow(meta))
    vec[fmatch(id1$featureId, rownames(meta))] <- id1$weight
    return(vec)
  }

  selectIfCan <- function(x, i, dim) {
    if (dim == 1) {
      if (!all(i %in% rownames(x)))
        return(NULL)
      r <- x[i, ]
    } else if (dim == 2) {
      if (!all(i %in% colnames(x))) 
        return(NULL)
      r <- x[, i]
    } else
      stop("dim should be either 1 or 2!")
    r
  }

  if (x$analysis == "Feature" && x$subset == "Auto") {
    x <- selectIfCan(expr, x$variable, dim = 1)
  } else if (x$analysis == "Sample" && x$subset == "Auto") {
    x <- selectIfCan(expr, x$variable, dim = 2)
  } else {
    x <- selectIfCan(meta, lab, dim = 2)
  }
  if (!is.null(x)) attr(x, "label") <- lab
  x
}

#' @description convert text to number
#' @param x a number or a string can be calculated
#'
text2num <- function(x) {
  if (is.null(x))
    return(NULL)

  # First try direct numeric conversion
  x0 <- suppressWarnings(as.numeric(x))
  if (!is.na(x0) && is.numeric(x0)) {
    return(x0)
  }

  # For expressions like "-log10(0.01)", use a safe whitelist approach
  # Only allow specific mathematical patterns
  if (!grepl("^-?[0-9.+*/() elogE-]+$", x)) {
    warning("text2num: invalid input format - only numeric values and basic math expressions allowed!")
    return(NULL)
  }

  # Try to evaluate as numeric expression in a restricted environment
  x0 <- tryCatch(
    {
      # Create a restricted environment with only basic math functions
      safe_env <- new.env(parent = baseenv())
      safe_env$log <- log
      safe_env$log10 <- log10
      safe_env$log2 <- log2
      safe_env$exp <- exp
      safe_env$sqrt <- sqrt
      safe_env$abs <- abs
      result <- eval(parse(text = x), envir = safe_env)
      if (!is.numeric(result)) {
        stop("Result is not numeric")
      }
      result
    },
    error = function(e) {
      warning("text2num: cannot convert x to num: ", e$message)
      return(NULL)
    }
  )

  x0
}

###
line_rect <- function(l, coord) {
  
  x <- l$x
  y <- l$y

  if (is.null(x) && is.null(y))
    return(NULL)

  if (!is.numeric(x) && !is.numeric(y))
    return(NULL)
  
  if (!is.numeric(x) && is.numeric(y) && !l$corner %in% c("top", "bottom"))
    return(NULL)
  
  if (is.numeric(x) && !is.numeric(y) && !l$corner %in% c("left", "right"))
    return(NULL)

  if (!is.numeric(coord$x) && is.numeric(coord$y) && !l$corner %in% c("top", "bottom"))
    return(NULL)
  
  if (is.numeric(coord$x) && !is.numeric(coord$y) && !l$corner %in% c("left", "right"))
    return(NULL)
  
  if (l$corner == "None")
    return(NULL)

  # Use FINITE values only: effect sizes such as log2FoldChange can hold
  # +/- Inf (zero group mean); Inf bounds make the rectangle edges +/-Inf,
  # which jsonlite serializes as the strings "Inf"/"-Inf"; plotly.js then
  # cannot place the shape (volcano corners mangled / cut off).
  fx <- if (is.numeric(coord$x)) coord$x[is.finite(coord$x)] else coord$x
  fy <- if (is.numeric(coord$y)) coord$y[is.finite(coord$y)] else coord$y
  if ((!is.numeric(fx) && !length(fx)) || (!is.numeric(fy) && !length(fy)))
    return(NULL)
  minx <- min(fx, na.rm = TRUE)
  maxx <- max(fx, na.rm = TRUE)
  miny <- min(fy, na.rm = TRUE)
  maxy <- max(max(fy, na.rm = TRUE), y[is.finite(y)])
  x.exp <- (maxx-minx)*0.05
  y.exp <- (maxy-miny)*0.05
  if (x.exp == 0 || y.exp == 0)
    return(NULL)
  rect <- NULL
  if (l$corner == "volcano") {
    ax <- abs(l$x)
    y0 <- max(l$y, miny - y.exp)
    y1 <- maxy + y.exp
    l_x0 <- minx - x.exp
    l_x1 <- min(-ax, maxx + x.exp)
    r_x0 <- max(ax, minx - x.exp)
    r_x1 <- maxx + x.exp    
    rect <- list(
      c(x0 = l_x0, x1 = l_x1, y0 = y0, y1 = y1),
      c(x0 = r_x0, x1 = r_x1, y0 = y0, y1 = y1)
      )
  } else {
    if (grepl("top", l$corner)) {
      y0 <- max(l$y, miny - y.exp)
      y1 <- maxy + y.exp
    } else if (grepl("bottom", l$corner)) {
      y0 <- miny - y.exp
      y1 <- min(l$y, maxy + y.exp)
    } else {
      y0 <- miny - y.exp
      y1 <- maxy + y.exp
    }
    
    if (grepl("left", l$corner)) {
      x0 <- minx - x.exp
      x1 <- min(l$x, maxx + x.exp)
    } else if (grepl("right", l$corner)) {
      x0 <- max(l$x, minx - x.exp)
      x1 <- maxx + x.exp
    } else {
      x0 <- minx - x.exp
      x1 <- maxx + x.exp
    }
    if ((x0 > x1) || (y0 > y1))
      x <- y <- x0 <- x1 <- y0 <- y1 <- NULL
    rect <- list(c(x0 = x0, x1 = x1, y0 = y0, y1 = y1))
  }  
  
  list( x = x, y = y, rect = rect )
}

