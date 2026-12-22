#' Initialize a self-organizing map
#'
#' @param data A numeric matrix or data frame of observations.
#' @param xdim,ydim The horizontal and vertical map dimensions.
#' @param init Initialization method: `"sample"`, `"random"`, or `"linear"`.
#' @return `som.init()` returns a matrix of initial code vectors.
#' @seealso [som()], [normalize()], [filtering()]
#' @export
som.init <- function(data, xdim, ydim, init="linear") {
  ## make sure xdim * ydim > 1
  if (xdim == 1 && ydim == 1) stop("Need at least two map cells.")
  INIT <- c("sample", "random", "linear")
  init.type <- pmatch(init, INIT)
  if (is.na(init.type))
    stop("Init only supports `sample', `random', and `linear'")

  SampleInit <- function(xdim, ydim) {
    ind <- sample(1:dim(data)[1], size=xdim*ydim)
    data[ind,]
  }

  RandomInit <- function(xdim, ydim) {
    ##uniformly random in (min, max) for each dimension
    ans <- matrix(NA, xdim * ydim, dim(data)[2])
    mi <- apply(data, 2, min)
    ma <- apply(data, 2, max)
    for (i in 1:(xdim*ydim)) {
      ans[i,] <- mi + (ma - mi) * runif(ncol(ans))
    }
    ans
    ##matrix(rnorm(xdim * ydim * dim(data)[2]), xdim*ydim)
  }

  LinearInit <- function(xdim, ydim) {
    ## get the first two principle components
    pcm <- prcomp(data)
    pc <- pcm$rotation[,1:2]
    sd <- pcm$sdev[1:2]
    mn <- apply(data, 2, mean)
    ans <- matrix(NA, xdim * ydim, dim(data)[2])
    ## give the 1st pc to the bigger dimension
    if (xdim >= ydim) {
      xtick <- sd[1] * pc[,1]
      ytick <- sd[2] * pc[,2]
    }else {
      xtick <- sd[2] * pc[,2]
      ytick <- sd[1] * pc[,1]
    }
    if (xdim == 1) xis <- rep(0, xdim)
    else xis <- seq(-2, 2, length=xdim)
    if (ydim == 1) yis <- rep(0, ydim)
    else yis <- seq(-2, 2, length=ydim)
    for (i in 1:(xdim*ydim)) {
      ##xf <- 4 * (i - 1) %% xdim / (xdim - 1) - 2
      ##yf <- 4 * (i - 1) %/% xdim / (ydim - 1) - 2
      xi <- (i - 1) %% xdim + 1
      yi <- (i - 1) %/% xdim + 1
      ans[i, ] <- mn + xis[xi] * xtick + yis[yi] * ytick
    }
    ans
  }
  
  if (init.type == 1) code <- SampleInit(xdim, ydim)
  if (init.type == 2) code <- RandomInit(xdim, ydim)
  if (init.type == 3) code <- LinearInit(xdim, ydim)
  code
}

#' Train a self-organizing map
#'
#' Fit a self-organizing map to a data matrix using two training phases.
#'
#' @param data A numeric matrix or data frame of observations.
#' @param xdim,ydim The horizontal and vertical map dimensions.
#' @param init Initialization method: `"sample"`, `"random"`, or `"linear"`.
#' @param alpha Initial learning rates for the two training phases. A single
#'   value is expanded to two values.
#' @param alphaType Learning-rate schedule, `"linear"` or `"inverse"`.
#' @param neigh Neighborhood function, `"bubble"` or `"gaussian"`.
#' @param topol Map topology, `"rect"` or `"hexa"`.
#' @param radius Initial neighborhood radii for the two training phases.
#' @param rlen Number of training steps in each phase.
#' @param err.radius Neighborhood radius used to calculate the distortion
#'   measure.
#' @param inv.alp.c Constant used by the inverse learning-rate schedule.
#' @param code Initial code matrix for [som.train()].
#' @param obj A fitted `som` object.
#' @param newdat New observations to project onto the fitted map.
#' @return `som()` and `som.train()` return a `som` object containing the
#'   input data, code vectors, projections, training parameters, and distortion
#'   measure. `som.update()` returns an updated `som` object, while
#'   `som.project()` returns projected map coordinates and quantization errors.
#' @examples
#' x <- matrix(rnorm(60), nrow = 20)
#' fit <- som(x, 2, 2, rlen = c(10, 10))
#' summary(fit)
#' @seealso [som.init()], [som.update()], [som.project()], [plot.som()]
#' @export
som <- function(data, xdim, ydim,
                init = "linear",
                alpha = NULL, alphaType = "inverse",
                neigh = "gaussian", topol = "rect",
                radius = NULL, rlen = NULL, err.radius=1, inv.alp.c=NULL) {
  code <-  som.init(data, xdim, ydim, init)

  ALPHA <- c("linear", "inverse")
  alpha.type <- pmatch(alphaType, ALPHA)
  if (is.na(alpha.type)) stop("AlphaType only supports `linear' and `inverse'.")

  NEIGH <- c("bubble", "gaussian")
  neigh.type <- pmatch(neigh, NEIGH)
  if (is.na(neigh.type)) stop("Neigh only supports `bubble' and `gaussian'")

  TOPOL <- c("rect", "hexa")
  topol.type <- pmatch(topol, TOPOL)
  if (is.na(topol.type)) stop("Topol only supports `rect'.")

  if (is.null(alpha)) alpha <- c(0.05, 0.02)
  else if (length(alpha) == 1) alpha <- c(alpha, alpha/2)
  
  if (is.null(radius)) radius <- c(min(xdim, ydim), min(3, min(xdim, ydim)))
  else if (length(radius) == 1) radius <- c(radius, max(2, radius))

  if (is.null(rlen)) rlen <- c(dim(data)[1] * 2, dim(data)[1] * 10)
  else if (length(rlen) == 1) rlen <- c(rlen, rlen*10)

  if (is.null(inv.alp.c)) inv.alp.c <- rlen/100;

  ## for first round training 
  paramv1 <- list(alpha=alpha.type, neigh=neigh.type, topol=topol.type,
                   alpha0=alpha[1], radius0=radius[1], rlen=rlen[1],
                   err.radius=err.radius, xdim=xdim, ydim=ydim,
                   inv.alp.c=inv.alp.c[1])

  ## for second round training
  paramv2 <- list(alpha=alpha.type, neigh=neigh.type, topol=topol.type,
                   alpha0=alpha[2], radius0=radius[2], rlen=rlen[2],
                   err.radius=err.radius, xdim=xdim, ydim=ydim,
                   inv.alp.c=inv.alp.c[2])

  ## sparamv <- list(alpha=alpha.type, neigh=neigh.type, topol=topol.type)
  foo <- .Call("som_bat", as.matrix(data), code, paramv1, paramv2, PACKAGE="som")

  if (!is.null(names(data))) names(foo$code) <- names(data)
  foo$visual <- as.data.frame(foo$visual)
  names(foo$visual) <-  c("x", "y", "qerror")
  foo$qerror <- foo$qerror
  
  ##foo$data <- deparse(substitute(data))

  foo <- list(data=data, code=foo$code, visual=foo$visual,
              qerror=foo$qerror, init=init,
              alpha=ALPHA[alpha.type],
              neigh=NEIGH[neigh.type],
              topol=TOPOL[topol.type],
              alpha0=alpha, radius0=radius, rlen=rlen,
              xdim=xdim, ydim=ydim,
              err.radius=err.radius,
              inv.alp.c=inv.alp.c)
  foo$code.sum <- somsum(foo)
  ## foo$som.par <- som.par
  class(foo) <- "som"
  foo
}

#' @rdname som
#' @export
som.train <- function(data, code, xdim, ydim,
                      ##init = "linear",
                      alpha = NULL, alphaType = "inverse",
                      neigh = "gaussian", topol = "rect",
                      radius = NULL, rlen = NULL, err.radius=1,
                      inv.alp.c=NULL) {
  ALPHA <- c("linear", "inverse")
  alpha.type <- pmatch(alphaType, ALPHA)
  if (is.na(alpha.type)) stop("AlphaType only supports `linear' and `inverse'.")

  NEIGH <- c("bubble", "gaussian")
  neigh.type <- pmatch(neigh, NEIGH)
  if (is.na(neigh.type)) stop("Neigh only supports `bubble' and `gaussian'")

  TOPOL <- c("rect", "hexa")
  topol.type <- pmatch(topol, TOPOL)
  if (is.na(topol.type)) stop("Topol only supports `rect'.")

  if (is.null(alpha)) alpha <- 0.05
  
  if (is.null(radius)) radius <- min(xdim, ydim)
  
  if (is.null(rlen)) rlen <- dim(data)[1] * 2

  if (is.null(inv.alp.c)) inv.alp.c <- rlen/100;

  paramv <- list(alpha=alpha.type, neigh=neigh.type, topol=topol.type,
                 alpha0=alpha[1], radius0=radius[1], rlen=rlen[1],
                 err.radius=err.radius, xdim=xdim, ydim=ydim,
                 inv.alp.c=inv.alp.c[1])
  foo <- .Call("som", as.matrix(data), code, paramv, PACKAGE="som")
  if (!is.null(names(data))) names(foo$code) <- names(data)
  foo$visual <- as.data.frame(foo$visual)
  names(foo$visual) <-  c("x", "y", "qerror")
  ##foo$data <- deparse(substitute(data))
  foo <- list(data=data, code=foo$code, visual=foo$visual,
              qerror=foo$qerror, init=NULL,
              alpha=ALPHA[alpha.type],
              neigh=NEIGH[neigh.type],
              topol=TOPOL[topol.type],
              alpha0=paramv$alpha0, radius0=paramv$radius0, rlen=paramv$rlen,
              xdim=paramv$xdim, ydim=paramv$ydim,
              err.radius=paramv$err.radius,
              inv.alp.c=paramv$inv.alp.c)
  foo$code.sum <- somsum(foo)
  ## foo$som.par <- som.par
  class(foo) <- "som"
  foo
}

#' @rdname som-internal
#' @keywords internal
som.par <- function(obj) {
  ALPHA <- c("linear", "inverse")
  NEIGH <- c("bubble", "gaussian")
  TOPOL <- c("rect", "hexa")
  alpha.type <- pmatch(obj$alpha, ALPHA)
  neigh.type <- pmatch(obj$neigh, NEIGH)
  topol.type <- pmatch(obj$topol, TOPOL)
  
  paramv <- list(alpha=alpha.type, neigh=neigh.type, topol=topol.type,
                 alpha0=obj$alpha0, radius0=obj$radius0, rlen=obj$rlen,
                 err.radius=obj$err.radius, xdim=obj$xdim, ydim=obj$ydim,
                 inv.alp.c=obj$inv.alp.c[1])
  paramv
}

#' @rdname som
#' @export
som.update <- function(obj, alpha = NULL, radius = NULL,
                          rlen = NULL, err.radius = 1, inv.alp.c = NULL) {
  paramv <- som.par(obj)
  if (is.null(alpha)) paramv$alpha0 <- paramv$alpha0 / 2
  if (is.null(radius)) paramv$radius0 <- min(3, min(obj$xdim, obj$ydim))
  if (is.null(rlen)) paramv$rlen <- 5 * paramv$rlen
  if (is.null(inv.alp.c)) paramv$inv.alp.c <- paramv$rlen / 100
  paramv$err.radius <- err.radius
  
  foo <- .Call("som", as.matrix(obj$data), obj$code, paramv, PACKAGE="som")
  if (!is.null(names(data))) names(foo$code) <- names(data)
  foo$visual <- as.data.frame(foo$visual)
  names(foo$visual) <-  c("x", "y", "qerror")
  foo$qerror <- foo$qerror
  ##foo$data <- deparse(substitute(data))

  foo <- list(data=obj$data, code=foo$code, visual=foo$visual,
              qerror=foo$qerror, init=obj$init,
              alpha=obj$alpha, neigh=obj$neigh, topol=obj$topol,
              alpha0=paramv$alpha0, radius0=paramv$radius0, rlen=paramv$rlen,
              xdim=paramv$xdim, ydim=paramv$ydim,
              err.radius=paramv$err.radius,
              inv.alp.c=paramv$inv.alp.c)
  foo$code.sum <- somsum(foo)
  ## foo$som.par <- som.par
  class(foo) <- "som"
  foo
}
  
#' @rdname som
#' @export
som.project <- function(obj, newdat) {
  obj$data <- newdat
  foo <- som.update(obj, rlen = 0)
  foo$visual
}

#' Calculate the quantization error
#'
#' Calculate the average distortion measure for a fitted map.
#'
#' @param obj A fitted `som` object.
#' @param err.radius Neighborhood radius used in the distortion measure.
#' @return A numeric scalar giving the average weighted distance.
#' @seealso [som()]
#' @examples
#' fit <- som(matrix(rnorm(1000), 100), 2, 4)
#' qerror(fit, 3)
#' @export
qerror <- function(obj, err.radius = 1) {
  if (err.radius == 1) obj$qerror
  else {
    ## som.update(obj, rlen=0, err.radius=err.radius)$qerror
    paramv <- som.par(obj)
    paramv$err.radius <- err.radius
    .Call("som", as.matrix(obj$data), obj$code, paramv, PACKAGE="som")$qerror
  }
}

#' Summarize a self-organizing map
#'
#' Print the training configuration and diagnostics of a `som` object.
#'
#' @param object,x A fitted `som` object.
#' @param ... Unused; included for compatibility with the generic.
#' @return `summary.som()` prints the configuration and diagnostics.
#'   `print.som()` also prints the code book and returns it invisibly.
#' @seealso [som()]
#' @export
summary.som <- function(object, ...) {
  cat("Initialization: ", object$init, "\n")
  cat("Topology: ", object$topol, "\n")
  cat("Neighborhood type: ", object$neigh, "\n")
  cat("Learning rate type: ", object$alpha, "\n")
  cat("Initial learning rate parameter: ", object$alpha0, "\n")
  cat("Initial radius of training area: ", object$radius0, "\n")
  cat("Average quantization error: ", mean(object$visual$qerror), "\n")
  cat("Average distortion measure: ", object$qerror,
        "with error radius: ", object$err.radius, "\n")
}

#' @rdname summary.som
#' @export
print.som <- function(x, ...) {
  summary(x)
  cat("The code book is:\n")
  print(cbind(x$code.sum, x$code))
}

#' Internal helper functions
#'
#' These functions support training and summary methods.
#' They are not intended for direct use.
#'
#' @name som-internal
#' @keywords internal
NULL

#' @rdname som-internal
somsum <- function(obj) { 
  xdim <- obj$xdim 
  ydim <- obj$ydim 
  m <- nrow(obj$code) 
  x <- (1:m - 1) %% xdim 
  y <- (1:m - 1) %/% xdim 
  f <- function(ii) { 
    x <- (ii - 1) %% xdim 
    y <- (ii - 1) %/% xdim 
    ind <- obj$visual$x == x & obj$visual$y == y 
    n <- length(ind[ind]) 
    n 
  } 
  nobs <- sapply(1:m, f) 
  data.frame(x, y, nobs) 
} 

#' Filter gene-expression data
#'
#' Apply floor and ceiling values, then retain rows meeting the maximum/minimum
#' ratio and range thresholds.
#'
#' @param x A data frame or matrix of input data.
#' @param lt Floor value applied to smaller observations.
#' @param ut Ceiling value applied to larger observations.
#' @param mmr Minimum maximum/minimum ratio for a row to be retained.
#' @param mmd Minimum max-minus-min difference for a row to be retained.
#' @return A matrix containing the filtered rows.
#' @seealso [normalize()]
#' @export
filtering <- function(x, lt=20, ut=16000, mmr=3, mmd=200) {
  if (!is.matrix(x)) x <- as.matrix(x)
  ## floor and ceiling
  n <- nrow(x)
  x[x < lt] <- lt
  x[x > ut] <- ut
  tmp1 <- apply(x, 1, max)
  tmp2 <- apply(x, 1, min)
  wch <- (1:n)[ (tmp1/tmp2 > mmr) & (tmp1 - tmp2 > mmd)]
  x[wch,]
}

#' Normalize data
#'
#' Center and scale data so each row (or column) has mean zero and unit
#' variance.
#'
#' @param x A vector, matrix, or data frame of numeric values.
#' @param byrow Whether to normalize rows; if `FALSE`, normalize columns.
#' @return A normalized vector, matrix, or data frame.
#' @seealso [filtering()]
#' @export
normalize <- function(x, byrow=TRUE) {
  if (is.vector(x))
    scale(x)
  else if (is.matrix(x) || is.data.frame(x)) {
    x <- as.matrix(x)
    normalized <- if (byrow) t(apply(x, 1, scale)) else apply(x, 2, scale)
    dimnames(normalized) <- dimnames(x)
    normalized
  } else {
    stop("The object to be normalized must be vector, matrix, or dataframe.\n")
  }
}

som.plot.geometry <- function(xdim, ydim, topol) {
  if (!topol %in% c("rect", "hexa"))
    stop("The map topology must be 'rect' or 'hexa'.", call. = FALSE)

  ncell <- xdim * ydim
  row <- (seq_len(ncell) - 1) %/% xdim
  column <- (seq_len(ncell) - 1) %% xdim
  if (topol == "rect") {
    center <- cbind(x = column + 0.5, y = row + 0.5)
    polygons <- lapply(seq_len(ncell), function(i) {
      list(x = c(column[i], column[i] + 1, column[i] + 1, column[i]),
           y = c(row[i], row[i], row[i] + 1, row[i] + 1))
    })
  } else {
    radius <- 1 / sqrt(3)
    center <- cbind(x = column + 0.5 + 0.5 * (row %% 2),
                    y = row * sqrt(3) / 2 + radius)
    angle <- pi / 6 + (0:5) * pi / 3
    polygons <- lapply(seq_len(ncell), function(i) {
      list(x = center[i, "x"] + radius * cos(angle),
           y = center[i, "y"] + radius * sin(angle))
    })
  }

  bounds <- c(xmin = min(vapply(polygons, function(p) min(p$x), numeric(1))),
              xmax = max(vapply(polygons, function(p) max(p$x), numeric(1))),
              ymin = min(vapply(polygons, function(p) min(p$y), numeric(1))),
              ymax = max(vapply(polygons, function(p) max(p$y), numeric(1))))
  inradius <- vapply(seq_len(ncell), function(i) {
    polygon <- polygons[[i]]
    vertices <- cbind(x = polygon$x, y = polygon$y)
    next.vertex <- c(seq.int(2L, nrow(vertices)), 1L)
    edge <- vertices[next.vertex, , drop = FALSE] - vertices
    cell.center <- center[i, ]
    center.matrix <- matrix(cell.center, nrow(vertices), 2L, byrow = TRUE)
    projection <- rowSums((center.matrix - vertices) * edge) / rowSums(edge^2)
    projection <- pmax(0, pmin(1, projection))
    closest <- vertices + sweep(edge, 1, projection, `*`)
    min(sqrt(rowSums((center.matrix - closest)^2)))
  }, numeric(1))
  distance <- as.matrix(stats::dist(center))
  neighbors <- lapply(seq_len(ncell), function(i) {
    which(abs(distance[i, ] - 1) < 1e-7)
  })

  list(center = center, polygons = polygons, bounds = bounds,
       inradius = inradius,
       neighbors = neighbors, topol = topol)
}

som.plot.variables <- function(x, variables = NULL) {
  nvar <- ncol(x$code)
  names <- colnames(x$code)
  if (is.null(names)) names <- colnames(as.matrix(x$data))
  if (is.null(names)) names <- paste0("V", seq_len(nvar))
  if (is.null(variables)) return(seq_len(nvar))
  if (is.character(variables)) {
    index <- match(variables, names)
    if (anyNA(index)) stop("Unknown variable name in 'variables'.", call. = FALSE)
  } else if (is.numeric(variables) && all(is.finite(variables)) &&
             all(variables == as.integer(variables))) {
    index <- as.integer(variables)
  } else {
    stop("'variables' must contain column names or integer positions.",
         call. = FALSE)
  }
  if (!length(index) || any(index < 1L | index > nvar) || anyDuplicated(index))
    stop("'variables' must select distinct columns in the code matrix.",
         call. = FALSE)
  index
}

som.plot.palette <- function(palette, n = 64L) {
  if (is.function(palette)) palette <- palette(n)
  if (!is.character(palette) || length(palette) < 2L || anyNA(palette))
    stop("'palette' must be a color vector or a function returning colors.",
         call. = FALSE)
  palette
}

som.plot.color.values <- function(value, palette, limits = NULL,
                                  missing = "grey85") {
  palette <- som.plot.palette(palette)
  finite <- is.finite(value)
  if (is.null(limits)) {
    limits <- if (any(finite)) range(value[finite]) else c(0, 1)
  }
  if (length(limits) != 2L || any(!is.finite(limits)) || limits[1] > limits[2])
    stop("'zlim' must be an increasing pair of finite numbers.", call. = FALSE)
  if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
  index <- rep(NA_integer_, length(value))
  index[finite] <- 1L + round((length(palette) - 1L) *
    pmin(1, pmax(0, (value[finite] - limits[1]) / diff(limits))))
  list(color = ifelse(finite, palette[pmax(1L, index)], missing),
       palette = palette, limits = limits)
}

som.plot.radar.limits <- function(value) {
  limits <- range(c(0, value), finite = TRUE)
  if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
  limits + c(-1, 1) * diff(limits) * 0.05
}

som.plot.map.data <- function(x) {
  ncell <- x$xdim * x$ydim
  visual <- as.data.frame(x$visual)
  required <- c("x", "y", "qerror")
  if (!all(required %in% names(visual)))
    stop("The fitted object has incomplete projection data.", call. = FALSE)
  if (anyNA(visual$x) || anyNA(visual$y) ||
      any(visual$x != as.integer(visual$x)) ||
      any(visual$y != as.integer(visual$y)) ||
      any(visual$x < 0 | visual$x >= x$xdim) ||
      any(visual$y < 0 | visual$y >= x$ydim))
    stop("The fitted object has invalid projected cell coordinates.",
         call. = FALSE)
  id <- as.integer(visual$y) * x$xdim + as.integer(visual$x) + 1L
  rows <- split(seq_len(nrow(visual)), factor(id, levels = seq_len(ncell)))
  list(visual = visual, id = id, rows = rows,
       hits = tabulate(id, nbins = ncell))
}

som.plot.draw.cells <- function(geometry, fill, border = "grey35", lwd = 0.7) {
  for (i in seq_along(geometry$polygons)) {
    polygon <- geometry$polygons[[i]]
    graphics::polygon(polygon$x, polygon$y, col = fill[i], border = border,
                      lwd = lwd)
  }
}

som.plot.draw.key <- function(geometry, key, labels, colors, title = NULL,
                              cex = 0.7, xoffset = 0) {
  x <- geometry$bounds["xmax"] + 0.22 + xoffset
  top <- geometry$bounds["ymax"] - 0.08
  if (key == "numeric") {
    height <- min(diff(geometry$bounds[c("ymin", "ymax")]) * 0.72, 3.2)
    bottom <- top - height
    n <- length(colors)
    y <- seq(bottom, top, length.out = n + 1L)
    for (i in seq_len(n))
      graphics::rect(x, y[i], x + 0.16, y[i + 1L], col = colors[i], border = NA)
    graphics::segments(x, bottom, x + 0.16, bottom)
    graphics::segments(x, top, x + 0.16, top)
    graphics::text(x + 0.22, bottom, labels[1], adj = c(0, 0.5), cex = cex)
    graphics::text(x + 0.22, (bottom + top) / 2, labels[2],
                   adj = c(0, 0.5), cex = cex)
    graphics::text(x + 0.22, top, labels[3], adj = c(0, 0.5), cex = cex)
    if (!is.null(title))
      graphics::text(x, top + 0.18, title, adj = c(0, 0), cex = cex)
  } else {
    cex <- min(cex, max(0.35, diff(geometry$bounds[c("ymin", "ymax")]) /
                         max(length(labels) * 0.28, 1)))
    graphics::legend(x = x, y = top, xjust = 0, yjust = 1,
                     legend = labels, fill = colors, title = title,
                     border = NA, bty = "n", cex = cex)
  }
}

som.plot.cell.xy <- function(center, u, v, half = 0.32) {
  cbind(x = center[1] + (u - 0.5) * 2 * half,
        y = center[2] + (v - 0.5) * 2 * half)
}

som.plot.draw.pie <- function(center, counts, colors, radius) {
  total <- sum(counts)
  if (total <= 0) return(invisible(NULL))
  angle <- c(0, cumsum(counts / total) * 2 * pi) - pi / 2
  for (i in seq_along(counts)) {
    if (counts[i] == 0) next
    theta <- seq(angle[i], angle[i + 1L], length.out =
                   max(3L, ceiling(40 * counts[i] / total)))
    graphics::polygon(c(center[1], center[1] + radius * cos(theta)),
                      c(center[2], center[2] + radius * sin(theta)),
                      col = colors[i], border = "white", lwd = 0.4)
  }
}

som.plot.draw.radar <- function(center, value, limits, radius,
                                se = NULL, sdbar = 1) {
  n <- length(value)
  angle <- pi / 2 - (seq_len(n) - 1L) * 2 * pi / n
  scaled <- pmin(1, pmax(0, (value - limits[1]) / diff(limits)))
  x <- center[1] + radius * scaled * cos(angle)
  y <- center[2] + radius * scaled * sin(angle)
  graphics::segments(rep(center[1], n), rep(center[2], n),
                     center[1] + radius * cos(angle),
                     center[2] + radius * sin(angle),
                     col = "grey80", lwd = 0.45)
  if (!is.null(se) && sdbar > 0) {
    valid <- is.finite(value) & is.finite(se)
    lower <- pmax(limits[1], value - sdbar * se)
    upper <- pmin(limits[2], value + sdbar * se)
    r.lower <- radius * pmin(1, pmax(0, (lower - limits[1]) / diff(limits)))
    r.upper <- radius * pmin(1, pmax(0, (upper - limits[1]) / diff(limits)))
    x.lower <- center[1] + r.lower * cos(angle)
    y.lower <- center[2] + r.lower * sin(angle)
    x.upper <- center[1] + r.upper * cos(angle)
    y.upper <- center[2] + r.upper * sin(angle)
    graphics::segments(x.lower[valid], y.lower[valid],
                       x.upper[valid], y.upper[valid],
                       col = "grey45", lwd = 0.65)
    cap <- 0.012
    for (i in which(valid)) {
      nx <- -sin(angle[i]) * cap
      ny <- cos(angle[i]) * cap
      graphics::segments(x.lower[i] - nx, y.lower[i] - ny,
                         x.lower[i] + nx, y.lower[i] + ny,
                         col = "grey45", lwd = 0.65)
      graphics::segments(x.upper[i] - nx, y.upper[i] - ny,
                         x.upper[i] + nx, y.upper[i] + ny,
                         col = "grey45", lwd = 0.65)
    }
  }
  graphics::polygon(x, y, col = NA, border = "black", lwd = 0.65)
  if (limits[1] < 0 && limits[2] > 0) {
    zero <- (0 - limits[1]) / diff(limits)
    theta <- seq(0, 2 * pi, length.out = 65L)
    graphics::lines(center[1] + radius * zero * cos(theta),
                    center[2] + radius * zero * sin(theta),
                    col = "grey65", lty = 2, lwd = 0.45)
  }
  invisible(NULL)
}

som.plot.class.data <- function(classif, nobs, ncell, id) {
  if (is.null(classif))
    stop("'classif' is required for class-composition plots.", call. = FALSE)
  if (length(classif) != nobs)
    stop("'classif' must have one value for each training observation.",
         call. = FALSE)
  if (is.factor(classif)) levels <- levels(classif)
  else levels <- unique(as.character(classif[!is.na(classif)]))
  if (!length(levels)) stop("'classif' has no non-missing labels.", call. = FALSE)
  classif <- as.character(classif)
  counts <- matrix(0L, nrow = ncell, ncol = length(levels),
                   dimnames = list(NULL, levels))
  for (i in seq_len(ncell)) {
    rows <- which(id == i & !is.na(classif))
    if (length(rows)) counts[i, ] <- tabulate(match(classif[rows], levels),
                                               nbins = length(levels))
  }
  list(levels = levels, counts = counts)
}

#' Plot a self-organizing map
#'
#' Draw a rectangular or hexagonal map using code profiles, radar glyphs,
#' scalar cell fills, class-composition glyphs, within-cell boxplots, or a
#' user-defined glyph.
#'
#' @param x A fitted `som` object.
#' @param sdbar Number of standard errors shown in profile or radar views; use
#'   zero to omit them.
#' @param ylim Optional value range for the profile or radar view. For radar
#'   glyphs, an explicit range is shared by all cells; otherwise `same.scale`
#'   controls whether automatic limits are shared.
#' @param color Whether to color profile or radar cells by unit.
#' @param ntik Retained for compatibility; currently unused.
#' @param yadj Retained for compatibility; currently unused.
#' @param xlab,ylab Axis labels.
#' @param ... Additional arguments passed to [graphics::plot()]. New SOM plot
#'   options below must be supplied by name.
#' @param type Within-cell display: `"profile"`, `"radar"`, `"pie"`,
#'   `"stacked"`, `"rose"`, `"boxplot"`, `"none"`, or a function that draws a
#'   custom glyph for each cell.
#' @param fill Map-wide cell fill: `"none"`, `"counts"`, `"property"`,
#'   `"quality"`, or `"dist.neighbours"`.
#' @param variables Variable names or column positions used by the profile,
#'   radar, boxplot, or multiple property-map view.
#' @param classif A class label for each training observation, required by
#'   `"pie"`, `"stacked"`, and `"rose"`.
#' @param property One or more code-vector variable names or column positions
#'   for the `"property"` view. Multiple selections draw component-plane
#'   small multiples. If omitted, `variables` supplies the selection.
#' @param palette A color vector or a function returning colors for numeric
#'   cell fills.
#' @param zlim Optional finite value range shared by scalar cell fills.
#' @param class.colors Colors for the class levels in class-composition views.
#' @param show.legend Whether to draw a key for numeric fills or class colors.
#' @param glyph.args A list of additional arguments passed to a custom glyph
#'   function.
#' @param same.scale For multiple property maps, whether panels share color
#'   limits; for radar glyphs, whether cells share radial limits. With radar,
#'   `FALSE` uses each cell's own code-vector range. Defaults to `TRUE` for
#'   direct comparisons.
#' @param layout Optional row and column counts for multiple property maps.
#'   By default, panels are arranged in a near-square grid.
#' @details
#' The `"profile"` glyph displays selected code-vector values within each unit.
#' The `"radar"` glyph displays at least three selected code-vector values on
#' radial axes in variable order. Values below and above zero fall inside and
#' outside the dashed zero reference ring, respectively, when the scale spans
#' zero. The glyph radius is computed from each cell's geometry. By default,
#' radar cells share one value range; set `same.scale = FALSE` to scale each
#' cell independently.
#' The `fill` argument colors whole units by hit count, one code-vector
#' component, mean quantization error, or mean distance to immediate
#' neighboring code vectors. The
#' `"pie"` view shows class proportions and scales pie area by hit count;
#' `"stacked"` shows class proportions in a fixed-width bar; `"rose"` uses
#' fixed-angle class sectors whose area is proportional to class count.
#' `"boxplot"` shows the distribution of one selected training variable in
#' each unit. Missing class labels are omitted from class-composition glyphs.
#' For component-plane small multiples, supply several variables with
#' `fill = "property"` and `type = "none"`. The panels share a color scale by
#' default; set `same.scale = FALSE` to scale each panel independently.
#'
#' A custom glyph function is called once per unit as `type(cell, ...)`. The
#' `cell` list contains the unit index, center, polygon, bounds, hit count,
#' code vector, assigned data rows, and optional class labels. The `cell$xy()`
#' helper maps coordinates from the unit square into a compact area inside the
#' cell, so custom glyphs can work with both supported topologies.
#'
#' @return The map is drawn on the active graphics device. Scalar views return
#'   their per-unit values invisibly; multiple property maps return a named
#'   list of those vectors invisibly.
#' @examples
#' x <- matrix(rnorm(120), nrow = 30, dimnames = list(NULL, paste0("v", 1:4)))
#' fit <- som(x, 3, 3, topol = "hexa", rlen = c(10, 10))
#' plot(fit, fill = "counts", type = "none")
#' plot(fit, fill = "property", type = "none", property = "v1",
#'      zlim = c(-3, 3))
#' plot(fit, fill = "property", type = "none", variables = 1:4)
#' plot(fit, type = "radar", variables = 1:4, color = FALSE)
#' plot(fit, fill = "counts", type = "pie",
#'      classif = rep(letters[1:3], each = 10))
#' if (interactive()) {
#'   data("yeast", package = "som")
#'   yeast.x <- normalize(filtering(as.matrix(yeast[, -1, drop = FALSE])))
#'   set.seed(20261222)
#'   yeast.fit <- som(yeast.x, 6, 5, topol = "hexa",
#'                    rlen = c(50000, 50000))
#'   pdf("yeast-profile.pdf", width = 10, height = 8)
#'   par(mar = c(2.7, 2.7, 2.3, 0.7))
#'   plot(yeast.fit, type = "profile", variables = colnames(yeast.x),
#'        sdbar = 1, color = FALSE,
#'        main = "Yeast cell-cycle expression profiles")
#'   dev.off()
#'   radar.variables <- colnames(yeast.x)[seq(1, ncol(yeast.x), by = 2)]
#'   pdf("yeast-radar.pdf", width = 10, height = 8)
#'   par(mar = c(2.7, 2.7, 2.3, 0.7))
#'   plot(yeast.fit, type = "radar", variables = radar.variables,
#'        sdbar = 1, color = FALSE, same.scale = TRUE,
#'        main = "Yeast cell-cycle patterns at 20-minute intervals")
#'   dev.off()
#'
#'   iris.x <- normalize(as.matrix(iris[, 1:4]), byrow = FALSE)
#'   set.seed(20261222)
#'   iris.fit <- som(iris.x, 5, 4, topol = "hexa", rlen = c(300, 3000))
#'   pdf("iris-class-pies.pdf", width = 10, height = 6)
#'   par(mar = c(2.7, 2.7, 2.3, 0.7))
#'   plot(iris.fit, type = "pie", classif = iris$Species,
#'        class.colors = c("#0072B2", "#E69F00", "#009E73"),
#'        main = "Iris species composition by SOM unit")
#'   dev.off()
#' }
#' hit.glyph <- function(cell, cex) {
#'   at <- cell$xy(0.5, 0.5)
#'   graphics::text(at[1, "x"], at[1, "y"], cell$hits, cex = cex)
#' }
#' plot(fit, type = hit.glyph, glyph.args = list(cex = 0.7),
#'      show.legend = FALSE)
#' @seealso [som()]
#' @export
plot.som <- function(x, sdbar = 1, ylim = NULL, color = TRUE,
                     ntik = 3, yadj = 0.1, xlab = "Map x", ylab = "Map y",
                     ..., type = "profile", fill = "none", variables = NULL,
                     classif = NULL,
                     property = NULL, palette = grDevices::terrain.colors,
                     zlim = NULL, class.colors = NULL, show.legend = TRUE,
                     glyph.args = list(), same.scale = TRUE, layout = NULL) {
  if (!inherits(x, "som"))
    stop("'x' must be a fitted som object.", call. = FALSE)
  if (!is.function(type)) {
    if (type %in% c("counts", "property", "quality", "dist.neighbours") &&
        identical(fill, "none")) {
      fill <- type
      type <- "none"
    }
    allowed <- c("none", "profile", "radar", "pie", "stacked", "rose", "boxplot")
    if (length(type) != 1L || !is.character(type) || !type %in% allowed)
      stop("Unknown plot type.", call. = FALSE)
  }
  if (!is.character(fill) || length(fill) != 1L ||
      !fill %in% c("none", "counts", "property", "quality", "dist.neighbours"))
    stop("Unknown map fill.", call. = FALSE)
  if (!is.list(glyph.args)) stop("'glyph.args' must be a list.", call. = FALSE)
  if (!is.logical(show.legend) || length(show.legend) != 1L || is.na(show.legend))
    stop("'show.legend' must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(same.scale) || length(same.scale) != 1L || is.na(same.scale))
    stop("'same.scale' must be TRUE or FALSE.", call. = FALSE)

  plane.variables <- if (!is.null(property)) property else variables
  if (identical(fill, "property") && !is.null(plane.variables)) {
    plane.variables <- som.plot.variables(x, plane.variables)
    if (length(plane.variables) > 1L) {
      if (is.null(layout)) {
        ncol <- ceiling(sqrt(length(plane.variables)))
        layout <- c(ceiling(length(plane.variables) / ncol), ncol)
      }
      if (!is.numeric(layout) || length(layout) != 2L ||
          any(!is.finite(layout)) || any(layout < 1) ||
          any(layout != as.integer(layout)) || prod(layout) < length(plane.variables))
        stop("'layout' must give positive integer row and column counts for all panels.",
             call. = FALSE)
      layout <- as.integer(layout)
      plane.values <- x$code[, plane.variables, drop = FALSE]
      shared.limits <- zlim
      if (same.scale && is.null(shared.limits)) {
        finite <- plane.values[is.finite(plane.values)]
        shared.limits <- if (length(finite)) range(finite) else c(0, 1)
      }
      plot.args <- list(...)
      old.par <- graphics::par(no.readonly = TRUE)
      on.exit(graphics::par(old.par))
      graphics::par(mfrow = layout)
      result <- vector("list", length(plane.variables))
      plane.names <- colnames(x$code)
      if (is.null(plane.names)) plane.names <- colnames(as.matrix(x$data))
      if (is.null(plane.names)) plane.names <- paste0("V", seq_len(ncol(x$code)))
      names(result) <- plane.names[plane.variables]
      for (i in seq_along(plane.variables)) {
        call.args <- c(list(
          x = x, sdbar = sdbar, ylim = ylim, color = color,
          ntik = ntik, yadj = yadj, xlab = xlab, ylab = ylab,
          type = type, fill = fill, variables = variables,
          classif = classif, property = plane.variables[i],
          palette = palette,
          zlim = if (same.scale) shared.limits else zlim,
          class.colors = class.colors, show.legend = show.legend,
          glyph.args = glyph.args, same.scale = same.scale, layout = NULL
        ), plot.args)
        call.args$property <- plane.variables[i]
        if (!"main" %in% names(plot.args)) call.args$main <- names(result)[i]
        result[[i]] <- do.call(plot.som, call.args)
      }
      return(invisible(result))
    }
  }

  geometry <- som.plot.geometry(x$xdim, x$ydim, x$topol)
  mapped <- som.plot.map.data(x)
  data <- as.matrix(x$data)
  if (!is.numeric(data) || ncol(data) != ncol(x$code))
    stop("The fitted object must contain numeric training data matching its code matrix.",
         call. = FALSE)
  variable <- som.plot.variables(x, variables)
  variable.names <- colnames(x$code)
  if (is.null(variable.names)) variable.names <- colnames(data)
  if (is.null(variable.names)) variable.names <- paste0("V", seq_len(ncol(x$code)))

  fill.colors <- rep("white", length(mapped$hits))
  fill.key <- NULL
  class.key <- NULL
  values <- NULL
  view.variables <- variable
  class.data <- NULL

  if (identical(fill, "counts")) {
    values <- mapped$hits
    if (is.null(zlim)) zlim <- c(0, max(1, max(values)))
    scaled <- som.plot.color.values(values, palette, zlim)
    fill.colors <- scaled$color
    fill.key <- list(labels = signif(seq(scaled$limits[1], scaled$limits[2],
                                         length.out = 3), 3),
                     colors = scaled$palette, title = "Hits")
  } else if (identical(fill, "property")) {
    if (!is.null(property)) view.variables <- som.plot.variables(x, property)
    if (length(view.variables) != 1L)
      stop("The property view requires exactly one selected variable.",
           call. = FALSE)
    values <- x$code[, view.variables]
    scaled <- som.plot.color.values(values, palette, zlim)
    fill.colors <- scaled$color
    fill.key <- list(labels = signif(seq(scaled$limits[1], scaled$limits[2],
                                         length.out = 3), 3),
                     colors = scaled$palette,
                     title = variable.names[view.variables])
  } else if (identical(fill, "quality")) {
    values <- vapply(mapped$rows, function(rows) {
      if (!length(rows)) NA_real_ else mean(mapped$visual$qerror[rows], na.rm = TRUE)
    }, numeric(1))
    scaled <- som.plot.color.values(values, palette, zlim)
    fill.colors <- scaled$color
    fill.key <- list(labels = signif(seq(scaled$limits[1], scaled$limits[2],
                                         length.out = 3), 3),
                     colors = scaled$palette, title = "Mean qerror")
  } else if (identical(fill, "dist.neighbours")) {
    values <- vapply(seq_len(nrow(x$code)), function(i) {
      neighbors <- geometry$neighbors[[i]]
      if (!length(neighbors)) return(NA_real_)
      mean(sqrt(rowSums((x$code[neighbors, , drop = FALSE] -
                           matrix(x$code[i, ], nrow = length(neighbors),
                                  ncol = ncol(x$code), byrow = TRUE))^2)))
    }, numeric(1))
    scaled <- som.plot.color.values(values, palette, zlim)
    fill.colors <- scaled$color
    fill.key <- list(labels = signif(seq(scaled$limits[1], scaled$limits[2],
                                         length.out = 3), 3),
                     colors = scaled$palette, title = "Neighbor distance")
  }

  if (identical(type, "pie") || identical(type, "stacked") ||
             identical(type, "rose")) {
    class.data <- som.plot.class.data(classif, nrow(data), length(mapped$hits),
                                      mapped$id)
    class.colors <- if (is.null(class.colors)) {
      grDevices::rainbow(length(class.data$levels), start = 0.05, end = 0.85)
    } else {
      rep(class.colors, length.out = length(class.data$levels))
    }
    class.key <- list(labels = class.data$levels, colors = class.colors,
                      title = "Class")
  } else if (identical(type, "boxplot")) {
    if (length(variable) != 1L)
      stop("The boxplot view requires exactly one selected variable.",
           call. = FALSE)
    view.variables <- variable
  } else if (identical(type, "profile") || identical(type, "radar")) {
    if (!is.logical(color) || length(color) != 1L || is.na(color))
      stop("'color' must be TRUE or FALSE.", call. = FALSE)
    if (type %in% c("profile", "radar") &&
        (!is.numeric(sdbar) || length(sdbar) != 1L ||
         !is.finite(sdbar) || sdbar < 0))
      stop("'sdbar' must be a non-negative number.", call. = FALSE)
    if (identical(type, "radar") && length(variable) < 3L)
      stop("The radar view requires at least three selected variables.",
           call. = FALSE)
    radar.limits <- NULL
    if (is.null(ylim)) {
      if (identical(type, "radar")) {
        if (same.scale) {
          ylim <- som.plot.radar.limits(x$code[, variable])
          radar.limits <- rep(list(ylim), nrow(x$code))
        } else {
          radar.limits <- lapply(seq_len(nrow(x$code)), function(i) {
            som.plot.radar.limits(x$code[i, variable])
          })
        }
      } else {
        ylim <- range(x$code[, variable], finite = TRUE)
        if (diff(ylim) == 0) ylim <- ylim + c(-0.5, 0.5)
        ylim <- ylim + c(-1, 1) * diff(ylim) * 0.05
      }
    }
    if (!is.null(ylim) &&
        (length(ylim) != 2L || any(!is.finite(ylim)) || ylim[1] >= ylim[2]))
      stop("'ylim' must contain two increasing finite values.", call. = FALSE)
    if (identical(type, "radar") && !is.null(ylim))
      radar.limits <- rep(list(ylim), nrow(x$code))
    if (color && identical(fill, "none"))
      fill.colors <- grDevices::rainbow(length(fill.colors), start = 0.7, end = 0.1)
  }

  nkeys <- as.integer(!is.null(fill.key)) + as.integer(!is.null(class.key))
  if (identical(type, "boxplot") && show.legend) nkeys <- nkeys + 1L
  legend.space <- if (show.legend) 1.6 * nkeys else 0
  plot.xlim <- c(geometry$bounds["xmin"], geometry$bounds["xmax"] + legend.space)
  plot.ylim <- geometry$bounds[c("ymin", "ymax")]
  graphics::plot(NA_real_, NA_real_, type = "n", xlim = plot.xlim,
                 ylim = plot.ylim, asp = 1, axes = FALSE, xlab = xlab,
                 ylab = ylab, ...)
  graphics::axis(1, at = seq_len(x$xdim) - 0.5,
                 labels = seq_len(x$xdim), cex.axis = 0.7)
  graphics::axis(2, at = if (x$topol == "rect") seq_len(x$ydim) - 0.5 else
                   (seq_len(x$ydim) - 1) * sqrt(3) / 2 + 1 / sqrt(3),
                 labels = seq_len(x$ydim), las = 1, cex.axis = 0.7)
  som.plot.draw.cells(geometry, fill.colors)

  if (identical(type, "profile")) {
    y.range <- diff(ylim)
    half.x <- if (x$topol == "hexa") 0.24 else 0.34
    half.y <- if (x$topol == "hexa") 0.28 else 0.34
    for (i in seq_along(mapped$hits)) {
      center <- geometry$center[i, ]
      rows <- mapped$rows[[i]]
      code <- x$code[i, variable]
      xpos <- if (length(variable) == 1L) center["x"] else
        seq(center["x"] - half.x, center["x"] + half.x,
            length.out = length(variable))
      ypos <- center["y"] - half.y +
        (pmin(ylim[2], pmax(ylim[1], code)) - ylim[1]) / y.range * 2 * half.y
      if (length(variable) > 1L) graphics::lines(xpos, ypos, lwd = 1)
      graphics::points(xpos, ypos, pch = 16, cex = 0.35)
      if (sdbar > 0 && length(rows) > 1L) {
        cell.data <- data[rows, variable, drop = FALSE]
        se <- apply(cell.data, 2, stats::sd, na.rm = TRUE) / sqrt(length(rows))
        low <- pmax(ylim[1], code - sdbar * se)
        high <- pmin(ylim[2], code + sdbar * se)
        low.y <- center["y"] - half.y + (low - ylim[1]) / y.range * 2 * half.y
        high.y <- center["y"] - half.y + (high - ylim[1]) / y.range * 2 * half.y
        graphics::segments(xpos, low.y, xpos, high.y, lwd = 0.6)
      }
      graphics::text(center["x"], center["y"] + half.y + 0.08,
                     paste0("n=", mapped$hits[i]), cex = 0.55)
    }
  } else if (identical(type, "radar")) {
    for (i in seq_along(mapped$hits)) {
      rows <- mapped$rows[[i]]
      se <- rep(NA_real_, length(variable))
      if (length(rows) > 1L) {
        se <- apply(data[rows, variable, drop = FALSE], 2, stats::sd,
                    na.rm = TRUE) / sqrt(length(rows))
      }
      som.plot.draw.radar(geometry$center[i, ], x$code[i, variable],
                          radar.limits[[i]],
                          radius = 0.84 * geometry$inradius[i],
                          se = se, sdbar = sdbar)
    }
    graphics::text(geometry$center[, "x"], geometry$center[, "y"] + 0.43,
                   paste0("n=", mapped$hits), cex = 0.55)
  } else if (!is.null(class.data)) {
    max.hits <- max(1L, max(mapped$hits))
    for (i in seq_along(mapped$hits)) {
      center <- geometry$center[i, ]
      counts <- class.data$counts[i, ]
      if (identical(type, "pie")) {
        radius <- 0.38 * sqrt(mapped$hits[i] / max.hits)
        som.plot.draw.pie(center, counts, class.colors, radius)
      } else if (identical(type, "stacked")) {
        total <- sum(counts)
        if (total > 0) {
          left <- center["x"] - 0.34
          right <- center["x"] + 0.34
          bottom <- center["y"] - 0.18
          top <- center["y"] + 0.18
          for (j in seq_along(counts)) {
            width <- 0.68 * counts[j] / total
            if (width > 0) graphics::rect(left, bottom, left + width, top,
                                          col = class.colors[j], border = "white")
            left <- left + width
          }
        }
      } else {
        max.count <- max(1L, max(class.data$counts[, seq_along(counts), drop = FALSE]))
        radius <- 0.4
        angle.width <- 2 * pi / length(counts)
        for (j in seq_along(counts)) {
          if (counts[j] == 0) next
          sector.radius <- radius * sqrt(counts[j] / max.count)
          theta <- -pi / 2 + (j - 1) * angle.width + c(0, seq(0, angle.width,
            length.out = max(3L, ceiling(20 * angle.width / (2 * pi)))))
          graphics::polygon(c(center["x"], center["x"] + sector.radius * cos(theta)),
                            c(center["y"], center["y"] + sector.radius * sin(theta)),
                            col = class.colors[j], border = "white", lwd = 0.4)
        }
      }
      graphics::text(center["x"], center["y"] + 0.43,
                     paste0("n=", mapped$hits[i]), cex = 0.55)
    }
  } else if (identical(type, "boxplot")) {
    values <- data[, view.variables]
    limits <- range(values, finite = TRUE)
    if (!all(is.finite(limits))) stop("The selected variable has no finite values.",
                                      call. = FALSE)
    if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
    for (i in seq_along(mapped$hits)) {
      rows <- mapped$rows[[i]]
      center <- geometry$center[i, ]
      z <- values[rows]
      z <- z[is.finite(z)]
      if (length(z)) {
        q <- as.numeric(stats::quantile(z, c(0, 0.25, 0.5, 0.75, 1),
                                        names = FALSE))
        y <- center["y"] - 0.32 + (q - limits[1]) / diff(limits) * 0.64
        graphics::segments(center["x"], y[1], center["x"], y[5])
        graphics::segments(center["x"] - 0.12, y[1], center["x"] + 0.12, y[1])
        graphics::segments(center["x"] - 0.12, y[5], center["x"] + 0.12, y[5])
        graphics::rect(center["x"] - 0.2, y[2], center["x"] + 0.2, y[4],
                       col = "white", border = "black")
        graphics::segments(center["x"] - 0.2, y[3], center["x"] + 0.2, y[3],
                           lwd = 1.2)
      }
      graphics::text(center["x"], center["y"] + 0.43,
                     paste0("n=", length(z)), cex = 0.55)
    }
    if (show.legend) {
      x <- geometry$bounds["xmax"] + 0.22 +
        if (!is.null(fill.key)) 1.6 else 0
      graphics::text(x,
                     mean(geometry$bounds[c("ymin", "ymax")]),
                     paste0(variable.names[view.variables], "\n",
                            signif(limits[1], 3), " to ", signif(limits[2], 3)),
                     adj = c(0, 0.5), cex = 0.7)
    }
  } else if (is.function(type)) {
    for (i in seq_along(mapped$hits)) {
      rows <- mapped$rows[[i]]
      center <- geometry$center[i, ]
      polygon <- geometry$polygons[[i]]
      xy <- function(u, v) som.plot.cell.xy(center, u, v)
      cell <- list(index = i, center = center, polygon = polygon,
                   bounds = c(xmin = min(polygon$x), xmax = max(polygon$x),
                              ymin = min(polygon$y), ymax = max(polygon$y)),
                   hits = mapped$hits[i], code = x$code[i, ],
                   data = x$data[rows, , drop = FALSE],
                   classif = if (is.null(classif)) NULL else classif[rows],
                   xy = xy)
      do.call(type, c(list(cell = cell), glyph.args))
    }
  }

  if (show.legend && !is.null(fill.key)) {
    som.plot.draw.key(geometry, "numeric", fill.key$labels,
                      fill.key$colors, fill.key$title)
  }
  if (show.legend && !is.null(class.key)) {
    som.plot.draw.key(geometry, "categorical", class.key$labels,
                      class.key$colors, class.key$title,
                      xoffset = if (!is.null(fill.key)) 1.6 else 0)
  }
  invisible(values)
}
