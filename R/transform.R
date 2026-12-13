.effect_transform <- function(x, measure, output_measure = NULL, transform = NULL) {
  to <- if (is.null(output_measure)) measure else toupper(output_measure)
  if (!identical(measure,to)) {
    allowed <- c("SMD","ZCOR","COR","OR")
    if (!measure %in% allowed || !to %in% allowed) .invalid("These measures cannot be converted.")
    # Fisher z is asinh(d/2) for the standardized mean difference d.
    z <- switch(measure, SMD=asinh(x/2), OR=asinh(x*sqrt(3)/(2*pi)), ZCOR=x, COR=atanh(x))
    x <- switch(to, COR=tanh(z), ZCOR=z, SMD=2*sinh(z), OR=2*sinh(z)*pi/sqrt(3))
  }
  if (!is.null(transform) && toupper(transform)!="IDENTITY") {
    if (toupper(transform)!="EXP" || !to %in% c("OR","HR","RR","IRR")) {
      .invalid("Use EXP only for a log-ratio measure.")
    }
    x <- exp(x)
  }
  if (any(!is.finite(x))) .invalid("The converted effect is outside the available range.")
  x
}
