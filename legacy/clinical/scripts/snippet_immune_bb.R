library(glmmTMB)                                          # 稿件的主模型：β-二项回归，含测序深度批次
bb <- function(v = NULL) {                                # v：额外加入的一个临床指标；NULL 为原模型
  dat <- if (is.null(v)) x else x[!is.na(x[[v]]), ]
  f <- "cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch"
  if (!is.null(v)) f <- paste0(f, " + scale(", v, ")")
  co <- summary(glmmTMB(as.formula(f), family = betabinomial(), data = dat))$coefficients$cond["I(mGFR/10)", ]
  data.frame(adjusted_for = if (is.null(v)) "none" else v, n = nrow(dat), OR = exp(co[[1]]),
             lo = exp(co[[1]] - 1.96 * co[[2]]), hi = exp(co[[1]] + 1.96 * co[[2]]), P = co[[4]])
}
res_bb <- do.call(rbind, lapply(c(list(NULL), as.list(vars)), bb))   # OR：mGFR 每高 10 mL/min/1.73 m2
print(cbind(res_bb[1:2], round(res_bb[3:5], 2), P = signif(res_bb$P, 2)), row.names = FALSE)
