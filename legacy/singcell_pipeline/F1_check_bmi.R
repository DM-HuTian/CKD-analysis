# Verify the bmi column: are these真 BMI, or body weight?
d <- obj@meta.data[!duplicated(obj@meta.data$orig.ident),
                   c("orig.ident","group","mGFR","age","sex","height","weight","bmi")]
d <- d[order(d$orig.ident), ]
d$bmi_recomputed_m  <- round(d$weight / (d$height)^2, 2)          # height in metres
d$bmi_recomputed_cm <- round(d$weight / (d$height/100)^2, 2)      # height in cm
print(d, row.names = FALSE)

cat("\nheight range:", range(d$height), "\nweight range:", range(d$weight),
    "\nbmi column range:", range(d$bmi), "\n")
