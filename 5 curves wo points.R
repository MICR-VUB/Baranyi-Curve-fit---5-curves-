# Five Baranyi model fits on one graph (5 datasets, 5 colors)
# install.packages("minpack.lm")  # run once
library(minpack.lm)

# --------- DATASET 1 (PASTE YOUR FIRST DATA HERE) ----------
dat1_txt <- "
Hours	OD
0.01	0.43

8.42	1.30
"

# --------- DATASET 2 (PASTE YOUR SECOND DATA HERE) ----------
dat2_txt <- "
Hours	OD
0.01	0.48

8.36	1.39
"

# --------- DATASET 3 (PASTE YOUR THIRD DATA HERE) ----------
dat3_txt <- "
Hours	OD
0.01	0.42

8.36	1.34
"

# --------- DATASET 4 (PASTE YOUR FOURTH DATA HERE) ----------
dat4_txt <- "
Hours	OD
0.01	0.41

8.29	1.2
"

# --------- DATASET 5 (PASTE YOUR FIFTH DATA HERE) ----------
dat5_txt <- "
Hours	OD
0.02	0.46

8.39	0.87
"

df1 <- read.table(text = dat1_txt, header = TRUE)
df2 <- read.table(text = dat2_txt, header = TRUE)
df3 <- read.table(text = dat3_txt, header = TRUE)
df4 <- read.table(text = dat4_txt, header = TRUE)
df5 <- read.table(text = dat5_txt, header = TRUE)

# OPTIONAL: remove spikes (top 5% by OD). Change 0.95 to 0.98 for top 2%.
cut1 <- quantile(df1$OD, 0.95); df1 <- subset(df1, OD <= cut1)
cut2 <- quantile(df2$OD, 0.95); df2 <- subset(df2, OD <= cut2)
cut3 <- quantile(df3$OD, 0.95); df3 <- subset(df3, OD <= cut3)
cut4 <- quantile(df4$OD, 0.95); df4 <- subset(df4, OD <= cut4)
cut5 <- quantile(df5$OD, 0.95); df5 <- subset(df5, OD <= cut5)

# ---- Baranyi model ----
baranyi <- function(t, y0, ymax, mu, lag){
  A <- t + (1/mu) * log(exp(-mu*t) + exp(-mu*lag) - exp(-mu*(t + lag)))
  y0 + (ymax - y0) / (1 + exp(-mu*(A - lag)))
}

fit_baranyi <- function(df){
  y0_start   <- mean(head(df$OD, min(10, nrow(df))))
  ymax_obs   <- max(df$OD)
  ymax_start <- mean(tail(df$OD, min(20, nrow(df))))
  
  dt <- diff(df$Hours); dOD <- diff(df$OD)
  slope <- dOD/dt
  mu_start <- max(slope, na.rm=TRUE) / max((ymax_start - y0_start), 1e-6)
  mu_start <- max(mu_start, 0.1)
  
  target <- y0_start + 0.10*(ymax_start - y0_start)
  lag_start <- df$Hours[which.min(abs(df$OD - target))]
  lag_start <- max(lag_start, 0)
  
  start <- list(y0=y0_start, ymax=ymax_obs, mu=mu_start, lag=lag_start)
  
  nlsLM(
    OD ~ baranyi(Hours, y0, ymax, mu, lag),
    data = df,
    start = start,
    lower = c(y0=0,        ymax=0.95*ymax_obs, mu=1e-3, lag=0),
    upper = c(y0=y0_start, ymax=1.05*ymax_obs, mu=50,   lag=max(df$Hours)),
    weights = df$OD^2,  # emphasizes late/plateau points; use rep(1,nrow(df)) if unweighted
    control = nls.lm.control(maxiter = 8000)
  )
}

fit1 <- fit_baranyi(df1)
fit2 <- fit_baranyi(df2)
fit3 <- fit_baranyi(df3)
fit4 <- fit_baranyi(df4)
fit5 <- fit_baranyi(df5)

# ---- predictions ----
xmin <- min(df1$Hours, df2$Hours, df3$Hours, df4$Hours, df5$Hours)
xmax <- max(df1$Hours, df2$Hours, df3$Hours, df4$Hours, df5$Hours)
tt <- seq(xmin, xmax, length.out = 500)

pred1 <- predict(fit1, newdata = data.frame(Hours = tt))
pred2 <- predict(fit2, newdata = data.frame(Hours = tt))
pred3 <- predict(fit3, newdata = data.frame(Hours = tt))
pred4 <- predict(fit4, newdata = data.frame(Hours = tt))
pred5 <- predict(fit5, newdata = data.frame(Hours = tt))

# ---- plot all datasets + all fitted curves ----
cols <- c("blue", "red", "darkgreen", "purple", "orange")

yl <- range(c(df1$OD, df2$OD, df3$OD, df4$OD, df5$OD, pred1, pred2, pred3, pred4, pred5), na.rm=TRUE)

plot(df1$Hours, df1$OD, type="n", xlab="Hours", ylab="OD", ylim=yl, xaxt="n", main="")

axis(1, at=seq(0, ceiling(xmax), by=1))

lines(tt, pred1, col=cols[1], lwd=2)
lines(tt, pred2, col=cols[2], lwd=2)
lines(tt, pred3, col=cols[3], lwd=2)
lines(tt, pred4, col=cols[4], lwd=2)
lines(tt, pred5, col=cols[5], lwd=2)

legend("bottomright",
       legend=c("TSB", "TSB+0.5%", "TSB+1%", "TSB+1.5%", "TSB+2%"),
       col=cols, lwd=2, pch=16, bty="n")

# ---- function to calculate RMSE ----
calc_rmse <- function(fit, df){
  pred <- predict(fit, newdata = df)
  sqrt(mean((df$OD - pred)^2))
}

# ---- calculate RMSE for each fit ----
rmse1 <- calc_rmse(fit1, df1)
rmse2 <- calc_rmse(fit2, df2)
rmse3 <- calc_rmse(fit3, df3)
rmse4 <- calc_rmse(fit4, df4)
rmse5 <- calc_rmse(fit5, df5)

# ---- print parameters + RMSE ----
cat("Fit 1:",
    paste(sprintf("%s=%.6g", names(coef(fit1)), unname(coef(fit1))), collapse=", "),
    sprintf(", RMSE=%.6f", rmse1),
    "\n")

cat("Fit 2:",
    paste(sprintf("%s=%.6g", names(coef(fit2)), unname(coef(fit2))), collapse=", "),
    sprintf(", RMSE=%.6f", rmse2),
    "\n")

cat("Fit 3:",
    paste(sprintf("%s=%.6g", names(coef(fit3)), unname(coef(fit3))), collapse=", "),
    sprintf(", RMSE=%.6f", rmse3),
    "\n")

cat("Fit 4:",
    paste(sprintf("%s=%.6g", names(coef(fit4)), unname(coef(fit4))), collapse=", "),
    sprintf(", RMSE=%.6f", rmse4),
    "\n")

cat("Fit 5:",
    paste(sprintf("%s=%.6g", names(coef(fit5)), unname(coef(fit5))), collapse=", "),
    sprintf(", RMSE=%.6f", rmse5),
    "\n")
