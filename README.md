# Baranyi-Curve-fit---5-curves-

# Baranyi Growth Curve Fitting in R

This R script fits bacterial growth curves using the Baranyi model for five OD-based growth datasets and visualizes the fitted curves on one graph.

## Description

The script performs nonlinear curve fitting of bacterial growth data using the Baranyi primary growth model. It fits five different growth conditions, plots all fitted curves together, and prints the estimated growth parameters and RMSE values for each condition.

The model estimates:

- `y0`: initial OD
- `ymax`: maximum OD / plateau level
- `mu`: maximum specific growth rate
- `lag`: lag phase duration
- `RMSE`: root mean square error between observed and predicted OD values

## Requirements

Install the required R package before running the script:

```r
install.packages("minpack.lm")
```

Then load it:

```r
library(minpack.lm)
```

## Input Data

Each dataset should contain two columns:

```text
Hours   OD
```

Where:

- `Hours` = time in hours
- `OD` = optical density measurement

Five datasets are included in the script as pasted text blocks:

```r
dat1_txt
dat2_txt
dat3_txt
dat4_txt
dat5_txt
```

These are converted to data frames using:

```r
read.table(text = dat1_txt, header = TRUE)
```

## Optional Spike Removal

The script removes the top 5% of OD values from each dataset to reduce the effect of spikes:

```r
cut1 <- quantile(df1$OD, 0.95)
df1 <- subset(df1, OD <= cut1)
```

To make this less strict, change `0.95` to `0.98`.

To disable spike removal, delete or comment out this section.

## Model

The Baranyi model is defined as:

```r
baranyi <- function(t, y0, ymax, mu, lag){
  A <- t + (1/mu) * log(exp(-mu*t) + exp(-mu*lag) - exp(-mu*(t + lag)))
  y0 + (ymax - y0) / (1 + exp(-mu*(A - lag)))
}
```

Each dataset is fitted using nonlinear least squares with `nlsLM()`.

## Output

The script produces:

1. A plot showing the five fitted Baranyi curves.
2. Estimated parameters for each curve.
3. RMSE values for each curve.

Example printed output:

```text
Fit 1: y0=0.43, ymax=1.30, mu=1.25, lag=1.80, RMSE=0.032
```

## Goodness of Fit

Model fit is evaluated using RMSE:

```r
RMSE = sqrt(mean((observed - predicted)^2))
```

Lower RMSE values indicate better agreement between the fitted model and the experimental OD data.

For OD-based bacterial growth curves:

- RMSE < 0.02: excellent fit
- RMSE 0.02–0.05: very good fit
- RMSE 0.05–0.10: acceptable fit
- RMSE > 0.10: poor fit or possible model mismatch

## Plot

The final plot shows all fitted growth curves in different colors:

```r
cols <- c("blue", "red", "darkgreen", "purple", "orange")
```

The legend labels are:

```r
TSB
TSB+0.5%
TSB+1%
TSB+1.5%
TSB+2%
```

Modify these labels according to your experimental conditions.

## Citation

If using the Baranyi model, cite:

Baranyi J, Roberts TA. A dynamic approach to predicting bacterial growth in food. *International Journal of Food Microbiology*. 1994;23(3–4):277–294. https://doi.org/10.1016/0168-1605(94)90157-0

## Notes

- This script is designed for OD-based bacterial growth data.
- The fitted parameters should be interpreted biologically only if the fitted curve reasonably follows the experimental data.
- RMSE is reported in OD units.
- The script can be adapted for more or fewer datasets by modifying the input data and fit sections.
