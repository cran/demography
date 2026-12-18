## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 8,
  fig.height = 5,
  out.width = "100%"
)
# Okabe-Ito colours for females and males
sexcol <- c(female = "#D55E00", male = "#0072B2")

## ----packages, message = FALSE------------------------------------------------
library(demography)

## ----example------------------------------------------------------------------
nor <- set.upperage(nor.mort, 100)
pop <- set.upperage(nor.pop, 100)
nor

## ----matrices-----------------------------------------------------------------
names(nor$rate)
nor$rate$female[1:5, 1:5]

## ----dataframe----------------------------------------------------------------
nor |>
  extract.years(2024) |>
  as.data.frame() |>
  head()

## ----rainbow, fig.alt="Rainbow plot of female mortality rates in Norway, 1900-2024."----
plot(nor, series = "female")

## ----time, fig.alt="Female mortality rates in Norway plotted against year, one line per age."----
plot(nor, series = "female", plot.type = "time", xlab = "Year")

## ----pyramid, fig.alt="Population pyramid for Norway in 2025."----------------
pop2025 <- lapply(extract.years(pop, 2025)$pop, drop)
xmax <- max(pop2025$female, pop2025$male)
barplot(-pop2025$female, horiz = TRUE, space = 0, border = NA, col = sexcol["female"],
  xlim = c(-1, 1) * xmax, axes = FALSE, axisnames = FALSE,
  xlab = "Population", ylab = "Age", main = "Norway, 2025")
barplot(pop2025$male, horiz = TRUE, space = 0, border = NA, col = sexcol["male"], add = TRUE, axes = FALSE, axisnames = FALSE)
axis(1, at = pretty(c(-xmax, xmax)), labels = abs(pretty(c(-xmax, xmax))))
axis(2, at = seq(0, 100, by = 20) + 0.5, labels = seq(0, 100, by = 20))
legend("topright", legend = c("Female", "Male"), fill = sexcol, border = NA)

## ----lifetable----------------------------------------------------------------
# Life table for females in Norway in 2000
lifetable(nor, series = "female", years = 2000) |>
  as.data.frame() |>
  head()

## ----e0, fig.alt="Life expectancy at birth for females and males in Norway, 1900-2024."----
e0f <- life.expectancy(nor, series = "female")
e0m <- life.expectancy(nor, series = "male")
plot(e0f, ylim = range(e0f, e0m), col = sexcol["female"], xlab = "Year", ylab = "Life expectancy at birth")
lines(e0m, col = sexcol["male"])
legend("bottomright", legend = c("Female", "Male"), col = sexcol, lty = 1)

## ----cohort, fig.alt="Cohort life expectancy at age 60 for Norwegian females, by year in which the cohort was aged 60."----
plot(na.omit(life.expectancy(nor, series = "female", type = "cohort", age = 60)),
  xlab = "Year cohort was aged 60", ylab = "Cohort life expectancy at 60", col = sexcol["female"])

## ----smoothing, fig.alt="Observed and smoothed mortality rates for males in Norway in 1967."----
nor.sm <- smooth.demogdata(nor)
plot(nor, series = "male", years = 1967, type = "p", pch = 1, col = "gray")
lines(nor.sm, series = "male", years = 1967, col = sexcol["male"])

## ----lc-----------------------------------------------------------------------
lc <- lca(nor, series = "female", interpolate = TRUE)
lc

## ----lc2, fig.alt="Components from the Lee-Carter model for female mortality in Norway."----
plot(lc)

## ----lc3, fig.alt="Forecast female mortality rates for Norway from the Lee-Carter model, 2025-2044."----
fc_lc <- forecast(lc, h = 20)
plot(fc_lc)

## ----lc4, fig.alt="Forecast life expectancy at birth for Norwegian females from the Lee-Carter model."----
plot(e0(fc_lc, PI = TRUE, nsim = 200), xlab = "Year", ylab = "Life expectancy at birth")

## ----lc5, fig.alt="Cohort mortality rates for Norwegian females aged 60 in 2004, observed to 2024 and forecast after."----
clt <- lifetable(fc_lc, type = "cohort", ages = 60, years = 2004)
plot(as.numeric(rownames(clt$mx)), clt$mx[, 1],
  log = "y", type = "l", xlab = "Age", ylab = "Mortality rate",
  col = sexcol["female"], main = "Females aged 60 in 2004"
)
abline(v = 60 + 2024 - 2004, lty = 2)

## ----fdm, fig.alt="Basis functions and coefficients from the functional data model for male mortality in Norway."----
fit_fdm <- fdm(nor.sm, series = "male", order = 3)
plot(fit_fdm)

## ----fdm2, fig.alt="Forecast male mortality rates for Norway from the functional data model, 2025-2044."----
fc_fdm <- forecast(fit_fdm, h = 20)
plot(fc_fdm)

## ----fdm3---------------------------------------------------------------------
models(fc_fdm)

## ----coherent-----------------------------------------------------------------
fit_coherent <- coherentfdm(nor.sm)
fc_coherent <- forecast(fit_coherent, h = 20)
names(fc_coherent)

## ----coherent2, fig.alt="Life expectancy at birth in Norway, observed to 2024 and coherent forecasts to 2044, for females and males."----
e0f_fc <- e0(fc_coherent, series = "female")$mean
e0m_fc <- e0(fc_coherent, series = "male")$mean
plot(e0f, xlim = c(1900, 2044), ylim = range(e0f, e0m, e0f_fc, e0m_fc),
  col = sexcol["female"], xlab = "Year", ylab = "Life expectancy at birth")
lines(e0m, col = sexcol["male"])
lines(e0f_fc, col = sexcol["female"], lty = 2)
lines(e0m_fc, col = sexcol["male"], lty = 2)
legend("bottomright", legend = c("Female", "Male"), col = sexcol, lty = 1)

## ----fertility, fig.alt="Smoothed fertility rates for Norway, 1967-2024."-----
fert.sm <- smooth.demogdata(nor.fert)
plot(fert.sm)

## ----tfr, fig.alt="Total fertility rate for Norway from 2000, with forecasts and 80% prediction intervals to 2044."----
fit_fert <- fdm(extract.years(fert.sm, 2000:2024))
fc_fert <- forecast(fit_fert, h = 20)
plot(tfr(fc_fert, PI = TRUE, nsim = 200), xlab = "Year", ylab = "Total fertility rate (per 1000 women)")

## ----popmortality-------------------------------------------------------------
fit_mortality <- coherentfdm(extract.years(nor.sm, 1950:2024))

## ----migration, fig.alt="Estimated net migration to Norway by age for females, 1967-2024."----
mig <- netmigration(nor, nor.fert, startyearpop = pop)
plot(mig, series = "female", ylab = "Net migration")

## ----migration2---------------------------------------------------------------
fit_migration <- coherentfdm(mig)

## ----simulation---------------------------------------------------------------
set.seed(2025)
h <- 10
future <- pop.sim(
  mort = forecast(fit_mortality, h = h),
  fert = forecast(fit_fert, h = h),
  mig = forecast(fit_migration, h = h),
  firstyearpop = pop,
  N = 200
)
dim(future$female)

## ----population_plot, fig.alt="Simulated female population by age for one sample path, 2026-2035, with observed populations from 2010 to 2025 in grey."----
recent <- extract.years(pop, 2010:2025)
matplot(nor$age, recent$pop$female, type = "l", lty = 1, col = "gray",
  xlab = "Age", ylab = "Population", main = "Females")
matlines(nor$age, future$female[, , 1], lty = 1, col = rainbow(h * 1.25)[seq(h)])

## ----mean_age-----------------------------------------------------------------
mean_age <- function(x) {
  apply(x, c(2, 3), function(p) sum(p * (nor$age + 0.5)) / sum(p)) |>
    rowMeans()
}
rbind(female = mean_age(future$female), male = mean_age(future$male)) |>
  round(2)

## ----population_pyramid, fig.alt="Population pyramid for Norway in 2035 with 95% prediction intervals."----
pyramid <- function(x, sign) {
  q <- apply(x[, "2035", ], 1, quantile, prob = c(0.025, 0.5, 0.975))
  polygon(sign * c(q[1, ], rev(q[3, ])), c(nor$age, rev(nor$age)), col = adjustcolor("#c14b14", 0.2), border = NA)
  lines(sign * q[2, ], nor$age, col = "#c14b14")
}
xmax <- max(future$female[, "2035", ], future$male[, "2035", ])
plot(NULL, xlim = c(-1, 1) * xmax, ylim = range(nor$age), xaxt = "n",
  xlab = "Population", ylab = "Age", main = "Norway, 2035")
axis(1, at = pretty(c(-xmax, xmax)), labels = abs(pretty(c(-xmax, xmax))))
pyramid(future$female, -1)
pyramid(future$male, 1)
text(c(-1, 1) * xmax * 0.8, 95, c("Female", "Male"))

