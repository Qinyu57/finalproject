# Vignette 2: CDC Firearm Mortality

## Research question

**How does US Census region relate to the state-level firearm death
rate?**

Firearm deaths are a major public health concern in the United States,
and Degli Esposti et al. ([2022](#ref-degli_esposti_county-level_2022))
showed that firearm mortality varies substantially across geographic
areas. Less is known, however, about how much of this variation is
captured by broad regional groupings, such as US Census regions, when
firearm deaths are measured at the state level. In this vignette, I use
state-level firearm death rates for 51 states and DC to compare rates
across the Northeast, Midwest, South, and West. Because the data contain
repeated yearly observations for each state, I fit a regression model
with standard errors clustered by state, and I check how sensitive the
results are to population weighting and to excluding 2005. The South had
the highest average rate and the Northeast the lowest. Compared with the
Northeast, the estimated rate ratio was 1.86 (95% CI 1.34 to 2.58) for
the Midwest, 2.51 (95% CI 1.82 to 3.45) for the South, and 2.08 (95% CI
1.39 to 3.10) for the West. These results are ecological and
observational, and region is a coarse grouping, so they describe
differences between places rather than explain why those differences
exist.

The unit of analysis is a state-year. The exposure is Census region
(Northeast, Midwest, South, West), with Northeast as the reference. The
outcome is `Death.Rate`, the annual firearm death rate per 100,000
people, which I analyze on the log scale so that coefficients can be
read as percentage differences in the rate.

We start by loading the packages. `sandwich` and `lmtest` give standard
errors that are clustered by state, because the same state appears in
many years and its rates are not independent.

Code

``` r

library(tidyverse)
```

    ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ✔ dplyr     1.2.1     ✔ readr     2.2.0
    ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ✔ ggplot2   4.0.3     ✔ tibble    3.3.1
    ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
    ✔ purrr     1.2.2
    ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ✖ dplyr::filter() masks stats::filter()
    ✖ dplyr::lag()    masks stats::lag()
    ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

Code

``` r

library(sandwich)  # clustered variance estimators
library(lmtest)    # coeftest, coefci
```

    Loading required package: zoo

    Attaching package: 'zoo'

    The following objects are masked from 'package:base':

        as.Date, as.Date.numeric

Code

``` r

library(broom)
library(knitr)

theme_set(theme_minimal(base_size = 12))
```

## Step 1. Data provenance and descriptive statistics

### Load the data

The data come from CDC firearm mortality statistics by state
(WONDER-style state tables). The file is loaded from the `data` folder
of the project, one level above this `vignettes` folder.

Code

``` r

# Rendering runs from `finalproject/vignettes/` (so the data are in `../data/`), while running a chunk
# interactively in RStudio runs from the project root (so they are in `data/`). Use whichever exists.
data_path <- c("../data/cdcfiremort.rda", "data/cdcfiremort.rda")
data_path <- data_path[file.exists(data_path)][1]
if (is.na(data_path)) stop("Cannot find the .rda file. Working directory is: ", getwd())
loaded <- load(data_path)
if (!exists("cdcfiremort")) cdcfiremort <- get(loaded[1])  # in case the object has another name

raw_df <- as_tibble(cdcfiremort)
glimpse(raw_df)
```

    Rows: 612
    Columns: 5
    $ YEAR       <int> 2024, 2024, 2024, 2024, 2024, 2024, 2024, 2024, 2024, 2024,…
    $ Location   <chr> "Alabama", "Alaska", "Arizona", "Arkansas", "California", "…
    $ Death.Rate <dbl> 23.7, 24.4, 16.9, 20.6, 7.0, 15.3, 5.8, 11.8, 19.7, 12.7, 1…
    $ Deaths.    <int> 1212, 182, 1331, 638, 2853, 961, 224, 123, 148, 3191, 1985,…
    $ URL        <chr> "/nchs/state-stats/states/al.html", "/nchs/state-stats/stat…

The [`glimpse()`](https://pillar.r-lib.org/reference/glimpse.html)
output lists every variable and its type. The year variable may be named
`Year` or `YEAR` depending on the export, so the next chunk finds it by
name and renames it to `Year`. I also make sure the rate and death count
are numeric.

Code

``` r

year_col <- names(raw_df)[str_detect(names(raw_df), regex("^year$", ignore_case = TRUE))][1]
stopifnot(!is.na(year_col))   # stop with a clear error if no year column exists

fire_df <- raw_df |>
  rename(Year = all_of(year_col)) |>
  mutate(
    Year       = as.integer(as.character(Year)),
    Death.Rate = as.numeric(Death.Rate),
    Deaths.    = as.numeric(Deaths.),
    Location   = str_squish(as.character(Location))
  )

prov <- tibble(
  item  = c("Rows", "Distinct locations", "Years present", "Missing Death.Rate", "Missing Deaths.", "Smallest Death.Rate"),
  value = c(nrow(fire_df),
            n_distinct(fire_df$Location),
            paste(sort(unique(fire_df$Year)), collapse = ", "),
            sum(is.na(fire_df$Death.Rate)),
            sum(is.na(fire_df$Deaths.)),
            min(fire_df$Death.Rate, na.rm = TRUE))
)
kable(prov, caption = "Data provenance check")
```

| item | value |
|:---|:---|
| Rows | 612 |
| Distinct locations | 51 |
| Years present | 2005, 2014, 2015, 2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024 |
| Missing Death.Rate | 0 |
| Missing Deaths. | 0 |
| Smallest Death.Rate | 2.1 |

Data provenance check {.table .caption-top}

The table confirms the structure described in the proposal: **612**
state-year rows, **51** distinct locations, and the years listed above
(2005 and then 2014 onward; 2006 to 2013 are not in the file). It also
shows that `Death.Rate` and `Deaths.` have no missing values, and that
the smallest rate is positive, so the log transformation is safe. The
proposal notes that `Death.Rate` is likely age-adjusted, but this should
be confirmed in the CDC source documentation before the final write-up.

### Derive Census region

Census region is not in the raw data, so I build it from the state name.
R’s built-in `state.name` and `state.region` objects give the region of
each of the 50 states, “North Central” is the old name for Midwest, and
DC is assigned to the South. Any `Location` that cannot be matched, for
example a national summary row, gets `NA` and is reported rather than
silently dropped.

Code

``` r

region_lookup <- tibble(
  Location = c(state.name, "District of Columbia"),
  region   = c(as.character(state.region), "South")
) |>
  mutate(region = recode(region, "North Central" = "Midwest"))

fire_df <- fire_df |>
  left_join(region_lookup, by = "Location") |>
  mutate(region = factor(region, levels = c("Northeast", "Midwest", "South", "West")))

unmatched <- fire_df |> filter(is.na(region)) |> distinct(Location)
n_unmatched_rows <- sum(is.na(fire_df$region))

fire_df |>
  distinct(Location, region) |>
  count(region, name = "locations") |>
  kable(caption = "Number of locations per Census region")
```

| region    | locations |
|:----------|----------:|
| Northeast |         9 |
| Midwest   |        12 |
| South     |        17 |
| West      |        13 |

Number of locations per Census region {.table .caption-top}

There are 0 rows whose location could not be matched to a region. The
table above shows how many states fall in each region; the South
includes DC. These regions are the exposure for all models below. For
the analysis I keep only rows with a region.

Code

``` r

model_df <- fire_df |> filter(!is.na(region))
```

### Rates by region

I first summarize the rate in each region across all state-years.
Because states are the real units, I also count how many states each
region has.

Code

``` r

region_summary <- model_df |>
  group_by(region) |>
  summarise(
    states      = n_distinct(Location),
    state_years = n(),
    mean        = round(mean(Death.Rate), 2),
    median      = round(median(Death.Rate), 2),
    sd          = round(sd(Death.Rate), 2),
    min         = round(min(Death.Rate), 2),
    max         = round(max(Death.Rate), 2),
    .groups     = "drop"
  )
kable(region_summary, caption = "Firearm death rate per 100,000 by Census region (all state-years)")
```

| region    | states | state_years |  mean | median |   sd | min |  max |
|:----------|-------:|------------:|------:|-------:|-----:|----:|-----:|
| Northeast |      9 |         108 |  7.36 |   5.55 | 3.45 | 3.0 | 14.8 |
| Midwest   |     12 |         144 | 12.72 |  12.20 | 3.63 | 6.6 | 24.2 |
| South     |     17 |         204 | 17.11 |  16.60 | 4.73 | 8.8 | 33.9 |
| West      |     13 |         156 | 15.13 |  15.15 | 5.76 | 2.1 | 27.8 |

Firearm death rate per 100,000 by Census region (all state-years)
{.table .caption-top}

Code

``` r

hi_region <- region_summary$region[which.max(region_summary$mean)]
lo_region <- region_summary$region[which.min(region_summary$mean)]
```

The **South** has the highest average firearm death rate (17.11 per
100,000) and the **Northeast** has the lowest (7.36 per 100,000). The
standard deviation and range within each region show how much states
differ from one another inside the same region, which is important
context for interpreting regional averages.

Next I look at how the rate changes over time, overall and by region.

Code

``` r

model_df |>
  group_by(Year) |>
  summarise(states = n(), mean_rate = round(mean(Death.Rate), 2), .groups = "drop") |>
  kable(caption = "Average state firearm death rate by year")
```

| Year | states | mean_rate |
|-----:|-------:|----------:|
| 2005 |     51 |     11.06 |
| 2014 |     51 |     11.45 |
| 2015 |     51 |     12.46 |
| 2016 |     51 |     13.07 |
| 2017 |     51 |     13.54 |
| 2018 |     51 |     13.45 |
| 2019 |     51 |     13.52 |
| 2020 |     51 |     15.27 |
| 2021 |     51 |     16.52 |
| 2022 |     51 |     15.78 |
| 2023 |     51 |     15.51 |
| 2024 |     51 |     14.61 |

Average state firearm death rate by year {.table .caption-top}

Code

``` r

model_df |>
  group_by(Year, region) |>
  summarise(mean_rate = round(mean(Death.Rate), 2), .groups = "drop") |>
  pivot_wider(names_from = region, values_from = mean_rate) |>
  kable(caption = "Average state firearm death rate by year and region")
```

| Year | Northeast | Midwest | South |  West |
|-----:|----------:|--------:|------:|------:|
| 2005 |      6.09 |    9.22 | 14.00 | 12.37 |
| 2014 |      6.62 |   10.32 | 13.85 | 12.68 |
| 2015 |      6.92 |   11.14 | 15.14 | 14.01 |
| 2016 |      6.97 |   12.24 | 16.01 | 14.22 |
| 2017 |      7.56 |   12.59 | 16.32 | 14.94 |
| 2018 |      7.44 |   12.38 | 16.36 | 14.79 |
| 2019 |      7.17 |   12.31 | 16.65 | 14.96 |
| 2020 |      7.73 |   14.32 | 19.30 | 16.08 |
| 2021 |      8.21 |   15.25 | 20.90 | 17.71 |
| 2022 |      8.06 |   15.21 | 19.35 | 16.98 |
| 2023 |      8.13 |   13.85 | 19.63 | 16.78 |
| 2024 |      7.47 |   13.75 | 17.87 | 16.08 |

Average state firearm death rate by year and region {.table
.caption-top}

The first table shows the unweighted average across states for each
year, and the second splits it by region. These tables show whether
regions keep the same order over time and whether there is a general
upward or downward trend. Note that the data jump from 2005 to 2014, so
a straight-line time trend must be interpreted carefully, which is why
2005 is dropped in one of the sensitivity analyses.

## Step 2. Visualization

The boxplot compares the distribution of state-year rates across
regions. Each point is a state-year, so each state contributes several
points, and the y-axis is on a log scale to match the model.

Code

``` r

ggplot(model_df, aes(region, Death.Rate, fill = region)) +
  geom_boxplot(show.legend = FALSE, outlier.alpha = 0.5) +
  scale_y_log10() +
  labs(x = NULL, y = "Firearm deaths per 100,000 (log10 scale)",
       title = "State firearm death rates by Census region")
```

![](cdcfiremort_analysis_files/figure-html/boxplot-1.png)

Each box covers the middle 50% of state-years and the line inside is the
median. Boxes that sit higher mean a higher typical rate. Overlap
between boxes means that some states in different regions have similar
rates, so the regional differences are differences in averages, not a
clean separation between regions.

## Step 3. Regression of log death rate on region and year

I fit a linear model of `log(Death.Rate)` on region and year, with
Northeast as the reference region. Year is entered as a number, so the
year coefficient is the average annual change over the observed period.
Because each state contributes several rows, ordinary standard errors
would be too small. I therefore use cluster-robust standard errors,
clustered by state.

Code

``` r

m_main <- lm(log(Death.Rate) ~ region + Year, data = model_df)

# Table with state-clustered SEs; estimates are exponentiated (ratios of rates)
cluster_tab <- function(m, dat) {
  vc <- vcovCL(m, cluster = dat$Location)
  ct <- coeftest(m, vcov. = vc)
  ci <- coefci(m, vcov. = vc)
  tibble(
    term      = rownames(ct),
    estimate  = exp(ct[, 1]),
    conf.low  = exp(ci[, 1]),
    conf.high = exp(ci[, 2]),
    p.value   = ct[, 4]
  )
}

main_tab <- cluster_tab(m_main, model_df)

main_tab |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  kable(caption = "Rate ratios vs. Northeast (state-clustered SEs)")
```

| term          | estimate | conf.low | conf.high | p.value |
|:--------------|---------:|---------:|----------:|--------:|
| (Intercept)   |    0.000 |    0.000 |     0.000 |       0 |
| regionMidwest |    1.857 |    1.337 |     2.579 |       0 |
| regionSouth   |    2.505 |    1.819 |     3.451 |       0 |
| regionWest    |    2.081 |    1.394 |     3.105 |       0 |
| Year          |    1.021 |    1.018 |     1.024 |       0 |

Rate ratios vs. Northeast (state-clustered SEs) {.table .caption-top}

Code

``` r

rr_text <- function(tab, term) {
  r <- tab |> filter(term == !!term)
  sprintf("%.2f (95%% CI %.2f to %.2f)", r$estimate, r$conf.low, r$conf.high)
}
pct_text <- function(tab, term) {
  r <- tab |> filter(term == !!term)
  sprintf("%+.0f%%", (r$estimate - 1) * 100)
}
dir_text <- function(tab, term) {
  r <- tab |> filter(term == !!term)
  if (r$p.value >= 0.05) "not clearly different from"
  else if (r$estimate > 1) "significantly higher than"
  else "significantly lower than"
}
```

Because the outcome is on the log scale, each exponentiated coefficient
is a **rate ratio**: a value of 1.20 means a 20% higher rate than the
Northeast, holding year fixed. With state-clustered standard errors, the
model shows that, compared with the Northeast, the firearm death rate is
**significantly higher than** in the Midwest (ratio 1.86 (95% CI 1.34 to
2.58), about +86%), **significantly higher than** in the South (ratio
2.51 (95% CI 1.82 to 3.45), about +151%), and **significantly higher
than** in the West (ratio 2.08 (95% CI 1.39 to 3.10), about +108%). The
year term is 1.02 (95% CI 1.02 to 1.02) per year, meaning the average
state rate changed by about +2% for each additional year.

The chunk below shows the same region effects in a plot, which makes it
easier to compare the regions.

Code

``` r

main_tab |>
  filter(str_detect(term, "^region")) |>
  mutate(term = str_remove(term, "^region")) |>
  ggplot(aes(estimate, fct_rev(factor(term, levels = c("Midwest", "South", "West"))))) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high)) +
  labs(x = "Rate ratio vs. Northeast", y = NULL,
       title = "Firearm death rate by region (state-clustered 95% CI)")
```

![](cdcfiremort_analysis_files/figure-html/coefplot-1.png)

The dashed line at 1 marks “no difference from the Northeast”. Intervals
that stay on one side of the line indicate a difference that is unlikely
to be due to chance alone. The width of each interval reflects that the
effective sample size is the number of states in each region, not the
number of state-years.

### Model fit and diagnostics

I also check the model’s fit and residuals. The chunk prints the
R-squared and number of clusters and draws the standard residual plots.

Code

``` r

cat("R-squared:", round(summary(m_main)$r.squared, 3), "\n")
```

    R-squared: 0.451 

Code

``` r

cat("Number of state clusters:", n_distinct(model_df$Location), "\n")
```

    Number of state clusters: 51 

Code

``` r

par(mfrow = c(1, 2))
plot(m_main, which = 1:2)
```

![](cdcfiremort_analysis_files/figure-html/diag-1.png)

The R-squared of 0.45 shows how much of the variation in log rates is
explained by region and year together. In the residual plots, I look for
a roughly flat line (left) and points near the diagonal (right). A few
unusual states at the tails are expected, since region does not capture
state-specific factors.

## Step 4. Sensitivity analyses

I check whether the main result depends on two choices:

1.  **Population weighting.** The main model treats every state equally,
    so small states count as much as large ones. The data have deaths
    and rates, so I back out an approximate population as
    `Deaths. / Death.Rate * 100,000` and use it as a weight. This is
    only an approximation if the rate is age-adjusted, but it is
    proportional to state size, which is what a weight needs.
2.  **Excluding 2005.** 2005 is the only year before 2014, and it is
    separated from the others by an eight-year gap, so I drop it and
    refit the model.

Code

``` r

# (1) Population-weighted model
w_df <- model_df |> mutate(pop_est = Deaths. / Death.Rate * 1e5)
m_w <- lm(log(Death.Rate) ~ region + Year, data = w_df, weights = pop_est)
tab_w <- cluster_tab(m_w, w_df)

# (2) Excluding 2005
df_no2005 <- model_df |> filter(Year != 2005)
m_no2005 <- lm(log(Death.Rate) ~ region + Year, data = df_no2005)
tab_no2005 <- cluster_tab(m_no2005, df_no2005)

comparison <- bind_rows(
  main_tab   |> mutate(model = "Main"),
  tab_w      |> mutate(model = "Population-weighted"),
  tab_no2005 |> mutate(model = "Excluding 2005")
) |>
  filter(str_detect(term, "^region")) |>
  mutate(term = str_remove(term, "^region"),
         estimate = round(estimate, 3),
         ci = sprintf("%.2f to %.2f", conf.low, conf.high)) |>
  select(model, region = term, rate_ratio = estimate, ci, p.value) |>
  mutate(p.value = round(p.value, 3))

kable(comparison, caption = "Region rate ratios (vs. Northeast) under different specifications")
```

| model               | region  | rate_ratio | ci           | p.value |
|:--------------------|:--------|-----------:|:-------------|--------:|
| Main                | Midwest |      1.857 | 1.34 to 2.58 |   0.000 |
| Main                | South   |      2.505 | 1.82 to 3.45 |   0.000 |
| Main                | West    |      2.081 | 1.39 to 3.10 |   0.000 |
| Population-weighted | Midwest |      2.108 | 1.37 to 3.24 |   0.001 |
| Population-weighted | South   |      2.520 | 1.65 to 3.86 |   0.000 |
| Population-weighted | West    |      1.755 | 1.06 to 2.91 |   0.029 |
| Excluding 2005      | Midwest |      1.885 | 1.35 to 2.64 |   0.000 |
| Excluding 2005      | South   |      2.518 | 1.81 to 3.50 |   0.000 |
| Excluding 2005      | West    |      2.093 | 1.39 to 3.14 |   0.000 |

Region rate ratios (vs. Northeast) under different specifications
{.table .caption-top}

The table puts the region rate ratios from the three specifications side
by side. In the population-weighted model, the ratios are Midwest 2.11
(95% CI 1.37 to 3.24), South 2.52 (95% CI 1.65 to 3.86), and West 1.75
(95% CI 1.06 to 2.91). When 2005 is excluded, they are Midwest 1.88 (95%
CI 1.35 to 2.64), South 2.52 (95% CI 1.81 to 3.50), and West 2.09 (95%
CI 1.39 to 3.14). If these are close to the main estimates (Midwest 1.86
(95% CI 1.34 to 2.58), South 2.51 (95% CI 1.82 to 3.45), West 2.08 (95%
CI 1.39 to 3.10)), the conclusions do not depend on how states are
weighted or on the early 2005 observations.

## Conclusions

Across 51 states and DC, firearm death rates differ clearly by Census
region. The region with the highest average rate is the **South** and
the region with the lowest is the **Northeast**. Compared with the
Northeast, the model estimates a rate ratio of 1.86 (95% CI 1.34 to
2.58) for the Midwest, 2.51 (95% CI 1.82 to 3.45) for the South and 2.08
(95% CI 1.39 to 3.10) for the West, using standard errors clustered by
state. The sensitivity analyses above show whether these estimates
change when states are weighted by population or when 2005 is excluded.

### Limitations

Region is a coarse grouping, and there is a lot of variation between
states inside each region, so the regional differences should not be
applied to individual states. The data only cover 12 years with a gap
between 2005 and 2014, and the model assumes a linear time trend. The
rate may be age-adjusted, which would make the population-weighting
approximation rough. The analysis is ecological and observational: it
describes differences between places and does not show why they exist
(for example gun laws, ownership, or demographics). With only four
regions and 51 clusters, cluster-robust standard errors may also be
somewhat too small.

## Reference

Degli Esposti, Michelle, Jason Gravel, Elinore J. Kaufman, M. Kit
Delgado, Therese S. Richmond, and Douglas J. Wiebe. 2022. “County-Level
Variation in Changes in Firearm Mortality Rates Across the US, 1989 to
1993 Vs 2015 to 2019.” *JAMA Network Open* (United States) 5 (6):
e2215557. <https://doi.org/10.1001/jamanetworkopen.2022.15557>.
