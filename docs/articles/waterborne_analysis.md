# Vignette 1: CDC Waterborne Disease Outbreaks

## Research question

**How does the type of water system involved in a drinking-water
outbreak (community vs. individual/private vs. other) relate to the
number of people who become ill per outbreak?**

Waterborne disease outbreaks remain a public health concern in the
United States, and Craun et al. ([2010](#ref-craun_causes_2010)) showed
that their causes and contributing deficiencies vary across water system
types. Less is known, however, about whether the *size* of an outbreak,
measured by the number of people who become ill, also differs by the
type of water system involved. In this vignette, I use 1,175 reported
drinking-water outbreaks to compare outbreak size across Community,
Non-community public, Individual/Private, and Other water systems.
Because outbreak size is a highly right-skewed count, I fit negative
binomial regression models, first unadjusted and then adjusted for
region and year. Relative to Community systems, outbreaks linked to
Individual/Private systems had a significantly lower mean size, both in
the unadjusted model (ratio 0.03, 95% CI 0.02 to 0.04) and after
adjusting for region and year (ratio 0.49, 95% CI 0.33 to 0.75). These
results are observational and based on reported outbreaks only, so they
describe associations rather than causal effects.

The unit of analysis is one reported outbreak. I restrict the data to
outbreaks whose primary transmission mode is water and whose exposure is
exactly “drinking water”. The exposure is `water_type` (reference level:
Community) and the outcome is `illnesses`, a right-skewed count.

We start by loading the packages. `MASS` provides the negative binomial
model, `broom` turns model output into tidy tables, and `lubridate`
helps with dates.

Code

``` r

library(tidyverse)
library(lubridate)
library(MASS)      # glm.nb
library(broom)
library(knitr)

# MASS masks dplyr::select, so restore it
select <- dplyr::select
theme_set(theme_minimal(base_size = 12))
```

## Step 1. Load and tidy the data

The raw CDC data are stored as a list of text records, and the fields
available differ from record to record. The code below loads the file,
then converts every record into one row of a data frame. Fields missing
from a record become `NA`, and empty strings are also set to `NA`.

Code

``` r

# The .qmd sits in `finalproject/vignettes/`, so go up one level to reach `data/`
loaded <- load("../data/waterborne.rda")
if (!exists("waterborne")) waterborne <- get(loaded[1])  # in case the object has another name

# Convert a list of records (variable fields) to a tidy tibble of text columns
to_chr <- function(x) {
  if (is.null(x) || length(x) == 0) NA_character_
  else paste(unlist(x), collapse = ";")
}

if (is.data.frame(waterborne)) {
  raw_df <- as_tibble(waterborne) |> mutate(across(everything(), as.character))
} else {
  raw_df <- map_dfr(waterborne, \(rec) as_tibble(map(rec, to_chr)))
}

raw_df <- raw_df |>
  mutate(across(where(is.character), \(x) na_if(str_squish(x), "")))

glimpse(raw_df)
```

    Rows: 66,713
    Columns: 23
    $ `:id`                        <chr> "row-hyg9-jcdi~yik4", "row-fpay-ixyk~rxc9…
    $ `:version`                   <chr> "rv-vb33.4br8-pajm", "rv-5rxm_n3hr.3t9z",…
    $ `:created_at`                <chr> "2024-12-20T19:57:31.962Z", "2024-12-20T1…
    $ `:updated_at`                <chr> "2024-12-20T19:57:31.962Z", "2024-12-20T1…
    $ year                         <chr> "1971", "1971", "1971", "1971", "1971", "…
    $ month                        <chr> "2", "6", "6", "6", "6", "6", "7", "7", "…
    $ state                        <chr> "California", "Alabama", "Arkansas", "Mis…
    $ primary_mode                 <chr> "Water", "Water", "Water", "Water", "Wate…
    $ etiology                     <chr> "Copper", "Selenium", "Hepatitis A", "Unk…
    $ etiology_status              <chr> "Confirmed", "Confirmed", "Confirmed", "S…
    $ setting                      <chr> "Restaurant", "Unknown", "Store", "Subdiv…
    $ illnesses                    <chr> "2", "3", "98", "2", "200", "3", "3500", …
    $ deaths                       <chr> "0", "0", "0", "0", "0", "0", "0", "0", "…
    $ water_exposure               <chr> "Drinking water", "Drinking water", "Drin…
    $ water_type                   <chr> "Community", "Individual/Private", "Other…
    $ serotype_or_genotype         <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ hospitalizations             <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ info_on_hospitalizations     <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ info_on_deaths               <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ food_vehicle                 <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ ifsac_category               <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ food_contaminated_ingredient <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    $ animal_type                  <chr> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…

All columns are still text at this point. Next I convert `illnesses`,
`year` and `month` to numbers and build a `Date` variable from `year`
and `month`. When the month is missing, I use January so that the date
can still be created.

Code

``` r

all_df <- raw_df |>
  mutate(
    illnesses = suppressWarnings(as.numeric(illnesses)),
    year      = as.integer(year),
    month     = suppressWarnings(as.integer(month)),
    Date      = make_date(year, coalesce(month, 1L), 1L)
  )
```

The dataset contains **66,713** outbreak records covering the years 1971
to 2023, and all transmission modes. The next chunk narrows it down to
the population of interest.

### Cohort selection

I keep only outbreaks with `primary_mode == "Water"`, and then only
those whose `water_exposure` is exactly “Drinking water”. Records that
list drinking water together with another exposure are excluded, so that
the exposure is clearly drinking water.

Code

``` r

water_df <- all_df |> filter(primary_mode == "Water")
drink_df <- water_df |> filter(water_exposure == "Drinking water")

tibble(
  step = c("All records", "primary_mode == Water", "water_exposure == Drinking water"),
  n    = c(nrow(all_df), nrow(water_df), nrow(drink_df))
) |> kable(caption = "Sample flow")
```

| step                             |     n |
|:---------------------------------|------:|
| All records                      | 66713 |
| primary_mode == Water            |  3106 |
| water_exposure == Drinking water |  1256 |

Sample flow {.table .caption-top}

Of all records, 3,106 are water-borne outbreaks, and 1,256 of these have
drinking water as the only exposure.

### Recode `water_type` and Census region

The exposure variable has many raw labels. I collapse them into four
groups: Community (the reference), Individual/Private, Non-community
public systems (transient and non-transient), and Other (CDC “Other”,
commercially bottled and bulk water). Records coded “Unknown” or with
several types separated by “;” get their own labels so that I can
exclude them from the main analysis and use them in the sensitivity
analysis. I also map each `state` to a Census region, so that region can
be used as a covariate. Multistate outbreaks and territories cannot be
mapped and become `NA`.

Code

``` r

# Region lookup (Census regions); multistate/territories -> NA
region_lookup <- tibble(
  state  = state.name,
  region = as.character(state.region)
) |>
  mutate(region = recode(region, "North Central" = "Midwest")) |>
  bind_rows(tibble(state = "District of Columbia", region = "South"))

classify_type <- function(x) {
  case_when(
    is.na(x)                                                    ~ NA_character_,
    str_detect(x, ";")                                          ~ "Multiple",
    str_detect(x, regex("^unknown", ignore_case = TRUE))        ~ "Unknown",
    str_detect(x, regex("^community", ignore_case = TRUE))      ~ "Community",
    str_detect(x, regex("individual|private", ignore_case = TRUE)) ~ "Individual/Private",
    str_detect(x, regex("non-?community|transient", ignore_case = TRUE)) ~ "Non-community public",
    TRUE                                                        ~ "Other"  # Other, bottled, bulk water
  )
}

drink_df <- drink_df |>
  mutate(water_type_raw = classify_type(water_type)) |>
  left_join(region_lookup, by = "state")

drink_df |>
  count(water_type_raw, name = "n") |>
  kable(caption = "Water-type coding within drinking-water outbreaks")
```

| water_type_raw       |   n |
|:---------------------|----:|
| Community            | 680 |
| Individual/Private   | 112 |
| Multiple             |  17 |
| Non-community public |  27 |
| Other                | 356 |
| Unknown              |  63 |
| NA                   |   1 |

Water-type coding within drinking-water outbreaks {.table .caption-top}

Code

``` r

n_no_region <- sum(is.na(drink_df$region))
```

The table above shows how many outbreaks fall into each water-type
group, including the excluded “Unknown” and “Multiple” groups. In total,
16 drinking-water outbreaks have no Census region (multistate outbreaks,
territories, or missing state). They stay in the unadjusted models but
drop out of the region-adjusted model.

Now I build the two analysis datasets. The **primary** set drops
“Unknown”, “Multiple” and missing types. The **sensitivity** set keeps
“Unknown” as its own level and puts multi-type records into “Other”.

Code

``` r

lv <- c("Community", "Individual/Private", "Non-community public", "Other")

# Primary analysis: drop Unknown, Multiple, NA
primary_df <- drink_df |>
  filter(water_type_raw %in% lv) |>
  mutate(water_type = factor(water_type_raw, levels = lv))

# Sensitivity: keep Unknown as its own level, Multiple -> Other
sens_df <- drink_df |>
  filter(!is.na(water_type_raw)) |>
  mutate(
    water_type = case_when(
      water_type_raw == "Multiple" ~ "Other",
      TRUE ~ water_type_raw
    ),
    water_type = factor(water_type, levels = c(lv, "Unknown"))
  )

n_missing_ill <- sum(is.na(primary_df$illnesses))
```

The primary analysis has **N = 1,175** outbreaks, and the sensitivity
analysis has N = 1,255. Among the primary outbreaks, 0 have a missing
number of illnesses and are left out of the models.

## Step 2. Descriptive statistics

I first summarize how many outbreaks and how many illnesses occur in
each type of water system. Because the outcome is heavily skewed, the
median and IQR describe a “typical” outbreak better than the mean.

Code

``` r

type_summary <- primary_df |>
  group_by(water_type) |>
  summarise(
    outbreaks = n(),
    total_ill = sum(illnesses, na.rm = TRUE),
    median    = median(illnesses, na.rm = TRUE),
    IQR       = IQR(illnesses, na.rm = TRUE),
    mean      = round(mean(illnesses, na.rm = TRUE), 1),
    max       = max(illnesses, na.rm = TRUE),
    .groups   = "drop"
  )

kable(type_summary, caption = "Outbreaks and illnesses by water type")
```

| water_type           | outbreaks | total_ill | median |   IQR |  mean |    max |
|:---------------------|----------:|----------:|-------:|------:|------:|-------:|
| Community            |       680 |    525169 |    7.5 | 40.00 | 772.3 | 403000 |
| Individual/Private   |       112 |      2260 |    5.5 | 12.25 |  20.2 |    693 |
| Non-community public |        27 |       964 |   19.0 | 45.00 |  35.7 |    229 |
| Other                |       356 |     50562 |   48.0 | 86.00 | 142.0 |  11400 |

Outbreaks and illnesses by water type {.table .caption-top}

Code

``` r

top_n_type   <- type_summary$water_type[which.max(type_summary$outbreaks)]
top_med_type <- type_summary$water_type[which.max(type_summary$median)]
low_med_type <- type_summary$water_type[which.min(type_summary$median)]
```

Most outbreaks involve **Community** systems. The typical outbreak is
largest in **Other** systems (median 48 ill) and smallest in
**Individual/Private** systems (median 5.5 ill). In every group the mean
is above the median, which already points to a few very large outbreaks.

Next I look at how outbreaks are spread across time and space.

Code

``` r

primary_df |>
  mutate(decade = paste0(floor(year / 10) * 10, "s")) |>
  count(decade, water_type) |>
  pivot_wider(names_from = water_type, values_from = n, values_fill = 0) |>
  kable(caption = "Outbreaks by decade and water type")
```

| decade | Community | Individual/Private | Other | Non-community public |
|:-------|----------:|-------------------:|------:|---------------------:|
| 1970s  |        91 |                 15 |   139 |                    0 |
| 1980s  |       142 |                 19 |   105 |                    0 |
| 1990s  |        58 |                 16 |    65 |                    0 |
| 2000s  |        73 |                 28 |    38 |                   10 |
| 2010s  |       242 |                 23 |     8 |                   14 |
| 2020s  |        74 |                 11 |     1 |                    3 |

Outbreaks by decade and water type {.table .caption-top}

Code

``` r

primary_df |>
  count(region = coalesce(region, "Unmapped"), water_type) |>
  pivot_wider(names_from = water_type, values_from = n, values_fill = 0) |>
  kable(caption = "Outbreaks by Census region and water type")
```

| region    | Community | Individual/Private | Non-community public | Other |
|:----------|----------:|-------------------:|---------------------:|------:|
| Midwest   |       149 |                 21 |                    5 |    66 |
| Northeast |       154 |                 25 |                    4 |   144 |
| South     |       219 |                 51 |                    5 |    50 |
| Unmapped  |        10 |                  0 |                    0 |     3 |
| West      |       148 |                 15 |                   13 |    93 |

Outbreaks by Census region and water type {.table .caption-top}

The first table shows how the number of reported outbreaks of each type
changed across decades, and the second shows the regional mix. These
counts depend on what is reported as well as on what happened, so I
treat them as descriptive context rather than as rates.

Finally, I check the distribution of the outcome itself.

Code

``` r

summary(primary_df$illnesses)
```

        Min.  1st Qu.   Median     Mean  3rd Qu.     Max.
         2.0      3.0     16.0    492.7     63.5 403000.0 

Code

``` r

quantile(primary_df$illnesses, c(.5, .75, .9, .95, .99), na.rm = TRUE)
```

       50%    75%    90%    95%    99%
      16.0   63.5  202.6  559.1 2822.4 

Code

``` r

ggplot(primary_df, aes(illnesses)) +
  geom_histogram(bins = 40, fill = "steelblue", colour = "white") +
  scale_x_log10() +
  labs(x = "Number ill (log10 scale)", y = "Outbreaks",
       title = "Distribution of illnesses per outbreak")
```

![](waterborne_analysis_files/figure-html/desc-illnesses-1.png)

The median outbreak makes 16 people ill, while the largest makes 403,000
ill. The 99th percentile is 2822. This long right tail is why I use a
log scale in the plots and a negative binomial model (which handles
overdispersed counts) instead of ordinary least squares on the raw
counts.

## Step 3. Visualization

### Time trends

The first plot shows the number of reported outbreaks per year for each
water type. The second shows the median number ill per outbreak over
time, on a log scale, with a smooth trend line.

Code

``` r

primary_df |>
  count(year, water_type) |>
  ggplot(aes(year, n, colour = water_type)) +
  geom_line(linewidth = 0.8) +
  labs(x = "Year", y = "Reported outbreaks", colour = "Water type",
       title = "Reported drinking-water outbreaks over time")
```

![](waterborne_analysis_files/figure-html/trend-1.png)

Code

``` r

primary_df |>
  group_by(year, water_type) |>
  summarise(median_ill = median(illnesses, na.rm = TRUE), .groups = "drop") |>
  ggplot(aes(year, median_ill, colour = water_type)) +
  geom_point(alpha = 0.6) +
  geom_smooth(se = FALSE, method = "loess", span = 0.8) +
  scale_y_log10() +
  labs(x = "Year", y = "Median number ill (log10)", colour = "Water type",
       title = "Median illnesses per outbreak over time")
```

![](waterborne_analysis_files/figure-html/trend-2.png)

Code

``` r

peak_year <- primary_df |> count(year) |> slice_max(n, n = 1, with_ties = FALSE)
```

The most outbreaks in a single year were reported in **1980** (47
outbreaks). Because the number of reports changes over time, I include
year as a covariate in the adjusted regression below.

### Illnesses by water type

The boxplot compares the whole distribution of illnesses across water
types. The y-axis is on a log scale, and outbreaks with zero illnesses
cannot be shown on it.

Code

``` r

primary_df |>
  filter(!is.na(illnesses), illnesses > 0) |>
  ggplot(aes(water_type, illnesses, fill = water_type)) +
  geom_boxplot(show.legend = FALSE, outlier.alpha = 0.4) +
  scale_y_log10() +
  labs(x = NULL, y = "Number ill (log10 scale)",
       title = "Illnesses per outbreak by water system type")
```

![](waterborne_analysis_files/figure-html/boxplot-1.png)

Each box shows the middle 50% of outbreaks and the line inside is the
median. Boxes that sit higher indicate larger typical outbreaks, and the
many points above the whiskers show that every water type has some very
large outbreaks. The overlap between boxes suggests that differences
between types are modest compared to the spread within each type, which
the regression tests formally.

## Step 4. Regression of illnesses on water type

Because `illnesses` is a right-skewed count, I fit three models, all
with Community as the reference group:

1.  a **negative binomial** model with only water type (unadjusted);
2.  a **log-linear** model for `log(illnesses)` (outbreaks with zero
    illnesses are dropped here because their log is undefined);
3.  a **negative binomial** model adjusted for Census region and
    calendar year (in decades since 2000).

Code

``` r

model_df <- primary_df |> filter(!is.na(illnesses))

# (1) Negative binomial: unadjusted
nb1 <- glm.nb(illnesses ~ water_type, data = model_df)

# (2) Log-linear model
lm_log <- lm(log(illnesses) ~ water_type, data = filter(model_df, illnesses > 0))

# (3) Region- and time-adjusted negative binomial (records with a mapped region)
adj_df <- model_df |> filter(!is.na(region))
nb2 <- glm.nb(illnesses ~ water_type + region + I((year - 2000) / 10), data = adj_df)

tidy_irr <- function(m) {
  tidy(m, conf.int = TRUE, exponentiate = TRUE) |>
    mutate(across(where(is.numeric), \(x) round(x, 3)))
}

irr_text <- function(m, lvl) {
  r <- tidy(m, conf.int = TRUE, exponentiate = TRUE) |>
    filter(term == paste0("water_type", lvl))
  sprintf("%.2f (95%% CI %.2f to %.2f)", r$estimate, r$conf.low, r$conf.high)
}
dir_text <- function(m, lvl) {
  r <- tidy(m) |> filter(term == paste0("water_type", lvl))
  if (r$p.value >= 0.05) "not clearly different from"
  else if (r$estimate > 0) "significantly higher than"
  else "significantly lower than"
}
```

For the negative binomial model, exponentiated coefficients are **ratios
of mean illnesses** relative to Community systems: a value of 1 means no
difference, above 1 means larger outbreaks. For the log-linear model
they are ratios of geometric means.

Code

``` r

tidy_irr(nb1) |> kable(caption = "Negative binomial (unadjusted): ratio of mean illnesses vs. Community")
```

| term | estimate | std.error | statistic | p.value | conf.low | conf.high |
|:---|---:|---:|---:|---:|---:|---:|
| (Intercept) | 772.307 | 0.077 | 86.712 | 0 | 666.980 | 901.035 |
| water_typeIndividual/Private | 0.026 | 0.205 | -17.782 | 0 | 0.018 | 0.040 |
| water_typeNon-community public | 0.046 | 0.394 | -7.809 | 0 | 0.023 | 0.111 |
| water_typeOther | 0.184 | 0.131 | -12.939 | 0 | 0.143 | 0.239 |

Negative binomial (unadjusted): ratio of mean illnesses vs. Community
{.table .caption-top style="width:100%;"}

In the unadjusted model, compared with Community systems, the mean
number ill is **significantly lower than** for Individual/Private
systems (ratio 0.03 (95% CI 0.02 to 0.04)), **significantly lower than**
for Non-community public systems (ratio 0.05 (95% CI 0.02 to 0.11)), and
**significantly lower than** for Other systems (ratio 0.18 (95% CI 0.14
to 0.24)).

Code

``` r

tidy_irr(nb2) |> kable(caption = "Negative binomial adjusted for region and year")
```

| term | estimate | std.error | statistic | p.value | conf.low | conf.high |
|:---|---:|---:|---:|---:|---:|---:|
| (Intercept) | 945.044 | 0.123 | 55.783 | 0.000 | 756.346 | 1199.273 |
| water_typeIndividual/Private | 0.488 | 0.182 | -3.947 | 0.000 | 0.325 | 0.746 |
| water_typeNon-community public | 0.783 | 0.352 | -0.696 | 0.487 | 0.408 | 1.707 |
| water_typeOther | 0.521 | 0.131 | -4.981 | 0.000 | 0.399 | 0.683 |
| regionNortheast | 0.072 | 0.154 | -17.094 | 0.000 | 0.051 | 0.101 |
| regionSouth | 0.104 | 0.151 | -14.982 | 0.000 | 0.076 | 0.144 |
| regionWest | 0.085 | 0.164 | -15.009 | 0.000 | 0.061 | 0.118 |
| I((year - 2000)/10) | 0.406 | 0.037 | -24.364 | 0.000 | 0.369 | 0.446 |

Negative binomial adjusted for region and year {.table .caption-top
style="width:100%;"}

After adjusting for region and year, the ratios are: Individual/Private
0.49 (95% CI 0.33 to 0.75), Non-community public 0.78 (95% CI 0.41 to
1.71), and Other 0.52 (95% CI 0.40 to 0.68). Comparing these with the
unadjusted ratios shows how much of the crude difference is explained by
where and when outbreaks occurred. The adjusted model uses 1162
outbreaks, because 13 records without a Census region are dropped.

Code

``` r

tidy_irr(lm_log) |> kable(caption = "Log-linear model: ratio of geometric mean illnesses vs. Community")
```

| term | estimate | std.error | statistic | p.value | conf.low | conf.high |
|:---|---:|---:|---:|---:|---:|---:|
| (Intercept) | 13.797 | 0.067 | 39.124 | 0.000 | 12.096 | 15.738 |
| water_typeIndividual/Private | 0.535 | 0.178 | -3.505 | 0.000 | 0.377 | 0.759 |
| water_typeNon-community public | 1.036 | 0.343 | 0.103 | 0.918 | 0.528 | 2.032 |
| water_typeOther | 3.222 | 0.114 | 10.224 | 0.000 | 2.574 | 4.033 |

Log-linear model: ratio of geometric mean illnesses vs. Community
{.table .caption-top style="width:100%;"}

The log-linear model gives a second view that is less affected by the
very large outbreaks. Its ratios for Individual/Private (0.54 (95% CI
0.38 to 0.76)), Non-community public (1.04 (95% CI 0.53 to 2.03)) and
Other (3.22 (95% CI 2.57 to 4.03)) describe the typical outbreak rather
than the mean.

### Model diagnostics

The chunk below prints the negative binomial dispersion parameter and
AIC, and draws the standard residual plots for the log-linear model.

Code

``` r

cat("NB theta (unadjusted):", round(nb1$theta, 3), "\n")
```

    NB theta (unadjusted): 0.25 

Code

``` r

AIC(nb1)
```

    [1] 12981.61

Code

``` r

par(mfrow = c(1, 2))
plot(lm_log, which = 1:2)
```

![](waterborne_analysis_files/figure-html/diag-1.png)

A small theta (0.25) confirms strong overdispersion, so the negative
binomial is more appropriate than a Poisson model. In the residual
plots, I look for a roughly flat residual line (left) and points close
to the diagonal (right). Departures in the tails are expected given the
very large outbreaks.

### Coefficient plot

To compare the estimates at a glance, the plot below shows the ratios
and confidence intervals from the unadjusted and adjusted negative
binomial models. The dashed line at 1 marks “no difference from
Community systems”.

Code

``` r

bind_rows(
  tidy(nb1, conf.int = TRUE, exponentiate = TRUE) |> mutate(model = "Unadjusted"),
  tidy(nb2, conf.int = TRUE, exponentiate = TRUE) |> mutate(model = "Adjusted")
) |>
  filter(str_detect(term, "water_type")) |>
  mutate(term = str_remove(term, "water_type")) |>
  ggplot(aes(estimate, term, colour = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high),
                  position = position_dodge(width = 0.5)) +
  scale_x_log10() +
  labs(x = "Ratio of mean illnesses vs. Community (log scale)", y = NULL,
       title = "Association between water type and illnesses per outbreak")
```

![](waterborne_analysis_files/figure-html/coefplot-1.png)

Intervals that do not cross the dashed line indicate a difference from
Community systems that is unlikely to be due to chance alone. Wide
intervals, especially for the smaller groups, show that these estimates
are less precise.

### Sensitivity analysis

Finally, I repeat the unadjusted negative binomial model with “Unknown”
as its own level and multi-type records included in “Other”. If the
conclusions stay the same, they do not depend on how I handled the
uncertain records.

Code

``` r

nb_sens <- glm.nb(illnesses ~ water_type, data = filter(sens_df, !is.na(illnesses)))
tidy_irr(nb_sens) |> kable(caption = "Sensitivity analysis: negative binomial")
```

| term | estimate | std.error | statistic | p.value | conf.low | conf.high |
|:---|---:|---:|---:|---:|---:|---:|
| (Intercept) | 772.307 | 0.076 | 88.036 | 0 | 668.417 | 898.894 |
| water_typeIndividual/Private | 0.026 | 0.202 | -18.050 | 0 | 0.018 | 0.040 |
| water_typeNon-community public | 0.046 | 0.388 | -7.928 | 0 | 0.023 | 0.109 |
| water_typeOther | 0.201 | 0.127 | -12.641 | 0 | 0.157 | 0.259 |
| water_typeUnknown | 0.011 | 0.263 | -17.095 | 0 | 0.007 | 0.019 |

Sensitivity analysis: negative binomial {.table .caption-top
style="width:100%;"}

In this version, the ratios are Individual/Private 0.03 (95% CI 0.02 to
0.04), Non-community public 0.05 (95% CI 0.02 to 0.11), and Other 0.20
(95% CI 0.16 to 0.26), compared with 0.18 (95% CI 0.14 to 0.24) for
Other in the primary analysis. Similar values mean that the results are
robust to the handling of unknown and multi-type records.

## Conclusions

Among 1,175 reported drinking-water outbreaks, the number of people ill
is very right-skewed: most outbreaks are small and a few are very large.
Relative to Community water systems, outbreaks linked to
Individual/Private systems have a mean size that is significantly lower
than Community systems in the unadjusted model (ratio 0.03 (95% CI 0.02
to 0.04)), and significantly lower than Community systems after
adjusting for region and year (ratio 0.49 (95% CI 0.33 to 0.75)).
Non-community public and Other systems can be read the same way from the
tables above.

### Limitations

These are *reported* outbreaks, not all outbreaks that occurred, and
reporting practices differ by water system type, state and era. For
example, an outbreak at a private well affecting a single household may
be less likely to be detected and reported than one in a large community
system. Outbreaks with unknown or multiple water types are excluded from
the primary analysis. The associations are observational and should not
be read as causal effects of the water system type.

## Reference

Craun, Gunther F., Joan M. Brunkard, Jonathan S. Yoder, et al. 2010.
“Causes of Outbreaks Associated with Drinking Water in the United States
from 1971 to 2006.” *Clinical Microbiology Reviews* (United States) 23
(3): 507–28. <https://doi.org/10.1128/CMR.00077-09>.
