# Final Project Proposal

**To:** BST260 Teaching Team, Fall 2026 **From:** Qinyu57
**Repository:** `https://github.com/Qinyu57/finalproject` **Site:**
`https://Qinyu57.github.io/finalproject`

## Vignette 1: CDC waterborne disease outbreaks (`waterborne`)

**Research question:** Motivated by ([Craun et al.
2010](#ref-craun_causes_2010)), I want to explore how does the type of
water system involved in a drinking-water outbreak (community
vs. individual/private vs. other) relate to the number of people who
become ill per outbreak.

| Element | Plan |
|----|----|
| **Unit of analysis** | One reported outbreak (one record). |
| **Population** | The dataset contains 66,713 CDC enteric disease outbreak records from 1971 onward, covering all transmission modes (`primary_mode`: person-to-person, food, water, etc.). I restrict to `primary_mode == "Water"` (N = 3,106), then to outbreaks whose `water_exposure` is exactly “Drinking water” (N = 1,256; 30 more records list drinking water together with another exposure and are excluded). These are *reported* outbreaks, not all outbreaks that occurred. |
| **Exposure** | `water_type`, a categorical factor with “Community” as the reference. Levels: Community (680), Individual/Private (112), Non-community public systems (Transient and Non-Transient, 27), and Other (CDC “Other” 339, plus Commercially-Bottled and Bulk Water Purchase, 17). |
| **Missing responses** | Within drinking-water outbreaks, `water_type` is almost complete (1 NA). Records coded “Unknown” (63) or with multiple types separated by “;” (17) are excluded from the primary analysis, giving **N = 1,175**. A sensitivity analysis keeps “Unknown” as its own level and assigns multi-type records to “Other”. Records whose `state` cannot be mapped to a Census region (for example, multistate outbreaks or territories) are reported and excluded from region-adjusted models. |
| **Outcome** | `illnesses`, the number of people ill (stored as text, converted to numeric). It is **continuous** (a right-skewed count), analyzed on the log scale or with negative binomial regression. |

**Analysis steps**

1.  Convert the raw list of text records (fields vary by record) into a
    tidy data frame with correct types, and create a `Date` variable
    from `year` and `month`.
2.  Run descriptive statistics: outbreaks by water type, year and
    region, and the distribution of illnesses.
3.  Visualize with time trends, boxplots of illnesses (log scale) by
    water type.
4.  Fit a regression of illnesses on water type.

------------------------------------------------------------------------

## Vignette 2: CDC firearm mortality (`cdcfiremort`)

**Research question:** How does US Census region relate to the
state-level firearm death rate? This is motivated by ([Degli Esposti et
al. 2022](#ref-degli_esposti_county-level_2022)).

| Element | Plan |
|----|----|
| **Unit of analysis** | State-year. |
| **Population** | 50 states and DC (`Location`) in 12 years: 2005 and 2014–2024 (the years 2006–2013 are not in the data). This gives 612 state-year rows and no national summary row. |
| **Exposure** | Census region (Northeast, Midwest, South, West), derived from `Location` with `state.name` and `state.region`. DC is assigned to South. It is a categorical factor with Northeast as the reference. |
| **Missing responses** | `Death.Rate` and `Deaths.` have no missing values in the raw data. Any `Location` that cannot be matched to a region will be flagged and reported. |
| **Outcome** | `Death.Rate`, the annual firearm death rate per 100,000 (likely age-adjusted, to be confirmed from the source documentation). It is **continuous**, analyzed on the log scale. |

**Analysis steps**

1.  Document data provenance and compute descriptive statistics: rates
    by region and year.
2.  Visualize with boxplots of rates by region.
3.  Fit a regression of log `Death.Rate` on region and year, with
    state-clustered standard errors.
4.  Run sensitivity analyses: population weighting, and excluding 2005
    (the only year before 2014).

------------------------------------------------------------------------

I used Claude to help me figure out the data structure for both
datasets, as well as polishing the lauguages used in the proposal.

## References

Craun, Gunther F., Joan M. Brunkard, Jonathan S. Yoder, et al. 2010.
“Causes of Outbreaks Associated with Drinking Water in the United States
from 1971 to 2006.” *Clinical Microbiology Reviews* (United States) 23
(3): 507–28. <https://doi.org/10.1128/CMR.00077-09>.

Degli Esposti, Michelle, Jason Gravel, Elinore J. Kaufman, M. Kit
Delgado, Therese S. Richmond, and Douglas J. Wiebe. 2022. “County-Level
Variation in Changes in Firearm Mortality Rates Across the US, 1989 to
1993 Vs 2015 to 2019.” *JAMA Network Open* (United States) 5 (6):
e2215557. <https://doi.org/10.1001/jamanetworkopen.2022.15557>.
