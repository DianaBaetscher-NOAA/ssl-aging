checking-resampled-indivs
================
diana baetscher
2026-09-25

Looking at the 9 samples that were sequenced 2x in the first sequencing
batch and evaluating their ages based on the clock…

``` r
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.2.1     ✔ readr     2.2.0
    ## ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ## ✔ ggplot2   4.0.4     ✔ tibble    3.3.1
    ## ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
    ## ✔ purrr     1.2.2     
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
# here are the results used for the final clock
# that includes 86 samples (duplicates removed)
cpg_df1 <- read_csv('../data/Data_3_CpG_scores_dr.csv')
```

    ## Rows: 86 Columns: 31
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr  (2): Location1, Sex
    ## dbl (29): Age, HCN1_21_ratio, HCN1_24_ratio, HOXB9_44_ratio, HOXB9_47_ratio,...
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
# the original file with all 95 is this one
cpg_df95 <- read_csv("../Simon_SSL_bioinformatics_July2026/Data_3_CpG_scores.csv")
```

    ## Rows: 95 Columns: 30
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr  (1): Sex
    ## dbl (29): Age, HCN1_21_ratio, HCN1_24_ratio, HOXB9_44_ratio, HOXB9_47_ratio,...
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
# these are the nine duplicates that were removed
cpg_df95 %>%
  anti_join(cpg_df1)
```

    ## Joining with `by = join_by(Age, Sex, HCN1_21_ratio, HCN1_24_ratio,
    ## HOXB9_44_ratio, HOXB9_47_ratio, HOXB9_58_ratio, HOXB9_60_ratio, HSPA2_34_ratio,
    ## HSPA2_41_ratio, HSPA2_60_ratio, HSPA2_74_ratio, IGF2BP3_36_ratio,
    ## IGF2BP3_51_ratio, IGF2BP3_58_ratio, MDGA2_40_ratio, MDGA2_43_ratio,
    ## MDGA2_45_ratio, MDGA2_58_ratio, MDGA2_73_ratio, OTP_62_ratio, OTP_73_ratio,
    ## PBX3_62_ratio, POU4F1_71_ratio, SLC12A5_54_ratio, SLC12A5_59_ratio,
    ## SLC12A5_61_ratio, SLC12A5_64_ratio, SLC12A5_86_ratio, SLC12A5_93_ratio)`

    ## # A tibble: 9 × 30
    ##     Age Sex   HCN1_21_ratio HCN1_24_ratio HOXB9_44_ratio HOXB9_47_ratio
    ##   <dbl> <chr>         <dbl>         <dbl>          <dbl>          <dbl>
    ## 1  11.1 F            0.0301        0.0357         0.0791          0.341
    ## 2  17.1 F            0.0252        0.0197         0.0692          0.213
    ## 3  15.1 F            0.0297        0.0253         0.0583          0.205
    ## 4  11.3 F            0.0273        0.0367         0.0680          0.197
    ## 5  15.1 M            0.0292        0.0295         0.0912          0.250
    ## 6  16   M            0.0251        0.0302         0.110           0.348
    ## 7   5.9 M            0.0198        0.0232         0.0427          0.247
    ## 8  16   M            0.0364        0.0343         0.149           0.343
    ## 9   7   F            0.0230        0.0318         0.0687          0.264
    ## # ℹ 24 more variables: HOXB9_58_ratio <dbl>, HOXB9_60_ratio <dbl>,
    ## #   HSPA2_34_ratio <dbl>, HSPA2_41_ratio <dbl>, HSPA2_60_ratio <dbl>,
    ## #   HSPA2_74_ratio <dbl>, IGF2BP3_36_ratio <dbl>, IGF2BP3_51_ratio <dbl>,
    ## #   IGF2BP3_58_ratio <dbl>, MDGA2_40_ratio <dbl>, MDGA2_43_ratio <dbl>,
    ## #   MDGA2_45_ratio <dbl>, MDGA2_58_ratio <dbl>, MDGA2_73_ratio <dbl>,
    ## #   OTP_62_ratio <dbl>, OTP_73_ratio <dbl>, PBX3_62_ratio <dbl>,
    ## #   POU4F1_71_ratio <dbl>, SLC12A5_54_ratio <dbl>, SLC12A5_59_ratio <dbl>, …

But I need to get the unique identifier so that I can figure out the age
of the duplicate sample for each animal:

``` r
meta_w_dups <- read_csv("../data/Ejubatus_sample_metadata.csv") %>%
  separate(AlternateID, into = c("id", "animal"), remove = F)
```

    ## Rows: 95 Columns: 18
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr (12): AlternateID, Note, CommonName, DonatingLab, StateCountry, DPS, Equ...
    ## dbl  (6): ABLG, CollectionYear, CollectionMonth, CollectionDay, AgeYRS, Extr...
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

    ## Warning: Expected 2 pieces. Additional pieces discarded in 13 rows [8, 13, 14, 19, 35,
    ## 41, 47, 48, 66, 78, 79, 80, 82].

``` r
# 9 duplicates should be removed.
ids_to_test <- meta_w_dups %>%
  filter(str_detect(Note, "duplicate")) %>%
  select(animal) %>%
  left_join(., meta_w_dups, by = "animal") %>%
  arrange(animal) %>%
  unique() %>%
  select(animal, AgeYRS, Sex) %>%
  mutate(rank = row_number(AgeYRS), .by = animal) %>%
  pivot_wider(names_from = rank, values_from = AgeYRS) %>%
  mutate(age_diff = `2`-`1`) %>%
  filter(age_diff > 1.5) %>%
  select(animal)
```

    ## Warning in left_join(., meta_w_dups, by = "animal"): Detected an unexpected many-to-many relationship between `x` and `y`.
    ## ℹ Row 1 of `x` matches multiple rows in `y`.
    ## ℹ Row 37 of `y` matches multiple rows in `x`.
    ## ℹ If a many-to-many relationship is expected, set `relationship =
    ##   "many-to-many"` to silence this warning.

``` r
ids_to_test
```

    ## # A tibble: 5 × 1
    ##   animal
    ##   <chr> 
    ## 1 W348  
    ## 2 X240  
    ## 3 X350  
    ## 4 X429  
    ## 5 X438

Most of these resampled individuals are within 1 year (which is less
than the expected error).

I’ll do a quick trial with one or two individuals that are separated by
3 years (if I can figure out what line they are on in the CpG ratio
output).

``` r
# model coefficients
cpg_sites <- readxl::read_xlsx("~/Documents/Manuscripts/SSLepigeneticClock/SSL_epigenetic_clock_manuscript_tables.xlsx", sheet = "Model_coefficients")
```

``` r
# test_data <- cpg_df95 %>%
#   filter(Sex == "F" & Age == "11.1") %>%
#   pivot_longer(3:length(cpg_df95), names_to = "cpg", values_to = "beta") %>%
#   mutate(`CpG site` = str_replace(cpg, "_ratio", ""))
#   
# cpg_sites %>%
#   left_join(., test_data) %>%
#   mutate(tmp = ifelse(is.na(beta), `Model coefficient`,`Model coefficient`*beta)) %>%
#   summarise(est_age = sum(tmp, na.rm = TRUE)) %>%
#   mutate(age = 11.1, age_diff = )
```

``` r
resamples_to_test <- meta_w_dups %>%
  filter(str_detect(Note, "duplicate")) %>%
  select(animal) %>%
  left_join(., meta_w_dups, by = "animal") %>%
  arrange(animal) %>%
  unique() %>%
  select(animal, AgeYRS, Sex, Note) %>%
  #inner_join(ids_to_test) %>%
  filter(!is.na(Note))
```

    ## Warning in left_join(., meta_w_dups, by = "animal"): Detected an unexpected many-to-many relationship between `x` and `y`.
    ## ℹ Row 1 of `x` matches multiple rows in `y`.
    ## ℹ Row 37 of `y` matches multiple rows in `x`.
    ## ℹ If a many-to-many relationship is expected, set `relationship =
    ##   "many-to-many"` to silence this warning.

The major question is, what’s the order of the data in
`Data_3_CpG_scores.csv`?

Looks like the samples are in the order from the metadata Go ahead and
grab metadata and bind it to the CpG beta ratios

``` r
cpg_data_w_ids <- meta_w_dups %>%
  select(animal, AgeYRS) %>%
  bind_cols(., cpg_df95) %>%
  #filter(AgeYRS != Age) # these all match. Adding confidence.
  select(-AgeYRS)

# just the animals of interest to test
beta_values_for_resampled <- cpg_data_w_ids %>%
  inner_join(., resamples_to_test, by = c("animal", "Sex", "Age" = "AgeYRS")) %>%
  select(-Note) %>%
  pivot_longer(4:length(cpg_data_w_ids), names_to = "CpG site", values_to = "beta") %>%
  mutate(`CpG site` = str_replace(`CpG site`, "_ratio", "")) %>%
  inner_join(., cpg_sites) %>% 
# now add on the model coefficients
  mutate(tmp = `Model coefficient`*beta) %>%
  group_by(animal, Age) %>%
  summarise(est_age = sum(tmp, na.rm = TRUE)-9.529106) %>% # tack on y-intercept here
  mutate(age_diff = est_age-Age)
```

    ## Joining with `by = join_by(`CpG site`)`
    ## `summarise()` has regrouped the output.

``` r
beta_values_for_resampled %>%
  left_join(., cpg_data_w_ids) %>%
  ggplot(aes(x = Age, y = est_age, color = Sex)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, color = "gray", linetype = "dashed") +
  theme_bw() +
  theme(
    axis.title = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),        # Shrink labels font
    legend.key.size = unit(0.4, "cm")            # Shrink key boxes (width & height)
  ) +
  labs(
    y = "Estimated age",
    x = "Chronological age"
  ) +
  scale_y_continuous(limits = c(0,20), expand = c(0,0)) +
  scale_x_continuous(limits = c(0,20), expand = c(0,0))
```

    ## Joining with `by = join_by(animal, Age)`

![](checking-resampled-indivs_files/figure-gfm/get-sample-order-from-metadata-and-estimate-age-from-model-1.png)<!-- -->

``` r
ggsave("outputs/hold_out_samples.png", width = 3.5, height = 2.5)
```

``` r
beta_values_for_resampled %>%
  filter(Age >9.9 & Age < 16) %>%
  ungroup() %>%
  summarise(mean(abs(age_diff)))
```

    ## # A tibble: 1 × 1
    ##   `mean(abs(age_diff))`
    ##                   <dbl>
    ## 1                 0.705
