SSL-clock-both-batches
================
diana baetscher
2026-07-21

## data analysis used for the final clock in the mansucript.

Finally getting around to combining data from sequencing batch 1 (2025,
which was used for the NPRB final report) and sequencing batch 2 (2026,
which was initiated by Jamie and Linnea to look at data from remaining
SSL samples).

Jamie formatted the output from batch 2 that Simon sent via email so
that it matches the input for batch 1. For samples with age information
and not too many missing loci, we’ll add those to the clock model. Then,
we can use the samples without age info as test cases for age
assignment.

Initially, I’m following the code in the
`SSL_clock_analysis_1_Regression...Rmd`

``` r
library(ggplot2)
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.2.1     ✔ readr     2.2.0
    ## ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ## ✔ lubridate 1.9.5     ✔ tibble    3.3.1
    ## ✔ purrr     1.2.2     ✔ tidyr     1.3.2
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(readxl)
```

``` r
# There were issues with duplicates in the initial sequencing batch and we don't want to duplicate samples in the clock. 
# This is the metadata sheet Kelly Hastings sent me on August 26, 2025 with duplicates marked.

meta_w_dups <- read_csv("../data/Ejubatus_sample_metadata.csv")
```

    ## Rows: 95 Columns: 18
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr (12): AlternateID, Note, CommonName, DonatingLab, StateCountry, DPS, Equ...
    ## dbl  (6): ABLG, CollectionYear, CollectionMonth, CollectionDay, AgeYRS, Extr...
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
meta_w_dups %>%
  filter(is.na(Note))
```

    ## # A tibble: 80 × 18
    ##     ABLG AlternateID Note  CommonName DonatingLab CollectionYear CollectionMonth
    ##    <dbl> <chr>       <chr> <chr>      <chr>                <dbl>           <dbl>
    ##  1 37160 BD001;F509  <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  2 37161 BD002;120F  <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  3 37162 BD003;F1086 <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  4 37163 BD004;F1048 <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  5 37164 BD005;F517  <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  6 37165 BD006;152F  <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  7 37166 BD007;F3063 <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  8 37167 BD008;F728@ <NA>  Steller S… ADFG-Kelly…           2018               7
    ##  9 37168 BD009;F463  <NA>  Steller S… ADFG-Kelly…           2018               7
    ## 10 37169 BD010;F1144 <NA>  Steller S… ADFG-Kelly…           2018               7
    ## # ℹ 70 more rows
    ## # ℹ 11 more variables: CollectionDay <dbl>, StateCountry <chr>, DPS <chr>,
    ## #   Equipment_Gear <chr>, AgeYRS <dbl>, Sex <chr>, Preservation <chr>,
    ## #   ExtractionDate <dbl>, ExtractionMethod <chr>, ExtractionPlate <chr>,
    ## #   ExtractionWell <chr>

The Alternate IDs are unique, but presumably Kelly had some other way to
track the duplicates. It also looks like there are data for 86 samples
that gets read into the `Data_3_CpG_scores_dr.csv` file, suggesting that
she did remove the duplicates.

Ultimately, there are 80 samples that should be included in the clock
from the first batch - excluding duplicates and samples with missing
data.

Looks like the data output from both batches excludes all duplicates.
Great.

177 unique samples across both batches prior to quality-filtering.

``` r
cpg_sites <- read_csv("outputs/final_CpG_sites.csv")
```

    ## Rows: 10 Columns: 2
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr (1): CpG_site
    ## dbl (1): Age correlation
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
cpg_sites %>%
  arrange(desc(`Age correlation`))
```

    ## # A tibble: 10 × 2
    ##    CpG_site   `Age correlation`
    ##    <chr>                  <dbl>
    ##  1 MDGA2_58               0.730
    ##  2 MDGA2_73               0.697
    ##  3 HSPA2_41               0.687
    ##  4 SLC12A5_61             0.679
    ##  5 SLC12A5_64             0.673
    ##  6 SLC12A5_93             0.652
    ##  7 OTP_62                 0.648
    ##  8 SLC12A5_54             0.593
    ##  9 HSPA2_60               0.570
    ## 10 MDGA2_40               0.558

``` r
# batch 1
# data frame with duplicate individuals removed
df1 <- read_csv('../data/Data_3_CpG_scores_dr.csv')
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
# batch 2
# included 91 samples
# 4 extraction blanks
# and one NTC
df2 <- read_xlsx("../data/ssl-age_metadata_batch2_scores.xlsx") %>%
  mutate(Age = as.numeric(Age)) %>%
  mutate(across(4:25, as.numeric)) %>%
  filter(Location1 != "NA") # remove controls
```

    ## Warning: There was 1 warning in `mutate()`.
    ## ℹ In argument: `Age = as.numeric(Age)`.
    ## Caused by warning:
    ## ! NAs introduced by coercion

``` r
df2 %>%
  filter(!is.na(Age)) %>%
  filter(if_any(everything(), ~ . == "NaN"))
```

    ## # A tibble: 71 × 25
    ##      Age Location1   Sex   HSPA2_22_ratio HSPA2_25_ratio HSPA2_34_ratio
    ##    <dbl> <chr>       <chr>          <dbl>          <dbl>          <dbl>
    ##  1  12.6 Western DPS M            NaN           NaN             NaN    
    ##  2   1.4 Western DPS F              0.156         0.113           0.157
    ##  3   0.9 Western DPS M              0.264         0.133           0.185
    ##  4   0.9 Western DPS M              0.164         0.112           0.182
    ##  5   0.9 Western DPS M              0.204         0.0800          0.139
    ##  6   1.9 Western DPS M              0.207         0.136           0.204
    ##  7   0.9 Western DPS F              0.158         0.112           0.139
    ##  8   1   Eastern DPS M              0.218         0.145           0.177
    ##  9   1   Eastern DPS M              0.164         0.0966          0.163
    ## 10   1.4 Western DPS M              0.160         0.118           0.179
    ## # ℹ 61 more rows
    ## # ℹ 19 more variables: HSPA2_41_ratio <dbl>, HSPA2_60_ratio <dbl>,
    ## #   HSPA2_74_ratio <dbl>, MDGA2_34_ratio <dbl>, MDGA2_40_ratio <dbl>,
    ## #   MDGA2_43_ratio <dbl>, MDGA2_45_ratio <dbl>, MDGA2_58_ratio <dbl>,
    ## #   MDGA2_73_ratio <dbl>, OTP_62_ratio <dbl>, OTP_73_ratio <dbl>,
    ## #   OTP_82_ratio <dbl>, SLC12A5_54_ratio <dbl>, SLC12A5_59_ratio <dbl>,
    ## #   SLC12A5_61_ratio <dbl>, SLC12A5_64_ratio <dbl>, SLC12A5_79_ratio <dbl>, …

``` r
# combine dataframes
df <- df1 %>%
  bind_rows(df2)
```

177 samples across both batches

``` r
df <- df %>%
  filter(Age != "NA")
```

157 animals with age information (20 without age information)

``` r
df
```

    ## # A tibble: 157 × 36
    ##      Age Location1   Sex   HCN1_21_ratio HCN1_24_ratio HOXB9_44_ratio
    ##    <dbl> <chr>       <chr>         <dbl>         <dbl>          <dbl>
    ##  1  24.1 Eastern DPS F            0.0379        0.0313          0.184
    ##  2  14.1 Eastern DPS F            0.0328        0.0308          0.110
    ##  3  17.1 Eastern DPS F            0.0241        0.0281          0.128
    ##  4  17.1 Eastern DPS F            0.0282        0.0334          0.140
    ##  5  24.1 Eastern DPS F            0.0372        0.0389          0.153
    ##  6  14.1 Eastern DPS F            0.0270        0.0479          0.112
    ##  7  15.1 Eastern DPS F            0.0302        0.0372          0.124
    ##  8  23.1 Eastern DPS F            0.0412        0.0434          0.110
    ##  9  24.1 Eastern DPS F            0.0355        0.0459          0.153
    ## 10  17.1 Eastern DPS F            0.0315        0.0443          0.140
    ## # ℹ 147 more rows
    ## # ℹ 30 more variables: HOXB9_47_ratio <dbl>, HOXB9_58_ratio <dbl>,
    ## #   HOXB9_60_ratio <dbl>, HSPA2_34_ratio <dbl>, HSPA2_41_ratio <dbl>,
    ## #   HSPA2_60_ratio <dbl>, HSPA2_74_ratio <dbl>, IGF2BP3_36_ratio <dbl>,
    ## #   IGF2BP3_51_ratio <dbl>, IGF2BP3_58_ratio <dbl>, MDGA2_40_ratio <dbl>,
    ## #   MDGA2_43_ratio <dbl>, MDGA2_45_ratio <dbl>, MDGA2_58_ratio <dbl>,
    ## #   MDGA2_73_ratio <dbl>, OTP_62_ratio <dbl>, OTP_73_ratio <dbl>, …

Run code from previous clock regression

``` r
df <- df[, c(1:3,11,12,17,20,21,22,26,28,29,31)] # NOTE: because of how this is coded, we're dependent on the order of the CpG sites in the data frame.

#Remove rows that had any Nan
df <- na.omit(df)
#Remove column 'Sex' - number 2
#df <- subset(df, select = -c(2:3))
#Remove the outlier - necropsied male
df <- df[-66,]


#Data in vectors
Age=df$Age
C1=df$MDGA2_58_ratio
C2=df$HSPA2_41_ratio
C3=df$MDGA2_73_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$OTP_62_ratio
C7=df$SLC12A5_54_ratio
C8=df$HSPA2_60_ratio
C9=df$MDGA2_40_ratio
#C10=df$HSPA2_34_ratio  #Removed from clock
#C11=df$HCN1_24_ratio.  #Removed from clock
#C12=df$SLC12A5_59_ratio #Removed from clock
C13=df$SLC12A5_93_ratio
```

``` r
#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C13)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)
summary(modelp)
```

    ## 
    ## Call:
    ## lm(formula = predictions ~ Age)
    ## 
    ## Residuals:
    ##     Min      1Q  Median      3Q     Max 
    ## -7.8404 -1.4771 -0.1929  1.7204  5.0735 
    ## 
    ## Coefficients:
    ##             Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)  1.46571    0.40445   3.624 0.000425 ***
    ## Age          0.86120    0.03143  27.400  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 2.563 on 121 degrees of freedom
    ## Multiple R-squared:  0.8612, Adjusted R-squared:  0.8601 
    ## F-statistic: 750.8 on 1 and 121 DF,  p-value: < 2.2e-16

``` r
coeff=summary(modelp)$coefficients
yInt=coeff[1,1]
yIntP=coeff[1,4]
R2=summary(modelp)$adj.r.squared

# coefficients of the original model
coef(modelM) %>%
  as_data_frame()
```

    ## Warning: `as_data_frame()` was deprecated in tibble 2.0.0.
    ## ℹ Please use `as_tibble()` (with slightly different semantics) to convert to a
    ##   tibble, or `as.data.frame()` to convert to a data frame.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## # A tibble: 11 × 1
    ##     value
    ##     <dbl>
    ##  1  -9.53
    ##  2  47.3 
    ##  3  20.1 
    ##  4  74.4 
    ##  5  16.6 
    ##  6  12.6 
    ##  7  36.6 
    ##  8  54.0 
    ##  9   5.67
    ## 10 -33.8 
    ## 11 -15.8

``` r
#Plotting for multiple linear regression
# can remove the sex information if desired.
pdata<-data.frame(Age,predictions) %>%
  bind_cols(., df)
```

    ## New names:
    ## • `Age` -> `Age...1`
    ## • `Age` -> `Age...3`

``` r
#plot1 <- ggplot(pdata, aes(y = predictions, x = `Age...1`, color = Sex, shape = Sex)) + 
plot1 <- ggplot(pdata, aes(y = predictions, x = `Age...1`)) + 
  geom_smooth(method="lm")+
  geom_point() +
  theme_bw() +
  xlab('Chronological age') + 
  ylab('Predicted age') +
  xlim(0, 26) +
  ylim(0, 26) +
  theme(
    axis.title = element_text(size = 14),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 12),
    legend.position = c(0.15, 0.85)
  ) +
  scale_color_manual(values = c("darkblue", "seagreen"))

plot1 +
  annotate(
    "text",
    x = 2,
    y = 25,
    label = paste0("R² = ", round(R2, 3)),
    hjust = 0
  )
```

    ## `geom_smooth()` using formula = 'y ~ x'

    ## Warning: Removed 10 rows containing non-finite outside the scale range
    ## (`stat_smooth()`).

    ## Warning: Removed 10 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

![](ssl-clock-both-batches_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
ggsave("outputs/bothBatches_Calibration.png",  width = 5, height = 4.5)
```

    ## `geom_smooth()` using formula = 'y ~ x'

    ## Warning: Removed 10 rows containing non-finite outside the scale range
    ## (`stat_smooth()`).
    ## Removed 10 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

``` r
#Perform LOOCV to get range of predictions around regression
removeOne <- function(dat,x) {
  list=seq(1,dat)
  x=x-1
  v1=c(list[1:x])
  x=x+2
  v2=c(list[x:length(list)])
  data=c(v1,v2)
  return (data)}

scale1=yInt/max(Age)
scaling=1+(1-R2)+scale1
scaling2=1+(1-R2)

nSamples=length(Age)
predictions2 <- c(1:nSamples)
for (z in 1:nSamples)
  {
  indices=removeOne(nSamples,z)
    modelM=lm(formula=Age[indices]~C1[indices]+C2[indices]+C3[indices]+C4[indices]+C5[indices]+C6[indices]+C7[indices]+C8[indices]+C9[indices]+C13[indices])
  newdata=data.frame(C1=C1[z],C2=C2[z],C3=C3[z],C4=C4[z],C5=C5[z],C6=C6[z],C7=C7[z],C8=C8[z],C9=C9[z],C13=C13[z])
  p=predict(modelM,newdata)
  predictions2[z]=p 
  }
```

    ## Warning: 'newdata' had 1 row but variables found have 123 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 124 rows

    ## Warning in predictions2[z] <- p: number of items to replace is not a multiple
    ## of replacement length

``` r
differences <- c(1:nSamples)
for (z in 1:nSamples)
{
  diff=Age[z]-predictions2[z]
  if (diff<0){diff=diff*-1}
  differences[z]=diff
}
differences
```

    ##   [1]  0.09583498  0.46335536  3.92878849  1.90058806  0.54752276  1.27622618
    ##   [7]  1.58827905  1.16022485  4.67745747  0.58710377  0.01491386  4.92217044
    ##  [13]  0.97162897  3.17239552  6.54197188  0.59078370  2.57418045  2.74840859
    ##  [19]  1.65983626  1.13402821  1.64369251  1.92124667  3.17958371  5.00835625
    ##  [25]  2.64755264  1.42644862  2.91929000  1.30962204  3.48812005  0.30463645
    ##  [31]  2.93653860  1.89328978  1.06381915  3.39321697  1.00430943  4.96635067
    ##  [37]  4.02575524  4.28597652  1.49101658  1.34361779  4.54770981  5.16333709
    ##  [43]  1.52319410  0.73967909  1.28995397  3.53850567  0.49466782  0.76419221
    ##  [49]  4.77022991  4.19996301  2.24641216  0.73961357  0.50587839  1.18726855
    ##  [55]  6.67398245  1.15776586  0.48161660  1.54878127  4.02600945  1.67055637
    ##  [61]  0.50233150  2.90948419  3.32981778  3.77794689  6.03398963  6.63542588
    ##  [67]  1.58085283  3.30800610  0.40751638  1.46355720  0.50662946  4.82815376
    ##  [73]  3.32226463  2.48482188  2.95274702  0.46446127  2.68673946  0.81384863
    ##  [79]  3.50931302  1.88375919  0.63099019  0.09870210  2.14595289  0.56151417
    ##  [85]  3.29718484  0.71544091  1.06714433  1.07472593  0.46253199  9.66043218
    ##  [91] 10.16879901  7.47305544  1.88774848  1.44225899  2.14697510  5.86690684
    ##  [97]  3.16077484  0.90367740  8.46320079  1.28298118  1.15044581  0.18388591
    ## [103]  0.59856775  0.27920426  0.20210099  0.16698952  0.66614988  0.14802662
    ## [109]  0.85037394  0.21025994  0.63561522  0.03348401  0.34878370  2.75198382
    ## [115]  0.75031656  0.72664504  0.05014454  0.60261926  0.60798499  0.74811648
    ## [121]  1.05479906  0.52807461  0.12053770

``` r
summary(differences)
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ##  0.01491  0.61949  1.44226  2.17403  3.23838 10.16880

``` r
s = sd(differences)
t_star = qt(0.975, nSamples-1)
t.test(differences, conf.level=0.95)
```

    ## 
    ##  One Sample t-test
    ## 
    ## data:  differences
    ## t = 11.629, df = 122, p-value < 2.2e-16
    ## alternative hypothesis: true mean is not equal to 0
    ## 95 percent confidence interval:
    ##  1.803943 2.544110
    ## sample estimates:
    ## mean of x 
    ##  2.174026

``` r
x_bar = mean(differences)
mean=toString(signif(x_bar,4))
n = length(differences)
s = sd(differences)
ci_upper = x_bar + t_star*s/sqrt(n)
ci_lower = x_bar - t_star*s/sqrt(n)

for (z in 1:length(differences))
  {if (differences[z]<0){differences[z]=differences[z]*-1}
}
s = sd(differences)
t_star = qt(0.975, n-1)
LSD=signif(t_star*sqrt(2*s),4)
LSD=toString(LSD)

modelp2=lm(formula=predictions2~Age)
pred <- predict(modelp2) 
adjR2 <- summary(modelp2)$adj.r.squared

fit <- data.frame(x1=min(Age), y1=min(pred), x2=max(Age), y2=max(pred))
highL <- data.frame(x1=min(Age), y1=min(pred)+ci_lower, x2=max(Age), y2=max(pred)+ci_upper)
lowL <- data.frame(x1=min(Age), y1=min(pred)-ci_lower, x2=max(Age), y2=max(pred)-ci_upper)
```

``` r
# checking code with chatgpt to make sure it's interpretable
# and getting the same result

# -----------------------------------------
# Leave-One-Out Cross-Validation (LOOCV)
# -----------------------------------------

# Number of observations
nSamples <- length(Age)

# Store LOOCV predictions
predictions2 <- numeric(nSamples)

# LOOCV
for (z in 1:nSamples) {
  
  # Leave observation z out
  indices <- setdiff(1:nSamples, z)
  
  # Fit model without observation z
  modelM <- lm(
    Age[indices] ~ 
      C1[indices] + C2[indices] + C3[indices] + C4[indices] +
      C5[indices] + C6[indices] + C7[indices] + C8[indices] +
      C9[indices] + C13[indices]
  )
  
  # Values for the observation that was left out
  newdata <- data.frame(
    C1 = C1[z],
    C2 = C2[z],
    C3 = C3[z],
    C4 = C4[z],
    C5 = C5[z],
    C6 = C6[z],
    C7 = C7[z],
    C8 = C8[z],
    C9 = C9[z],
    C13 = C13[z]
  )
  
  # Predict the age of the left-out observation
  predictions2[z] <- predict(modelM, newdata = newdata)
}
```

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

    ## Warning: 'newdata' had 1 row but variables found have 122 rows

    ## Warning in predictions2[z] <- predict(modelM, newdata = newdata): number of
    ## items to replace is not a multiple of replacement length

``` r
# -----------------------------------------
# Prediction errors
# -----------------------------------------

# Signed prediction error
# Positive = model underpredicts age
# Negative = model overpredicts age
errors <- Age - predictions2

# Absolute prediction error
absolute_errors <- abs(errors)


# -----------------------------------------
# Model performance
# -----------------------------------------

# Mean Absolute Error
MAE <- mean(absolute_errors)

# Mean Error / bias
ME <- mean(errors)

# Root Mean Squared Error
RMSE <- sqrt(mean(errors^2))

# Summary of absolute errors
summary(absolute_errors)
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max.      NAs 
    ##  0.01491  0.63215  1.45291  2.19117  3.26778 10.16880        1

``` r
# Standard deviation of absolute errors
SD_MAE <- sd(absolute_errors)


# -----------------------------------------
# Test for systematic bias
# -----------------------------------------

bias_test <- t.test(errors, mu = 0, conf.level = 0.95)

bias_test
```

    ## 
    ##  One Sample t-test
    ## 
    ## data:  errors
    ## t = -0.049837, df = 121, p-value = 0.9603
    ## alternative hypothesis: true mean is not equal to 0
    ## 95 percent confidence interval:
    ##  -0.5554837  0.5282039
    ## sample estimates:
    ##   mean of x 
    ## -0.01363988

``` r
# -----------------------------------------
# Predicted vs. actual age
# -----------------------------------------

modelp2 <- lm(predictions2 ~ Age)

summary(modelp2)
```

    ## 
    ## Call:
    ## lm(formula = predictions2 ~ Age)
    ## 
    ## Residuals:
    ##     Min      1Q  Median      3Q     Max 
    ## -8.7155 -1.6274 -0.2294  1.7937  5.7091 
    ## 
    ## Coefficients:
    ##             Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)  1.61859    0.44639   3.626 0.000424 ***
    ## Age          0.84640    0.03505  24.147  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 2.818 on 120 degrees of freedom
    ##   (1 observation deleted due to missingness)
    ## Multiple R-squared:  0.8293, Adjusted R-squared:  0.8279 
    ## F-statistic: 583.1 on 1 and 120 DF,  p-value: < 2.2e-16

``` r
R2 <- summary(modelp2)$r.squared
adjR2 <- summary(modelp2)$adj.r.squared

# Slope and intercept
intercept <- coef(modelp2)[1]
slope <- coef(modelp2)[2]


# -----------------------------------------
# Print key results
# -----------------------------------------

cat("LOOCV MAE:", round(MAE, 2), "years\n")
```

    ## LOOCV MAE: NA years

``` r
cat("LOOCV Mean Error:", round(ME, 2), "years\n")
```

    ## LOOCV Mean Error: NA years

``` r
cat("LOOCV RMSE:", round(RMSE, 2), "years\n")
```

    ## LOOCV RMSE: NA years

``` r
cat("LOOCV R-squared:", round(R2, 3), "\n")
```

    ## LOOCV R-squared: 0.829

``` r
cat("LOOCV Adjusted R-squared:", round(adjR2, 3), "\n")
```

    ## LOOCV Adjusted R-squared: 0.828

``` r
cat("Predicted vs. actual intercept:", round(intercept, 2), "\n")
```

    ## Predicted vs. actual intercept: 1.62

``` r
cat("Predicted vs. actual slope:", round(slope, 2), "\n")
```

    ## Predicted vs. actual slope: 0.85

``` r
sum(is.na(predictions2))
```

    ## [1] 1

``` r
which(is.na(predictions2))
```

    ## [1] 1

``` r
#Plotting
pdata2<-data.frame(Age,predictions2) 

plot2 <- ggplot(pdata,aes(y = predictions2, x = Age), show.legend = FALSE) +
  geom_point() +
  theme_bw() +
  xlab('Chronological age of n-1 samples') +
  ylab('Predicted age of each left out sample') +
  xlim(0, 26) + 
  ylim(-0.5, 26) +
  geom_segment(aes(x=x1, y=y1, xend=x2, yend=y2, colour = 'fit'), data=fit,show.legend = FALSE)+
  geom_segment(aes(x=x1, y=y1, xend=x2, yend=y2, colour = 'bound', linetype = "bound"), data = lowL, show.legend = FALSE) +
  geom_segment(aes(x=x1, y=y1, xend=x2, yend=y2, colour = 'bound', linetype = "bound"), data = highL, show.legend = FALSE) +
  scale_color_manual(values = c("fit" = "blue", 'bound' = "gray60")) + 
  scale_linetype_manual(values = c("fit" = "solid", "bound" = "dashed")) +
  theme(
    axis.title = element_text(size = 14),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 12)
    )
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • show.legend = FALSE
    ## ℹ Did you misspell an argument name?

``` r
plot2 +
  annotate(
    "text",
    x = 2,
    y = 25,
    label = paste0("R² = ", round(adjR2, 3)),
    hjust = 0
  )
```

    ## Warning: Removed 7 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

![](ssl-clock-both-batches_files/figure-gfm/plot-loocv-1.png)<!-- -->

``` r
ggsave("outputs/bothBatches_loocv.png", width = 5, height = 4.5)
```

    ## Warning: Removed 7 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

Min. 1st Qu. Median Mean 3rd Qu. Max. 0.01491 0.61949 1.44226 2.17403
3.23838 10.16880

    One Sample t-test

data: differences t = 11.629, df = 122, p-value \< 2.2e-16 alternative
hypothesis: true mean is not equal to 0 95 percent confidence interval:
1.803943 2.544110 sample estimates: mean of x 2.174026

``` r
2.544110*2
```

    ## [1] 5.08822

``` r
 1.803943*2
```

    ## [1] 3.607886

``` r
# age distribution
df %>%
  select(Age) %>%
  max(Age)
```

    ## [1] 25

# sex-specific patterns?

``` r
# use the existing dataframe
# already filtered for the 10 CpG sites
# and includes the relevant metadata
df 
```

    ## # A tibble: 123 × 13
    ##      Age Location1   Sex   HSPA2_41_ratio HSPA2_60_ratio MDGA2_40_ratio
    ##    <dbl> <chr>       <chr>          <dbl>          <dbl>          <dbl>
    ##  1  24.1 Eastern DPS F              0.311          0.591         0.0402
    ##  2  14.1 Eastern DPS F              0.253          0.505         0.0300
    ##  3  17.1 Eastern DPS F              0.321          0.619         0.0358
    ##  4  17.1 Eastern DPS F              0.321          0.617         0.0453
    ##  5  24.1 Eastern DPS F              0.390          0.734         0.0545
    ##  6  14.1 Eastern DPS F              0.321          0.619         0.0361
    ##  7  15.1 Eastern DPS F              0.304          0.639         0.0471
    ##  8  23.1 Eastern DPS F              0.340          0.675         0.0565
    ##  9  24.1 Eastern DPS F              0.350          0.632         0.0552
    ## 10  17.1 Eastern DPS F              0.313          0.580         0.0309
    ## # ℹ 113 more rows
    ## # ℹ 7 more variables: MDGA2_58_ratio <dbl>, MDGA2_73_ratio <dbl>,
    ## #   OTP_62_ratio <dbl>, SLC12A5_54_ratio <dbl>, SLC12A5_61_ratio <dbl>,
    ## #   SLC12A5_64_ratio <dbl>, SLC12A5_93_ratio <dbl>

``` r
#Data in vectors - rank of Pearson r
Age=df$Age
Pop=df$Location1
Sex=df$Sex
C1=df$MDGA2_58_ratio
C2=df$HSPA2_41_ratio
C3=df$MDGA2_73_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$OTP_62_ratio
C7=df$SLC12A5_54_ratio
C8=df$HSPA2_60_ratio
C9=df$MDGA2_40_ratio
#C10=df$HSPA2_34_ratio  #Removed from clock
#C11=df$HCN1_24_ratio.  #Removed from clock
#C12=df$SLC12A5_59_ratio #Removed from clock
C13=df$SLC12A5_93_ratio

#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C13)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)
summary(modelp)
```

    ## 
    ## Call:
    ## lm(formula = predictions ~ Age)
    ## 
    ## Residuals:
    ##     Min      1Q  Median      3Q     Max 
    ## -7.8404 -1.4771 -0.1929  1.7204  5.0735 
    ## 
    ## Coefficients:
    ##             Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)  1.46571    0.40445   3.624 0.000425 ***
    ## Age          0.86120    0.03143  27.400  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 2.563 on 121 degrees of freedom
    ## Multiple R-squared:  0.8612, Adjusted R-squared:  0.8601 
    ## F-statistic: 750.8 on 1 and 121 DF,  p-value: < 2.2e-16

``` r
modelp2=lm(formula=predictions~Age*Sex)
modelp3=lm(formula=predictions~Age+Sex)
AIC(modelp,modelp2, modelp3) %>%
  mutate(deltaAIC = AIC-min(AIC))
```

    ##         df      AIC deltaAIC
    ## modelp   3 584.5852 1.793066
    ## modelp2  5 582.7922 0.000000
    ## modelp3  4 584.1164 1.324228

Here, all three models have very similar AIC, but model 2 has a slightly
lower AIC. However, the delta-AIC among all three models is \< 2, which
suggests the models have similar support.

Given that, I don’t think it’s worth plotting separately.

What is the age difference between the dataset for males/females?

``` r
df %>%
  group_by(Sex) %>%
  summarise(max(Age))
```

    ## # A tibble: 2 × 2
    ##   Sex   `max(Age)`
    ##   <chr>      <dbl>
    ## 1 F             25
    ## 2 M             18

max age for males is 18 and females is 25.

Subsetting the data down to just the 0-18 distribution, what do the
models look like?

``` r
##Subset the data to maximum age of males, repeat analysis
df <- subset(df, Age < 19,)

#Data in vectors
Sex=df$Sex
Pop=df$Location1
Age=df$Age
Age=df$Age
Pop=df$Location1
Sex=df$Sex
C1=df$MDGA2_58_ratio
C2=df$HSPA2_41_ratio
C3=df$MDGA2_73_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$OTP_62_ratio
C7=df$SLC12A5_54_ratio
C8=df$HSPA2_60_ratio
C9=df$MDGA2_40_ratio
#C10=df$HSPA2_34_ratio  #Removed from clock
#C11=df$HCN1_24_ratio.  #Removed from clock
#C12=df$SLC12A5_59_ratio #Removed from clock
C13=df$SLC12A5_93_ratio

#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C13)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)

modelp2=lm(formula=predictions~Age*Sex)
modelp3=lm(formula=predictions~Age+Sex)
aic_df <- rownames_to_column(var = "model", AIC(modelp,modelp2, modelp3))

aic_df %>%
  mutate(deltaAIC = AIC-min(AIC))
```

    ##     model df      AIC  deltaAIC
    ## 1  modelp  3 491.7773 0.1032531
    ## 2 modelp2  5 492.3600 0.6859033
    ## 3 modelp3  4 491.6741 0.0000000

Again, the delta AIC is always \< 2.

### 

### Patterns based on DPS

Same approach but for testing models with DPS. (actually need to
re-establish the variable ‘df’ as having 123 samples instead of the
version subsetted based on max age of adults)

``` r
#Data in vectors
Age=df$Age
Pop=df$Location1
Sex=df$Sex
C1=df$MDGA2_58_ratio
C2=df$HSPA2_41_ratio
C3=df$MDGA2_73_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$OTP_62_ratio
C7=df$SLC12A5_54_ratio
C8=df$HSPA2_60_ratio
C9=df$MDGA2_40_ratio
#C10=df$HSPA2_34_ratio  #Removed from clock
#C11=df$HCN1_24_ratio.  #Removed from clock
#C12=df$SLC12A5_59_ratio #Removed from clock
C13=df$SLC12A5_93_ratio

#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C13)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)

modelp2=lm(formula=predictions~Age*Pop)
modelp3=lm(formula=predictions~Age+Pop)
AIC(modelp,modelp2, modelp3) %>%
  mutate(deltaAIC = AIC-min(AIC))
```

    ##         df      AIC deltaAIC
    ## modelp   3 491.7773 0.000000
    ## modelp2  6 496.9127 5.135378
    ## modelp3  5 494.9701 3.192734

All models performed similarly, within the \<2 delta AIC criterion.

``` r
# age distribution among DPS samples?
df %>%
  group_by(Location1) %>%
  summarise(max(Age))
```

    ## # A tibble: 3 × 2
    ##   Location1             `max(Age)`
    ##   <chr>                      <dbl>
    ## 1 Alaska SeaLife Center        2.6
    ## 2 Eastern DPS                 18.1
    ## 3 Western DPS                 18.4

The max age in the Western DPS is 23.1 and in the Eastern DPS is 24.1,
so I don’t think there’s any reason to subset for 1-year difference.

## Dataset summary

``` r
# just the samples used for the final clock model
df %>%
  ggplot(aes(x = Age, fill = Sex)) +
  geom_histogram(stat = "count", width = 0.4) +
  theme_bw() +
  facet_grid(rows = vars(Sex)) +
  labs(
    x = "Chronological age",
    y = "Number of samples"
  ) +
  theme(
    #legend.position = c(0.9, 0.8),
    legend.position = "none",
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9),
    legend.key.size = unit(0.4, "cm")
  ) #+
```

    ## Warning in geom_histogram(stat = "count", width = 0.4): Ignoring unknown
    ## parameters: `binwidth` and `bins`

    ## Warning: `position_stack()` requires non-overlapping x intervals.
    ## `position_stack()` requires non-overlapping x intervals.

![](ssl-clock-both-batches_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

``` r
  #scale_fill_manual(values = c("cornflowerblue", "goldenrod1"))

ggsave("outputs/SSL_samples_in_final_clock.png", width = 5, height = 3)
```

    ## Warning: `position_stack()` requires non-overlapping x intervals.
    ## `position_stack()` requires non-overlapping x intervals.

``` r
# highlight which CpG sites were retained in the final clock
amplicon_sites <- read_xlsx("../data/SSL_aging_metadata_manuscript.xlsx", sheet = "Table2_CpG_sites")

amplicon_sites %>%
  ggplot(aes(x = Site, y = `Age correlation (Pearson’s r)`, color = Outcome, shape = Outcome)) +
  geom_point() +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  facet_wrap(.~Amplicon) +
  theme_bw() +
  labs(
    x = "Location of CpG site in amplicon"
  ) +
  scale_color_manual(values = c("red", "gray50")) +
  theme(
    axis.title.x = element_text(margin = margin(t = 5), size = 8),
    axis.title.y = element_text(margin = margin(r = 5), size = 8),
    legend.position = c(0.89, 0.15),
    legend.title = element_blank(),
    legend.text = element_text(size = 7)
  ) +
  scale_shape_manual(values = c(17,19))
```

![](ssl-clock-both-batches_files/figure-gfm/look-at-DNAm-by-CpG-site-loc-within-amplicons-1.png)<!-- -->

``` r
ggsave("outputs/CpG_site_loc_vs_correlation.png", width = 5.5, height = 4)
```

## predicting ages for unknown-age samples

``` r
# for the 20 samples with unknown age, 
# did any of them have complete data at all 10 CpG sites?
df_unk <- df1 %>%
  bind_rows(df2) %>%
  filter(is.na(Age))

# select the 10 CpG sites
df_unk2 <- df_unk[, c(1:3,11,12,17,20,21,22,26,28,29,31)] # NOTE: because of how this is coded, we're dependent on the order of the CpG sites in the data frame.

#Remove rows that had any Nan
df_unk3 <- na.omit(df_unk2)

# none of those samples had complete data. 
# seems like the second sequencing run had much spottier data than the first run.
```
