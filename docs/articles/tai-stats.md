# Statistical testing with myTAI

## The motivation for statistically-informed analysis of TAI patterns

Let’s say you have your transcriptome age index
([TAI](https://drostlab.github.io/myTAI/articles/phylostratigraphy.html#gene-age-information-in-tai))
pattern, e.g.

``` r

library(myTAI)
```

``` r

data("example_phyex_set_old")
myTAI::plot_signature(example_phyex_set_old, show_p_val = FALSE)
```

![plot_signature function
output](tai-stats_files/figure-html/unnamed-chunk-2-1.png)

But how can you test if this pattern is significant?

## Statistical analysis of TAI patterns

With `myTAIv2`, we have introduced a suite of permutation-based
statistical testing framework to test the significance of your TAI (as
well as TDI, TSI and analogous) profiles.

This vignette covers:\
(1)
[`myTAI::stat_flatline_test()`](https://drostlab.github.io/myTAI/reference/stat_flatline_test.md)
which evaluates whether the observed TAI profile is significantly
different from a flatline (i.e. no evolutionary trend).\
(2)
[`myTAI::stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md)
which evaluates whether the observed TAI profile is significantly
different from an hourglass pattern (i.e. consistent with the molecular
hourglass hypothesis), as well as the reverse
[`myTAI::stat_reverse_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reverse_hourglass_test.md)
and tests of potential other evolutionary patterns such as
[`myTAI::stat_early_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_early_conservation_test.md)
and
[`myTAI::stat_late_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_late_conservation_test.md).\
(3)
[`myTAI::stat_pairwise_test()`](https://drostlab.github.io/myTAI/reference/stat_pairwise_test.md)
which evaluates whether the TAI profiles of two groups of samples are
significantly different from each other.

Unlike
[`stat_flatline_test()`](https://drostlab.github.io/myTAI/reference/stat_flatline_test.md),
the other tests
([`stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md),
[`stat_reverse_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reverse_hourglass_test.md),
[`stat_early_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_early_conservation_test.md),
[`stat_late_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_late_conservation_test.md),
and
[`stat_pairwise_test()`](https://drostlab.github.io/myTAI/reference/stat_pairwise_test.md))
require an *a priori* grouping of developmental stage or experimental
conditions.

## Flatline test

The flat line test tests the variance of the TAI (or equivalent) profile
against a null distribution.

``` r

myTAI::stat_flatline_test(example_phyex_set_old, plot_result = TRUE)
```

Show output

    ## Computing: [========================================] 100% (done)

![stat_flatline_test function
output](tai-stats_files/figure-html/unnamed-chunk-4-1.png)

    ## 
    ## Statistical Test Result
    ## =======================
    ## Method: Flat Line Test 
    ## Test statistic: 0.03103926 
    ## P-value: 3.968037e-07 
    ## Alternative hypothesis: greater 
    ## Data: Embryogenesis 2011

We can see a histogram of the **null** distribution (along with the
fitted null distribution) and the **observed** variance. In text, we can
see the summary test statistics of the flat line test. The plots are
created by default but you can also turn `plot_result = FALSE` to not
plot the results of the test.

In this example, the pattern deviates significantly from a flat line
(i.e. no variance).

The
[`myTAI::stat_flatline_test()`](https://drostlab.github.io/myTAI/reference/stat_flatline_test.md)
is a good first step to evaluating the evolutionary signals in your
transcriptomic data.

### Cullen and Frey plot

To further inspect the permutation test, we can use the Cullen and Frey
plot (skewness vs. kurtosis;
[`myTAI::plot_cullen_frey()`](https://drostlab.github.io/myTAI/reference/plot_cullen_frey.md))
to help identify appropriate distribution families for the null sample
data.

``` r

res_flt <- myTAI::stat_flatline_test(example_phyex_set_old, plot_result = FALSE)
```

``` r

myTAI::plot_cullen_frey(res_flt)
```

Show output

``` r

myTAI::plot_cullen_frey(res_flt)
```

![plot_cullen_frey function output for
stat_flatline_test](tai-stats_files/figure-html/unnamed-chunk-7-1.png)

    ## summary statistics
    ## ------
    ## min:  0.0006158233   max:  0.01249774 
    ## median:  0.003420788 
    ## mean:  0.00396278 
    ## estimated sd:  0.002594334 
    ## estimated skewness:  1.142104 
    ## estimated kurtosis:  4.492893

We can see that the null sample lies within the gamma distribution
family, which is a good sign because the
[`myTAI::stat_flatline_test()`](https://drostlab.github.io/myTAI/reference/stat_flatline_test.md)
assumes that the null sample is gamma-distributed.

The
[`myTAI::plot_cullen_frey()`](https://drostlab.github.io/myTAI/reference/plot_cullen_frey.md)
function is also useful for the other tests as well
(e.g. [`stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md),
[`stat_reverse_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reverse_hourglass_test.md),
[`stat_early_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_early_conservation_test.md),
[`stat_late_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_late_conservation_test.md),
and
[`stat_pairwise_test()`](https://drostlab.github.io/myTAI/reference/stat_pairwise_test.md)).

### Null distribution visualisation

Furthermore, using the results of the flat line test (saved here as
`res_flt`), we can visualise TAI pattern of each of the permutations
using
[`myTAI::plot_null_txi_sample()`](https://drostlab.github.io/myTAI/reference/plot_null_txi_sample.md),
i.e.

``` r

myTAI::plot_null_txi_sample(res_flt)
```

Show output

``` r

myTAI::plot_null_txi_sample(res_flt)
```

![plot_null_txi_sample function
output](tai-stats_files/figure-html/unnamed-chunk-9-1.png)

The null variance distribution is produced from the grey lines, while
the red line is the observed TAI profile. The distance between the red
and grey lines indicate that older genes are generally higher expressed
than younger genes (as they contribute more to the TAI), and the
observed TAI profile is more variable than the null distribution.

## Reductive hourglass test and other time-course tests

The following tests
([`stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md),
[`stat_reverse_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reverse_hourglass_test.md),
[`stat_early_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_early_conservation_test.md)
and
[`stat_late_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_late_conservation_test.md))
evaluates changes in evolutionary signal across developmental stages.
Rather than testing the **variance** of the TAI profile against a null
distribution, these tests evaluate whether the observed TAI profile is
significantly different from the null to support an hourglass pattern
(i.e. consistent with the molecular hourglass hypothesis), a reverse
hourglass pattern, or an early/late conservation pattern.

We also need to specify *a priori* grouping of developmental stages or
experimental conditions. For example, we can group the developmental
stages into: early (stages 1-3), mid (stages 4-5) and late (stages 6-7).
This is specified via the parameter `modules`.

### Reductive hourglass test

The reductive hourglass test evaluates whether the observed TAI profile
significantly deviates from the null towards an `hourglass` pattern,
i.e. the TAI values are lower in the mid-stage compared to the early and
late stages. This can be achieved with the function
[`myTAI::stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md).

``` r

modules <- list(early = 1:3, mid = 4:5, late = 6:7)
myTAI::stat_reductive_hourglass_test(
  example_phyex_set_old, plot_result = TRUE,
  modules = modules)
```

Show output

![stat_reductive_hourglass_test function
output](tai-stats_files/figure-html/unnamed-chunk-11-1.png)

    ## 
    ## Statistical Test Result
    ## =======================
    ## Method: Reductive Hourglass Test 
    ## Test statistic: 0.1111285 
    ## P-value: 0.007116325 
    ## Alternative hypothesis: greater 
    ## Data: Embryogenesis 2011

In this example, the TAI pattern is consistent with the molecular
hourglass model, as the observed TAI profile is significantly different
from the null distribution.

Cullen and Frey plot

We can also check the Cullen and Frey plot to see if the null sample is
normally-distributed, which is the assumption for the
[`myTAI::stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md).

``` r

res_flt <- myTAI::stat_reductive_hourglass_test(
  example_phyex_set_old, plot_result = FALSE,
  modules = modules)
```

``` r

myTAI::plot_cullen_frey(res_flt)
```

![plot_cullen_frey function output for
stat_reductive_hourglass_test](tai-stats_files/figure-html/unnamed-chunk-13-1.png)

    ## summary statistics
    ## ------
    ## min:  -0.1612925   max:  0.0872089 
    ## median:  -0.03230991 
    ## mean:  -0.03829783 
    ## estimated sd:  0.06157592 
    ## estimated skewness:  -0.05905962 
    ## estimated kurtosis:  2.445722

### Reverse hourglass test

Analogously, we can also test for whether the observed patterns are
consistent with an inverse or `reverse hourglass` pattern, i.e. the TAI
(as well as TDI, TSI and analogous) values tend to be higher in the
mid-stage. This can be achieved with the function
[`myTAI::stat_reverse_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reverse_hourglass_test.md).

``` r

modules <- list(early = 1:3, mid = 4:5, late = 6:7)
myTAI::stat_reverse_hourglass_test(
  example_phyex_set_old, plot_result = TRUE,
  modules = modules)
```

Show output

![stat_reverse_hourglass_test function
output](tai-stats_files/figure-html/unnamed-chunk-15-1.png)

    ## 
    ## Statistical Test Result
    ## =======================
    ## Method: Reverse Hourglass Test 
    ## Test statistic: -0.2985458 
    ## P-value: 0.9999966 
    ## Alternative hypothesis: greater 
    ## Data: Embryogenesis 2011

The p-values of the one-tailed test show that the TAI profile does not
support the reverse hourglass pattern, i.e. the TAI values are not
higher in the mid-stage. This is expected given the results of the
[`myTAI::stat_reductive_hourglass_test()`](https://drostlab.github.io/myTAI/reference/stat_reductive_hourglass_test.md).

### Early conservation test

Early conservation, another proposed “ontogeny-phylogeny” pattern,
suggests that early developmental stages are more conserved across
species, while later stages show more variability.

To test for the early conservation pattern, we can use the function
[`myTAI::stat_early_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_early_conservation_test.md).
This test evaluates whether the TAI profile is significantly lower in
the early stages.

``` r

modules <- list(early = 1:3, mid = 4:5, late = 6:7)
myTAI::stat_early_conservation_test(
  example_phyex_set_old, plot_result = TRUE,
  modules = modules)
```

Show output

![stat_early_conservation_test function
output](tai-stats_files/figure-html/unnamed-chunk-17-1.png)

    ## 
    ## Statistical Test Result
    ## =======================
    ## Method: Early Conservation Test 
    ## Test statistic: -0.1111285 
    ## P-value: 0.8671205 
    ## Alternative hypothesis: greater 
    ## Data: Embryogenesis 2011

Again, the TAI profile does not support the early conservation pattern,
as the p-value is not significant. TAI values are not significantly
lower in the early stages compared to the mid and late stages.

### Late conservation test

Another potential pattern is `late conservation`, which suggests that
late developmental stages are more conserved across species compared to
early stages. To test for the late conservation pattern, we can use the
function
[`myTAI::stat_late_conservation_test()`](https://drostlab.github.io/myTAI/reference/stat_late_conservation_test.md),
i.e.

``` r

modules <- list(early = 1:3, mid = 4:5, late = 6:7)
myTAI::stat_late_conservation_test(
  example_phyex_set_old, plot_result = TRUE,
  modules = modules)
```

Show output

![stat_late_conservation_test function
output](tai-stats_files/figure-html/unnamed-chunk-19-1.png)

    ## 
    ## Statistical Test Result
    ## =======================
    ## Method: Late Conservation Test 
    ## Test statistic: -0.2985458 
    ## P-value: 0.9992648 
    ## Alternative hypothesis: greater 
    ## Data: Embryogenesis 2011

As expected again, we do not see support for the late conservation
pattern, as the TAI values are not significantly lower in the late
stages compared to the early and mid stages.

## Pairwise test

Finally, we can also test whether the TAI profiles of two groups of
samples are significantly different from each other. This can be
achieved with the function
[`myTAI::stat_pairwise_test()`](https://drostlab.github.io/myTAI/reference/stat_pairwise_test.md).

For example, let’s say we have an experiment where we disrupt an
organisms’ development at a given stage using a certain perturbation
(e.g. drug treatment). We can compare the TAI profiles of the control
and treatment groups to see if the perturbation has an effect on the TAI
profile. This could be interesting if the perturbed pathway is thought
to recruit orphan genes, i.e. genes that are not conserved across
species. An example can be found
[here](https://doi.org/10.1101/2024.05.28.596352).

With `myTAIv2`, we can facilitate such test. Since we do not have the
data, we will use the example data set `example_phyex_set_old` and
create two groups of samples: `control` and `treatment`. We can then
compare the TAI profiles of these two groups using the
[`myTAI::stat_pairwise_test()`](https://drostlab.github.io/myTAI/reference/stat_pairwise_test.md)
function.

``` r

modules <- list(contrast1 = 1:4, contrast2 = 5:7)
myTAI::stat_pairwise_test(
  example_phyex_set_old, plot_result = TRUE,
  modules = modules,
  alternative = "greater")
```

Show output

![stat_pairwise_test function
output](tai-stats_files/figure-html/unnamed-chunk-21-1.png)

    ## 
    ## Statistical Test Result
    ## =======================
    ## Method: Pairwise Test 
    ## Test statistic: -0.0942979 
    ## P-value: 0.9209655 
    ## Alternative hypothesis: greater 
    ## Data: Embryogenesis 2011

In this mock example, the TAI profile of the control group (`contrast1`)
is not significantly higher than the treatment group (`contrast2`),
indicating that the perturbation has no effect on the TAI profile.

## Summary

This vignette introduced the permutation-based tests in `myTAIv2` for
assessing whether TAI patterns are significant, along with the Cullen
and Frey plot and null distribution visualisation for inspecting them.

It should be noted, however, that the results of the tests may be
sensitive to the grouping of developmental stages or experimental
conditions. This *a priori* information should be handled with care.

Moreover, RNA-seq data transformation (e.g. log2 transformation) can
also affect the results of the tests and the overall TAI profile. Given
that we do not have a gold standard transformation, it is recommended to
try different transformations (using
[`myTAI::tf()`](https://drostlab.github.io/myTAI/reference/tf.md)) and
evaluate the `robustness` of the results. For more information, check
out this
[article](https://drostlab.github.io/myTAI/articles/tai-transform.md).
