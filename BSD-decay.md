## Background

The species-body-size distribution (BSD) is a pretty small sample (perhaps 7-25) which may be drawn from a uniform or some latent* probability distribution. TDH and ESS both posit that the underlying distribution for the BSD is multimodal, and analyses looking at those models based on the BSD are looking for discontinuities that would signal a multimodal source distribution. 

My concern is that the sample size for the BSD is so small that 1) discontinuities are likely to emerge based on sampling error regardless of the underlying distribution and 2) it will be extremely difficult to reliably discern between sims drawn from uniform and multimodal source distributions based on the BSD alone.

We can use sims to determine whether it is possible to use the BSD to diagnose characteristics of the source distribution for S ~ 7-25. More specifically, we can gauge how sharply multimodal a source distribution needs to be for multimodality to come through reliably in the BSD (if this is even possible). 


## Methods

### Variables

`N` is the number of individuals

`S` is the number of species

`min_size` is the minimum body size plausible (no ant-sized rats)

`max_size` is the maximum body size plausible (no dog-sized rats)

`mode_vals` is the vector of the modes of the **latent body-size probability distribution**

`mode_sd_coeffs` is the vector of standard deviations for normal distributions centered on the `mode_vals`

`body_sizes` is the vector of mean body sizes

### Underlying probabilities

#### Completely uniform
No need to construct a latent distribution. 

`body_sizes <- runif(n = S, min = min_size, max = max_size)`

#### Unimodal
This is based on Allen et al (1999). 

Make a unimodal kernel `bsdk` based on the empirical vector.

`bsdk <- ks::kde(bsd)`

Use that to make a vector of probabilities for the whole spectrum.

`bsdkp <- data.frame(eval = bsdk$eval.points, estimate = bsdk$estimate)`

`bsdkp <- bsdkp %>% filter(eval > 0) %>% mutate(stdp = estimate/sum(estimate))`

Draw body sizes from this probability distribution. 

`body_sizes <- sample(bsdkp$eval, size = S, replace = T, prob = bsdkp$stdp)`



#### Multimodal



### Sims

### Identifying discontinuities


*RMD is unsure if this is a strictly correct use of "latent"