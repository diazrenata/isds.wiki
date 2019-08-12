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

Make a unimodal kernel `bsdk` based on the empirical vector. (I am not sure that the KDE is going to be reliably unimodal; I'm using KDE because Allen references a kernel, but there might be a better way to fit a unimodal distribution). 

`bsdk <- ks::kde(bsd)`

Use that to make a vector of probabilities for the whole spectrum.

`bsdkp <- data.frame(eval = bsdk$eval.points, estimate = bsdk$estimate)`

`bsdkp <- bsdkp %>% filter(eval > 0) %>% mutate(stdp = estimate/sum(estimate))`

Draw body sizes from this probability distribution. 

`body_sizes <- sample(bsdkp$eval, size = S, replace = T, prob = bsdkp$stdp)`



#### Multimodal

Decide how many modes to have.
`nmodes <- sample(c(2,3,4), size = 1)`

Choose some mode vals. These will be means for normal distributions. 
`mode_vals <- runif(n = nmodes, min = min_size, max = max_size)`

If the minimum gap between the mode vals is too small (arbitrarily set at .5, when sizes are on a log scale - but this is a **tunable parameter**), redraw until you get a spaced-enough vector.

Choose standard deviations for the normal distributions. The constraints on the sd coefficients are another **tunable parameter**. 

`sd_coeff <- runif(n = nmodes, min = 0.1, max = 1)` _Note 8/12/19: Although there might be some benefit to assigning the standard deviations with some randomness (i.e. `runif()`), I think this adds unnecessary complexity at this stage. Opting to fix the standard deviation coefficient and explore the effects of varying it in different sims._

Construct a probability distribution as the combination of normal distributions centered on the modes with sd_coeffs. 

```
mode_p <- data.frame(
    val = seq(0, 5 * max(modevals), by = .1)
  )
  
  for(i in 1:nmodes) {
    mode_p[, i + 1] <- dnorm(mode_p$val, mean = modevals[i], sd = sd_coeff[i])
  }
  
  mode_p$sum <- rowSums(mode_p[ , 2:(nmodes + 1)])
  
  mode_p$sum <- mode_p$sum / sum(mode_p$sum)
```

Draw body sizes from this probability distribution.

`body_sizes <- sample(mode_p$val, size = S, replace = T, prob = mode_p$sum`

### Sims

Replicate the above draws many times. 

### Identifying discontinuities

We could use the gap size method from Allen et al 1999, but I find that very confusing. Allen et al describe computing the gap sizes and comparing them to a uniform/continuous distribution, but I find that hard to interpret for a few reasons: 

- I think the individual gap sizes (i.e. species 1 - species 2) are conditional on the entire BSD, because there is at least a loose constraint on the total length of the spectrum. So it doesn't make sense to compare *all* the gap values to each other in a pool.
- If the data are log scale - which, in Allen et al, they are - I have concerns about taking the gaps out of order. 
- You can't compare mean or standard deviation gap sizes because what we really care about is the aggregation. A strongly clumpy vector will have many small gap values and a few big ones, so the mean will be in the middle! But the sd might be high or low depending on the number of intra-clump distances vs. the number of inter-clump distances.
- In fact we are looking for strongly bimodal/multimodal gap sizes. But this is the same problem we are already dealing with! Plus a constraint. 

So there might be a way, but it's not the simplest way. 

## Question marks

I'm not sure if this is a strictly correct use of "latent".

Log-scale or raw scale data? 

Kmeans selection criteria