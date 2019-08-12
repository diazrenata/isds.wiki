## Background

The species-body-size distribution (BSD) is a pretty small sample (perhaps 7-25) which may be drawn from a uniform or some latent* probability distribution. TDH and ESS both posit that the underlying distribution for the BSD is multimodal, and analyses looking at those models based on the BSD are looking for discontinuities that would signal a multimodal source distribution. 

My concern is that the sample size for the BSD is so small that 1) discontinuities are likely to emerge based on sampling error regardless of the underlying distribution and 2) it will be extremely difficult to reliably discern between sims drawn from uniform and multimodal source distributions based on the BSD alone.

We can use sims to determine whether it is possible to use the BSD to diagnose characteristics of the source distribution for S ~ 7-25. More specifically, we can gauge how sharply multimodal a source distribution needs to be for multimodality to come through reliably in the BSD (if this is even possible). 


## Methods

### Log-scale versus untransformed data

Allen et al used log-scale data, and that seems to be the norm. If we use log-scale throughout the sampling process, we build in a negative scaling relationship between body size and abundance, and a positive scaling relationship between body size and the distance between modes (if applicable). Normal distributions and standard deviations similarly become tricky to think about. 

I think if we work in a log space, we have to accept that we are treating the log-ed values as the variable of interest and not as a transformation out of convenience. 

It's a garden of forking paths to work in raw and log space simultaneously. As of ~ August 9, I am working in log space. It may be useful to run more developed analyses on both log and raw data to see what happens. 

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

Choose standard deviations for the normal distributions. The sd coefficients are another **tunable parameter**. 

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

_Note 8/12/19: The above process does not guarantee that this _probability distribution_ will be multimodal. **RMD:** either reject & redraw or add a warning if the probability distribution is not multimodal._

Draw body sizes from this probability distribution.

`body_sizes <- sample(mode_p$val, size = S, replace = T, prob = mode_p$sum`

### Sims

Replicate the above draws many times. 

### Identifying discontinuities

#### Gap size - after Allen et al 1999

We could use the gap size method from Allen et al 1999, but I find that very confusing. Allen et al describe computing the gap sizes and comparing them to a uniform/continuous distribution, but I find that hard to interpret for a few reasons: 

- Allen et al don't say specifically how they compare gap size vectors (There might be some more information in their references - **RMD check this**)
- I think the individual gap sizes (i.e. species 1 - species 2) are conditional on the entire BSD, because there is at least a loose constraint on the total length of the spectrum. So it doesn't make sense to compare *all* the gap values to each other in a pool.
- If the data are log scale - which, in Allen et al, they are - I have concerns about taking the gaps out of order. This might be moot if one decides that log scale is fully appropriate for this analysis. 
- You can't compare mean or standard deviation gap sizes because what we really care about is the aggregation. A strongly clumpy vector will have many small gap values and a few big ones, so the mean will be in the middle! But the sd might be high or low depending on the number of intra-clump distances vs. the number of inter-clump distances.
- In fact we are looking for strongly bimodal/multimodal gap sizes. But this is the same problem we are already dealing with! Plus a constraint. 

So there might be a way, but it's not the simplest way. 

#### Duct tape and kmeans

Right now I am:

1. For a focal BSD, run one-dimensional/univariate kmeans clustering with `c(2:4)` centers. 
2. Generate a comparison BSD with the same number of points and the same range as the focal BSD, but with points spaced exactly evenly. `even_bsd <- seq(min(focal_bsd), max(focal_bsd), length.out = length(focal_bsd))` Run kmeans with the same suite of cluster centers. 
3. Selecting the "best" number of clusters by finding the point that would correspond to the elbow on a scree plot. Currently this is looking for the highest number of clusters before the _slope of the variance explained plot between two numbers of clusters_ becomes 1/2 of what it was in the previous step. This step is a little fuzzy and the code still seems to be buggy. Alternatively, one can choose the number of Gaussians identified in a GMM. In that scenario I am still a little unsure whether to choose the absolute number of component Gaussians or the number of peaks in the composite PDF. 
4. Evaluating how much of the total variation in the focal vector is captured via clustering; i.e. `[total between-cluster sum of squares] / [total sum of squares]`. 
5. Compare this to how much of the total variation in the _even_ vector is captured via a kmeans clustering with the same number of clusters. This is necessary because clustering will _always_ reduce the variation, even on a perfectly evenly-spaced vector. For example, clustering an evenly-spaced vector into two clusters will split the vector into ~ its 25th and 75th percentiles, and the between-cluster variation will be based on the difference between the 25th and 75th percentiles instead of the full range. So the question is, how much _more_ well-described-by-clustering is the focal vector compared to an even vector. 
6. Compare this difference among BSDs generated according to various sampling schemes. 


## Question marks & loose strings

I'm not sure if this is a strictly correct use of "latent".

I'm currently developing this just to see if smammal BSDs are informative. I am also tempted to run the developed analysis using S, N, and ranges more in line with past TDH papers. Just to see what the statistical power really is in those scenarios........
