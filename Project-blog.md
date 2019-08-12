(This is more of a blogging-this-project wiki than an information source.)

# Individual size distributions (generally)

Are a way of projecting community data to get information about energy use, diversity, structure, ideally structuring processes. 

There are many projections that are often conflated; for the purposes of this project I am dealing with individual size distributions, sometimes broken down by species for secondary analysis, and to a lesser extent species-level mean body size distributions, both at the community scale. 

In the aquatic realm, the ISD (size spectrum) has a rich literature. Taken across an entire system, the size spectrum contains information about trophic level/functional groups. 

We know comparatively little about ISDs in terrestrial (animal) systems. For the most part, theories that have been developed focus on the species-level body size distribution, or implicitly treat the two distributions as interchangeable. These theories have not been tested very much and especially not with large empirical datasets.

# The goals of this project

My objectives here are layered. 

## Documenting empirical findings

First, I want to provide the (first) systematic documentation of ISDs (and also energy use, BSDs) for terrestrial small mammals across multiple habitats and biomes. The NEON data makes this possible. So, the first layer is just to produce the histograms.

The obvious question is, do these ISDs conform to any kind of a consistent "pattern" in their form, modes/means, etc. The first layer to documenting consistent form is to compare ISDs to some general, established candidate models: power law or multimodal. For trees and to some extent aquatic groups, ISDs are approximately power-law. (This is also the prediction from METE, right?) Thibault et al 2011 simulated ISDs for bird communities based on the BBS, and found that they were consistently multimodal. It is easy to generate ISDs for small mammal communities and establish whether they are best-fit by power-law or multimodal distributions.

Thibault et al further found that bird communities were consistent in the general number and placement of modes along the body-size axis. Once you have fit the multimodal distribution, it is similarly easy to count the number and placement of modes in the distribution. 

(Code for the above analyses has more or less existed scattered around my repos for months). 

A third, slightly tangential question relates to energetic equivalence. If the general slope of the size-abundance line cancels out metabolic scaling, energy use might be approximately invariant across body sizes. This is a potentially bewitching tangent to get involved in, and I am wary.


## Relation to theories/conceptual frameworks

There are two major conceptual frameworks in this space: Holling's textural discontinuity and Scheffer and Van Ness's emergent neutrality. Both predict multimodal distributions with, critically, *gaps between the modes*.

According to Holling's TDH, habitats are organized at hierarchical scales, with pockets of resources (and species interactions) concentrated at each scale. There should be clumps of species concentrated at body sizes well-equipped to existence around the peaks in resource availability, with few or no species in the in-between areas. Holling and his successors have based their analyses in this vein on the species mean body size distribution, although the individual size distribution seems more directly tied to the supposed driver, resource availability. 

Emergent neutrality comes out of a simulation study. If species compete with each other and evolve, two strategies seem to support coexistence: being very similar or being very different (along some general "niche" axis, potentially body size). Again, species coalesce into clumps with gaps between the clumps. They use both biomass and number of species as currencies, with equivalent results. Depending on various parameters, and the number of iterations in the simulations, the modes may be extremely sharp or relatively broad and smooth.

*The challenge is*, neither of these theories makes sufficiently specific predictions to garner strong evidence for or against from empirical data. Beyond the ISD/BSD being multimodal as opposed to monotonic or unimodal. 

*And also*, neither one accounts for the *strong possibility* that multimodality will emerge because of constraints on intraspecific size variation among determinate growers. 

## Null versus mechanistic models

Scare quotes for both null and mechanistic.

*Without even looking at empirical distributions*, I would like to know whether and how finely we can distinguish between ISDs generated assuming (1) a random distribution of species along the body size axis or (2) species aggregated into disparate clumps. I think this is a question for simulations, but strategically.

There are tensions here. On the one hand, the ISD is potentially too noisy to pick up on troughs between modes: if the modes are relatively close together, there will be individuals scattered between them who are outliers for their species and gaps may be elided. Perhaps, if there are appreciable numbers of individuals spanning the inter-mode trough, that doesn't really support the scenario where it isn't easy to survive in those troughs. But perhaps it's an artifact of smoothing. On the other hand, taking species means leaves you with very few data points, and it may be difficult to disentangle deviations from randomness from sampling error. 

Simulations will rely on (1) sampling schemes and (2) evaluation techniques. 
### Sampling schemes

Generally I think it makes sense to:
1. Generate a vector of species mean body sizes
2. Generate standard deviations to go with those means - I usually select a scaling coefficient, so `sd = coefficient * mean`
3. Generate a species abundance distribution using `meteR`
4. Pair body size parameters with abundance at random
5. Generate individual body masses for each species as `rnorm(n = species_abundance, mean = species_mean_size, sd = species_sd)` and combine to form the community. It may be better to use `truncnorm` and set the lower limit to 0. 
6. If log-transforming, do it *after* the raw community data has been generated. 

Suppose we construct our null and mechanistic models according to this template, and introduce changes at step 1.

For randomness, I have been using `runif(n = n_species, min = min(real_body_sizes), max = max(real_body_sizes)`, sometimes with a buffer. Alternatively, Allen (1999) fit a unimodal kernel to the empirical BSD and used this unimodal smooth as the "random" probability distribution. 

For clumps, I propose:
1. Pick a number of modes (probably 2-4)
2. Generate mode values at random and discard draws where the modes are "too close" together. 
3. Assign standard deviations to the modes. _Note 8/12/19: Although there might be some benefit to assigning the standard deviations with some randomness (i.e. `runif()`), I think this adds unnecessary complexity at this stage. Opting to fix the standard deviation coefficient and explore the effects of varying it in different sims._
4. Combine into a mixed distribution that is a sequence of normals with means and sds for each mode.
5. Sample species mean sizes for `S` species from the probability distribution form of 4. 

Tuning these parameters ("too close", standard deviations) will involve some decision making. At this stage, we are only trying to come up with a sampling scheme that will be a reasonably faithful representation of "clumpy" model predictions. I think it makes sense to find parameters that generate gappy vectors according to Allen's heuristic and/or the criteria in Scheffer and Van Ness 2006 (which, after an admittedly quick scan, I think was just presenting histograms - they weren't really trying to formally quantify *how* multimodal/gappy things were). Allen's approach was to compute the gap sizes in the focal vector and compare those gap sizes to the gap sizes from 1000 vectors drawn from the unimodal kernel smooth (see above). The details aren't clear in Allen et al (1999), but I think a gappy vector would have high variance in gap size within the vector. (! This may be a way to evaluate the "gappiness" of BSDs). 

It will be informative to see how strongly we must constrain the overlap and the standard deviation to get consistently clumpy BSDs.

So, step 0. or step 6. of generating clumpy BSDs is to tune parameters so the BSDs are in fact clumpy.

Then reinsert into the general method, above. 

### Evaluation techniques
