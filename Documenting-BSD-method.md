## Intro

The two main conceptual frameworks for terrestrial animal size distributions - TDH and ESS - make at least some of their predictions based on the distribution of species' mean sizes, or the BSD. At their core, these theories both predict multimodal BSDs. The TDH additionally predicts that the modes will correspond to the fractal dimension of the habitat (???), and ESS can be slightly modified to predict regularities in the positions of the modes based on underlying variation in resource availability to particular body sizes; however, I am not engaging with the mode-location piece at this point. Also, both theories' driving processes are the distribution of *resource use*, which is more directly related to the distribution of *individual* abundance than to species. Later we will build up to the individual size distribution. We will start with the BSD for two reasons, 1) for comparability to other analyses that have only looked at the BSD, and 2) because the BSD is a logical starting point for analyzing mammalian communities (because a species' mean size is tightly linked to its overall intraspecific size distribution - they don't vary the same way trees or indeterminate growers do). 

We want to know whether BSDs exhibit multimodality, as predicted by the TDH and ESS theories. I'm opting to fit GMMs to the BSDs and see how many component Gaussians are in the best-fit models, as determined by a) AICc and b) BIC. *In this realm*, BIC tends to select slightly more complex models than AICc. 

BSDs are, in some sense, a draw from an underlying probability distribution, and this is the distribution that we are hypothesizing is multimodal (i.e. you're more likely to land in a bucket than outside it). However, rodent communities tend to be small - 10 to 30 species? or fewer - and the body size range may be small as well - say 1, 1.5 orders of magnitude. Sampling error is therefore a major challenge to effectively distinguishing among different latent/source distributions. Even sampling from a true uniform distribution, we may easily come up with a multimodal sample if we only draw 7 values! 

We therefore need to use null models and simulations to contextualize our results for the multimodality of empirical BSDs. We will ask how many modes we tend to find if we draw from a) a true uniform distribution ranging from the minimum to the maximum values of the empirical data, b) a smooth unimodal distribution fit to the empirical data, and c) a multimodal distribution. We will additionally explore parameter space for the multimodal distribution, to determine the relationship between how strongly multimodal the underlying distribution is and how many modes we tend to detect in the sampled BSDs. 

## Methods

### Log vs linear scale

Because rodent communities span a relatively small size range (compared to 'microbes to monsters' distributions), and because log transforming body size distribution introduces some inaccuracies, I have opted to work in non-transformed space. Note that quantities of interest - minimum gaps between modes, standard deviations - are set up to scale positively with size. 

### Sampling schemes

#### Uniform
`runif(n = nspp, min = min(mean_size), max = max(mean_size))`

#### Unimodal

Fit a Gaussian with one mode, selected using BIC.

Evaluate the probability distribution of that Gaussian at values from 0 to 2*(max(mean_size)) in .1 unit increments.

Scale the probability densities so they sum to 1.

`sample(evaluation_points, size = nspp, probs = scaled_p_densities)`

#### Multimodal

There are two tunable parameters in the generative process for the multimodal distribution: the *minimum gap between two modes relative to the values of the modes* and the *standard deviation of the mode relative to the value of the mode*. Smaller values for the gap size will make it easier for modes to blend, while smaller values for the mode standard deviation will make the modes more distinct. 

The current sampling scheme:

- Pick a number of modes
- The number of modes, the empirical size range, and the gap difference coefficient  determine the maximum *minimum* mode value that leaves room for the remaining modes at the requisite spacing and below the maximum body size. Draw a minimum value from the range `min(empirical_means) : max_possible_minimum`. Recursively draw the remaining modes from the shrinking window of possible sizes. (This is just a faster way than running `runif(nspp, min = min_size, max = max_size)` and discarding draws with values that are too close together).
- Assign standard deviations to the modes; these scale with the mode value but the scaling coefficient does not vary among modes.
- The multimodal probability distribution is the combination of normal distributions centered on the modes with the corresponding standard deviation, evaluated at `(seq(0, 2*(max_mean_size), by = .1)` and scaled so the total distribution sums to 1. 

We will explore combinations of standard deviations and minimum gap sizes, as follows, to show how narrowly multimodal a distribution must be to have modes come through in sampled BSDs. 

`coeffs = c(0.05, seq(0.1, 0.7, by = .1))`

`gaps_coeffs = c(1.5, 2, 2.5)`