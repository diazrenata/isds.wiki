This is a protocol/method I want to test out because it strikes me, at this moment, as potentially pretty great. 

Use log space.

## BSD decay

1. Per empirical vector, generate sims from uniform, unimodal, and multimodal versions
2. Select nb clusters using AICc on GMMs, for all vectors (including empirical). 
3. Identify trends in nbs of clusters form empirical, uniform, unimodal versions.
4. Identify the largest sd for which multimodal versions generate clusters. This corresponds conceptually to the least defined/distinct "clumps" detectable in the BSD for that nb species and body size range.

## ISD multimodality.
1. Per empirical vector, fit a GMM; pick nb clusters using AICc.
2. Generate sims using multimodal BSDs; get nb clusters in those sims. 
3. Compare???
4. Further comparison: fit kmeans with that nb of modes and compare %var explained by clustering to %var explained by clustering an *even* vector. 