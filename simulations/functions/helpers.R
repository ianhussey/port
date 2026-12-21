# Small helpers shared by the simulation documents.
# The generators (gen_clustered(), gen_clustered_high_loadings(),
# gen_clustered_composite(), gen_onion()) are in the port package.

offdiag <- function(R) R[upper.tri(R)]
