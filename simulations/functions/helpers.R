# Small helpers shared by the simulation documents.
# The generators (gen_clustered(), gen_clustered_high_loadings(),
# gen_clustered_composite(), gen_onion()) are in the port package.

offdiag <- function(R) R[upper.tri(R)]

# Decimals of every cell of a published table, for check_corr_psd(decimals = ).
# Many tables mix two and three decimals. Giving every cell the largest number
# found in its table then makes the ranges of the other cells ten times too narrow,
# and valid tables are called inconsistent. So in a table with three or more
# decimals each cell gets the fewest decimals that show its value, but at least
# two. Trailing zeros are lost when values are stored as numbers, so a .350 is read
# as .35 and gets too wide a range. That can only miss an error, never flag a
# valid table. Tables with at most two decimals get one number for all cells. Stored
# values with more than `max_d` decimals count as having `max_d`.
cell_decimals <- function(R, max_d = 4) {
  D <- matrix(max_d, nrow(R), ncol(R))
  for (d in (max_d - 1):0) {
    fits <- is.na(R) | abs(R * 10^d - round(R * 10^d)) < 1e-6
    D[fits] <- d
  }
  largest <- max(offdiag(D)[!is.na(offdiag(R))])
  if (largest <= 2) D[] <- largest
  D <- pmax(D, min(largest, 2))
  pmax(D, t(D))
}

# Half-widths of the cells' rounding ranges, summarised for a table:
#   rms  root mean square, the scale of the shift that rounding gives an eigenvalue
#        (to first order a weighted sum of the cells' rounding errors);
#   sum  largest row sum, a bound on that shift ((p - 1) * delta if all are equal).
half_widths <- function(R) {
  H <- 0.5 * 10^-cell_decimals(R)
  diag(H) <- 0
  c(rms = sqrt(mean(offdiag(H)^2)), sum = max(rowSums(H)))
}
