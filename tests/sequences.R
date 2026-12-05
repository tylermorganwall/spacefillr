library(spacefillr)

check_points <- function(x, n, d) {
  stopifnot(
    identical(dim(x), c(n, d)), all(is.finite(x)),
    all(x >= 0 & x <= 1), nrow(unique(x)) == n
  )
}

n <- 16L
d <- 3L
qmc <- list(generate_halton_random_set, generate_sobol_set, generate_sobol_owen_set)
for (generator in qmc) {
  points <- generator(n, d, seed = 17L)
  check_points(points, n, d)
  stopifnot(identical(points, generator(n, d, seed = 17L)))
}
check_points(generate_halton_faure_set(n, d), n, d)

pj <- list(generate_pj_set, generate_pmj_set, generate_pmjbn_set,
           generate_pmj02_set, generate_pmj02bn_set)
for (generator in pj) {
  points <- generator(n, seed = 17L)
  check_points(points, n, 2L)
  stopifnot(identical(points, generator(n, seed = 17L)))
}
single <- c(generate_halton_random_single(5L, 2L, seed = 17L),
            generate_halton_faure_single(5L, 2L))
stopifnot(length(single) == 2L, all(is.finite(single)), all(single >= 0 & single <= 1))
