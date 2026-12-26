# The number of Douglas-Rachford steps for a line and the nonnegative orthant

Zenodo: [doi:10.5281/zenodo.24708161](https://doi.org/10.5281/zenodo.24708161) (all versions).

Yitzchak Shmalo

Peña, Vera and Zuluaga proved that the Douglas-Rachford algorithm for a linear subspace L and the nonnegative orthant
terminates from every strictly positive start when L or its orthogonal complement meets the open orthant. They
conjectured that the number of steps is controlled by a condition measure. We prove that for a line spanned by a vector
with positive entries, and for its orthogonal complement, the largest number of steps is exactly ceil(pi/(2 theta)) - 1,
where theta is the angle between the line and the boundary of the orthant. For a line spanned by a vector with entries
of both signs, or its orthogonal complement, the largest number of steps lies between ceil(pi/(2 theta_*)) - 1 and
ceil(pi/theta_*) - 1, where theta_* is the angle between the line and the orthant; the upper value is attained for some
lines, and the lower one for every line in the plane. The proofs reduce the iteration to a scalar recursion and a
rotation in a plane.

## Contents

- `main.tex`, [`main.pdf`](main.pdf): the paper. The source is self-contained (amsart, bibliography inline).
- `code/dr_count_check.py`: runs the iteration in exact rational arithmetic and checks Theorems 3.3 and 4.2,
  Proposition 4.4, the cases of Remark 3.5, the bound K + 1 of Section 5 and Examples 3.4 and 4.3, on random instances
  in dimensions 2 to 6. Standard library only. Output in `code/dr_count_check.out`. It is a check and is not used in
  the proofs.

`SHA256SUMS` lists the digests of these files.
