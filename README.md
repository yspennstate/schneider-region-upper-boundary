# The upper boundary of the two-set Schneider region

Zenodo: [doi:10.5281/zenodo.24604851](https://doi.org/10.5281/zenodo.24604851) (all versions).

Yitzchak Shmalo, Einstein Institute of Mathematics, The Hebrew University of Jerusalem.

The Schneider non-convexity index of a Minkowski sum of two compact sets in R^n is at most the larger of their indices.
For prescribed indices a and b in [0, n] this note shows that the bound is the supremum of the index of the sum, and that
it is attained exactly when one of a, b is zero or the larger of them is at most n - 1. The strict case comes from a
statement about single sets: if one of the two sets has index larger than n - 1 and neither is a point, the index of
the sum is smaller than the larger index. When both convex hulls have interior, the index of the sum equals the larger
index exactly when the indices of the faces of the sum come arbitrarily close to it. The note also computes the index of
the vertex set of a simplex plus a compact convex set above the level n - 1.

- `paper/main.tex`, [`paper/main.pdf`](paper/main.pdf) ([Zenodo version](https://doi.org/10.5281/zenodo.24604852)): the paper (amsart, compiled with pdflatex).
- `code/check_cover.py`: tests the identity S + t conv S = (1 + t) conv S on a grid in the plane for the examples named
  in the paper's data availability statement, confirming each uncovered grid point in exact rational arithmetic.
  Needs numpy: `python code/check_cover.py`.
- `SHA256SUMS`: checksums of the files above.
