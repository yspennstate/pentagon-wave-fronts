# Wave fronts from the center of the regular pentagon become dense

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25091275.svg)](https://doi.org/10.5281/zenodo.25091275)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25091275

Light is emitted at time zero from the center of a regular pentagon with mirror walls. Let W_t be the set of
positions at time t of the rays that have not hit a corner. The paper proves that for every epsilon > 0 the set W_t
is epsilon-dense in the pentagon for all sufficiently large t. This is the case of the regular pentagon, from its
center, of the conjecture of Kang and Knill (Density of wave fronts, Math. Intelligencer 48 (2026); arXiv:2501.14611)
that wave fronts in every convex polygon become dense.

The proof uses the two horizontal cylinders of the double pentagon, whose circumferences are in the golden ratio, and
steers rays of small slope by the number of times they wind around each cylinder.

## Files

- `pentagon-wave-fronts.tex`, `pentagon-wave-fronts.pdf`: the paper.
- `check_wavefront.py`: follows billiard trajectories in the pentagon directly and compares their endpoints with the
  cylinder construction. Run
  `python check_wavefront.py --seed 21021 --samples 24 --times 128.125 512.375 2048.625 4096.875 --window 8`;
  output in `output_check_wavefront.txt`. Standard library only, under a second.
