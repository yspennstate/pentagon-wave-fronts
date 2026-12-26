# Wave fronts from the center of the regular pentagon become dense

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25091275.svg)](https://doi.org/10.5281/zenodo.25091275)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25091275

Current version on Zenodo: https://doi.org/10.5281/zenodo.25174101

Consider light emitted at time zero from the center of a regular pentagon with mirror walls, and let W_t be the set
of positions at time t of the rays that have not hit a corner. We prove that for every ε > 0 the set W_t is ε-dense
in the pentagon for all sufficiently large t. This answers, for the center of the regular pentagon, a question of Kang
and Knill, who conjectured density of wave fronts for all convex polygons and noted that already the regular pentagon
was open. The proof works on the double pentagon, whose horizontal direction splits it into two cylinders with
circumferences in the golden ratio. Rays of small slope that cross from one cylinder to the other can be steered to
any point by choosing how often they wind around each cylinder.

## Files

- `pentagon-wave-fronts.tex`, [`pentagon-wave-fronts.pdf`](pentagon-wave-fronts.pdf): the paper.
- `check_wavefront.py`: follows billiard trajectories in the pentagon directly and compares their endpoints with the
  cylinder construction. Run
  `python check_wavefront.py --seed 21021 --samples 24 --times 128.125 512.375 2048.625 4096.875 --window 8`;
  output in `output_check_wavefront.txt`. Standard library only, under a second.
