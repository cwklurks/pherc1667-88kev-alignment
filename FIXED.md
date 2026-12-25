# PHerc1667 at 24 fixed positions

This extra alignment check uses only two CT volumes and the two matrices. Each 53 keV voxel is mapped to a 3D coordinate of the 88 keV volume. Both comparisons use the same fixed sites and the same common mask. There is no local shift adjustment and no surface input.

With Python 3, NumPy and SciPy, put [check_fixed.py](check_fixed.py) next to the corrected `transform.json`. For one site (18 MiB), then all sites (432 MiB), run

```sh
python check_fixed.py transform.json --case 3
python check_fixed.py transform.json > measured.csv
```

The table goes to standard output, the summary to standard error. [fixed.csv](fixed.csv) has the expected results. Tiny differences in the correlations are possible with different numerical libraries. Use a fresh filename for a repeat run. No cache is created. To use local bytes instead, pass `--blocks DIRECTORY`. The paths under it must be `F0/z_y_x.raw` for the 53 keV data and `M0/z_y_x.raw` for 88 keV, where z, y and x are the zero-based chunk indices. Each file contains one complete uncompressed 128³ uint8 chunk in C order. The input digest in the code covers all nine chunks of a site. An absent or changed block stops the run.

## What was fixed in advance

The two affines map 88 keV to 53 keV voxel coordinates. The first is the [published r1 transform](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/transforms/20231107190228-to-20231117161658-r1/fit/transform.json). The second has file SHA-256 `8862af8a8b7c297c164041b3813cc1a45d1312ecb63e6562b899e21f6c99613b`. This test uses fixed sites, not a fresh draw each time.

A 48-site pilot was used to refine the mask. Treating every zero as a missing voxel left only three pilot sites with enough common coverage. The updated rule allows isolated zeros, which are common in these CT arrays. It excludes a voxel if a 3³ all-zero neighborhood has its center within three voxels along each axis. The rule and the 75% threshold were set before measuring the 24 new sites in this table.

Two locations were selected per combination of four equal intervals between z 1968 and 10288 in the 53 keV scan and three predicted distances between the two mapped centers (<40, 40 to <100, ≥100 µm, using 3.24 µm per voxel). Candidates came from the eroded level-5 nonzero mask, with block geometry chosen to limit downloads. Selection used seed 74001667 and required at least 160 voxels on one axis between centers and away from fit, earlier test and pilot sites. No rejected site was replaced. These bins deliberately give weight to large displacements. The test does not estimate the fraction of the whole scroll affected.

## Measurement and limitations

The [53 keV volume](https://data.aws.ash2txt.org/samples/PHerc1667/volumes/20231117161658-7.910um-53keV-masked.zarr/0/.zarray) supplies a 52³ voxel cube at each center. An eight-chunk box in the [88 keV volume](https://data.aws.ash2txt.org/samples/PHerc1667/volumes/20231107190228-3.240um-88keV-masked.zarr/0/.zarray) supplies a common crop around the midpoint of the two predicted positions. Smooth the latter with a Gaussian of standard deviation one native voxel, then interpolate trilinearly under each inverse affine. Compare intensity and the difference of Gaussian blurs with standard deviations 0.8 and 3.2 fixed voxels. Smoothing is normalized by valid support. Retain the central 40³ and require valid fractions of at least .95 locally, .99 at the smaller scale and .97 at the larger scale, simultaneously for all three images. Coverage is the share of these 64,000 positions retained. The score is the Pearson correlation over the retained positions.

At the 75% cutoff, 15 of 24 sites qualify. All 15 improve in both scores. Median intensity correlation rises from .105810 to .704860 and median texture correlation from .010419 to .768556. At 50% coverage, 20 of 21 improve. Site 1 at (2993, 606, 2983) has 74.61% common coverage and favors the old alignment. Its texture score goes from .823 to .756. With no coverage cutoff, 23 of 24 improve in texture. The table retains all nine excluded rows. The samples are small, and low coverage makes the estimated correlations less reliable. This checks registration at these locations. It cannot establish the accuracy of the traced surfaces or of a reading of the text.

Data and published transform from the Vesuvius Challenge public data. No voxel arrays are included here.
