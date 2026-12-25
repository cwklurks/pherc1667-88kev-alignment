# PHerc1667 (Scroll 4): the 20 surfaces of the 88 keV scan, moved onto their sheets

The published transform from the 88 keV scan (`20231107190228`, 3.24 µm) to the 53 keV scan (`20231117161658`, 7.91 µm) does not fit the scans. In 60 random places it was off by 0.08 mm in the middle case and by up to 0.2 mm. The 20 published surfaces for the 88 keV scan (`…-on-20231107190228-3.24um.tifxyz`) were moved there with it. So in most of the places we tested they do not follow their papyrus sheet in that scan.

**The error in the transform was found before us.** [Paul-G2](https://github.com/Paul-G2/VesuviusScrollAlignment) described it in June 2024 and published a better transform for the same two scans. We only learned of it on December 25, after publishing this page. Ours was made separately with another method. The two agree to 5 µm in the middle case and 13 µm at most, and both fit the scans equally well. The data catalogue still has the old transform, and the 20 surfaces were placed with it.

**What this adds:** the 20 surfaces in the right place, a measurement of what the error does to them and to the ink, and checks anyone can run.

**This folder has** a corrected transform, the [20 corrected surfaces](https://huggingface.co/datasets/connaaa/PHerc1667-88keV-surfaces) (700 MB), the script that made them, and three checks anyone can run.

![Ink at three places, read in the 88 keV scan along the published and the corrected surface, and the ink published by the team](ink.jpg)

*Three places on three segments, 1.6 × 2.3 cm each. The same public ink reader read the 88 keV scan along the published surface and along the corrected one. Along the published surface most of the letters are missing.*

## In short

| | published | Paul-G2, 2024 | ours |
|---|---:|---:|---:|
| **Scan against scan.** Error in 60 random places, median | 77 µm | **8 µm** | **8 µm** |
| the largest error | 201 µm | **18 µm** | **19 µm** |
| **The surfaces.** Match with the 53 keV scan, median of 37 patches | −.01 | not measured | **.69** |
| **The ink.** Match with the team's ink at three places where the error is large | .29&nbsp;to&nbsp;.38 | not measured | **.73&nbsp;to&nbsp;.75** |

**Contents:** [Why it matters](#why-it-matters) · [Results](#results) · [Why the landmarks do not show it](#why-the-landmarks-do-not-show-it) · [Use](#use) · [Limits](#limits)

## Why it matters

The 88 keV scan has voxels of 3.24 µm, the 53 keV scan 7.91 µm. With the corrected surfaces, the 20 traced segments of Scroll 4 can be read in the sharper scan too, and ink labels can be carried between the two. Mappings to the 2.4 µm and 1.1 µm scans that are chained through the published transform can inherit the error.

The published ink maps whose source scan is given do not use this scan, so they are not affected. With the correction, this scan can be used for ink: one more X-ray energy for a scroll whose ink is already mapped.

## Results

### Scan against scan

`check_registration.py` cuts random cubes out of the 53 keV scan and finds the same papyrus in the 88 keV scan by 3D correlation. These 60 cubes were drawn after the corrected transform was final, 40 over the whole scroll and 10 near each end:

![Error of the published and the corrected transform in each of the 60 cubes](cubes.png)

| fresh cubes | median | 90% below | largest |
|---|---:|---:|---:|
| published transform, 60 cubes | 77 µm | 135 µm | 201 µm |
| corrected transform, 59 cubes | **8 µm** | **11 µm** | **19 µm** |
| Paul-G2's transform of June 2024, 58 cubes | **8 µm** | **12 µm** | **18 µm** |

One voxel of the 53 keV scan is 7.9 µm, and the check moves in steps of one voxel. So the corrected median is one step. 58 of 59 cubes get closer. In the other one the published transform already fits, and the corrected one is off by one voxel. For one of the 60 cubes the script gives no result with the corrected transform, because too little of its surroundings lies inside the masked scan. Without that rule it matches at 0 µm. Paul-G2's transform was measured afterwards in the same 60 cubes. In two of them the match was not clear enough to count. The logs are in `logs/`.

### The surfaces

`check_meshes.py` reads patches along each surface in both scans. Four patches were drawn on each of the 20 surfaces. 43 of the 80 were left out, because at least one of the three pictures of the patch had less than 70% inside its masked scan. The other 37 are on 18 surfaces:

| match with the 53 keV scan (correlation, median) | patches | published | corrected |
|---|---:|---:|---:|
| surface was off by less than 40 µm | 10 | .10 | **.71** |
| off by 40 to 80 µm | 12 | −.04 | **.64** |
| off by more than 80 µm | 15 | −.01 | **.70** |

![Four patches of papyrus in the 53 keV scan, and in the 88 keV scan along the published and the corrected surface](meshes.png)

36 of the 37 get better, and none gets worse by more than .01. The last one stays the same (−.03) and shows only air in both.

### A second check, without a search

The cube check searches for the best match around each position. To make sure the search itself is not what makes the difference, both transforms were also compared at 24 more places without moving anything. At 15 of them at least 75% of the cube could be compared, and the corrected one matches better at all 15: median correlation .11 → .70 for the scan itself, .01 → .77 for its fine texture. With a limit of 50% it is better at 20 of 21, and one place with 74.6% favours the published one. `check_fixed.py` repeats this, and [FIXED.md](FIXED.md) describes it.

### The ink

Three windows were picked before any reading, by a script that looks only at the published ink (lines of writing across the whole window) and at the error of the surface (at least 70 µm across the sheet). They are the best three on different segments, so they show what the correction does where the error is large. Each was read once along both surfaces:

| window (segment, first row and column) | error across the sheet | published | corrected |
|---|---:|---:|---:|
| 20240304144031, 270, 1360 | 88 µm | .35 | **.73** |
| 20240304161941, 420, 3360 | 112 µm | .38 | **.75** |
| 20251208130119, 780, 80 | 71 µm | .29 | **.73** |

The score is the correlation with the team's ink, both smoothed by 0.1 mm. A shift of up to 0.25 mm was allowed for both surfaces, so that a displacement along the sheet alone does not count against the published one. The reader is [argus-v3-rot](https://huggingface.co/sgoutteb/argus-v3-rot), on the scan brought to 9.72 µm. It had seen ink maps of this scroll in training. That is the same for both surfaces, but it means this is no new reading of the text. The code for this reading is not in the folder. The numbers are in `logs/ink_test.json`.

## Why the landmarks do not show it

The published transform comes with 5 landmarks. All of them lie at y ≤ 1823 in the 53 keV scan, while the scroll reaches about y = 3000. They fit to 6 to 17 µm, so a check of the landmarks alone passes. The error grows with the distance from them. The published matrix also stretches space unevenly (1.024, 1.012 and 1.008 in its three main directions). The corrected one is more even (1.012, 1.012, 1.009). We do not know how the published one was made.

## Use

```
pip install numpy scipy numcodecs tifffile imagecodecs pillow
python correct_mesh.py PUBLISHED.tifxyz CORRECTED.tifxyz
python check_registration.py transform.json 40 7                 # the 60 cubes: 40 over the whole scroll,
python check_registration.py transform.json 10 8 0.0005 0.018    # 10 at one end,
python check_registration.py transform.json 10 9 0.982 0.9995    # 10 at the other
python check_fixed.py transform.json                             # 24 fixed places, 432 MB
python check_meshes.py PUBLISHED_FOLDER CORRECTED_FOLDER picture.png
```

`transform.json` has the format of the published one and can replace it.

## Limits

- The corrected surfaces keep every node of the published ones, also the few that lie outside the scan.
- It is one affine matrix fitted to 45 matches of the two scans. It does not model bending.
- It was fitted on matches between z 2112 and 9856 in the 53 keV scan, and checked between 1968 and 10288. The thin ends of the scroll beyond that are not checked.
- The masked 88 keV scan that our checks read has four bands without data, up to 1.7 mm high (nerln, [villa #3146](https://github.com/ScrollPrize/villa/issues/3146)). The surfaces run through them. There, read the original scan instead.
- Correcting the alignment does not correct the tracing. Where a surface was on the wrong layer in the 53 keV scan, it still is.

## Credits

First to find the error and to publish a better transform: [Paul-G2](https://github.com/Paul-G2/VesuviusScrollAlignment), June 2024 ([report](https://paul-g2.github.io/VesuviusScrollAlignment/report.pdf)). Scans, transforms, surfaces and ink maps: Vesuvius Challenge open data, CC BY-NC 4.0. Ink reader: argus-v3-rot (sgoutteb), MIT. The corrected surfaces are derived from them and carry the same licence. The code is MIT.
