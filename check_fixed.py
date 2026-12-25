"""Compare both PHerc1667 transformations at fixed positions, with no shift search.

python check_fixed.py transform.json
Requires numpy and scipy. Reads 432 MiB from the two public level-zero Zarr
arrays, 18 MiB per site. No mesh, ink labels or other scripts are involved.
The 24 sites were locked after developing the mask on a separate pilot.
Each line includes x, y, z in the 53 keV scan and the digest of the nine
input chunks in order (one fixed, then eight moving in z, y, x order).
"""

import argparse
import gzip
import hashlib
import itertools
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi


ROOT = "https://data.aws.ash2txt.org/samples/PHerc1667/volumes/"
VOLUMES = {
    "F0": "20231117161658-7.910um-53keV-masked.zarr/0/",
    "M0": "20231107190228-3.240um-88keV-masked.zarr/0/",
}
# PHerc1667/transforms/20231107190228-to-20231117161658-r1/fit/transform.json
PUBLISHED = np.array([
    [0.4155922380047027, 0.003183129908139097, -0.0008521399929353689, 69.06699837569994],
    [0.0003993645079494003, 0.41809799461101, 0.0030482254825336804, -60.87277464176055],
    [0.0021139334228769953, -0.00018336409867937136, 0.41337991244719396, 58.3979422734862],
])
SITES = [
    ((611, 1829, 2229), "adde50b771e5602a474716fa83b5a836c9824e102b3575b00dd9a0424628480a"),
    ((2993, 606, 2983), "29b5fb9e5ecbc27449fc5bdf3b71045910b3728c0537535d1c2c8041348ab8db"),
    ((825, 2368, 3234), "30ae98c9107b8e7b276948509a4bbc47997da48b99cffc7271c269802cca810a"),
    ((1831, 1888, 3292), "fc8d43386fdae397aa48b9fd400c079c1c25d70e0438816a8baaa1c55e1b07ab"),
    ((1463, 2745, 3922), "f91eda558cead72752bed887a62460b2102bc4a90c027a1ec3329255718c66f6"),
    ((1995, 2633, 3131), "b8935da8efb26af837817ada49a8141addd4fc2f283d56d4e6cc639911384ea6"),
    ((2353, 939, 4832), "b4f3462709cd70c81b313b1cbc474566a9d54653be3edad355fb3ba5c1cb56e1"),
    ((1875, 1375, 6045), "e2fe8666ce35720c74c7182bf62610c65e39c3f73efeb3e756ab58a7c2107ef3"),
    ((2780, 1584, 5677), "736762884933850f4575aad7946b86db4784182a4bac77d456fb69efde1bd5b0"),
    ((1244, 2224, 5458), "a205d56e8d3da8eb7eac4fa87979cbc69593cf40c61507bafd2ca744f51e1d17"),
    ((2783, 2009, 5570), "271780fa3fb8992e34d611bac2d6109b9bfab30a65a9c90fa617ceca4a75c170"),
    ((2732, 1840, 4142), "0d1a365a38093c4c20f72c04bb6c87fb7b4b0d8b98d79749e86fe6aa1833f9a6"),
    ((1714, 1435, 7102), "252b4a379c5e7eb3f14be16f0cbe45065513fcb55674e6a90b215489ce3c6f61"),
    ((548, 1862, 6991), "0cd54ff5a970125a251f34b37768f8d58240e29d8b966c84566a179501ac8b40"),
    ((1874, 1704, 7367), "de4aee7bba65cd29546aaa4aaaf3d0980048ea969849fcba5333e05635549211"),
    ((2459, 1376, 6365), "1fea426ce6f75fc8ec8905e3db05d984c04950a4c38cdfc34edd92f551c1bcc8"),
    ((1720, 2718, 7627), "4d9e0afec21dbfbb7efc28602c52939e4c767f3ed528507fa4d0c31ad87e4493"),
    ((2620, 1860, 6946), "7eea2bfbf9ef83d46c6068970a2656126a20275055ce2052c1233d6dfeba5e7d"),
    ((807, 1611, 9162), "b49f2d90f195e05e533ac14d9b32603f0466cf449c1a6d1ef55a09ee6e0d5ba6"),
    ((593, 1505, 9267), "9def8071bcdf7aa3c844015c8cf1b4d6fc96cea6a06d2c57c8fbfb989133cae8"),
    ((438, 1981, 8630), "de4c28a4b943fd9e4cb94516b8875ef2fb48de0ec53c35fbe122ed9d582f1009"),
    ((1977, 1713, 8796), "dc8aedd531ed41d4b2831d5e037b3371fc331218e79e3fbddde152fd2d2075d5"),
    ((2617, 2466, 9800), "10af725bcaa753d274dd8bc77d3720481881bdedc630b0271d476b2722c10134"),
    ((1076, 2467, 9795), "39bd21de552d9c072855724d4089bd826cb700b22514052bf65247e44f849827"),
]


def block(scan, index, local, checksum):
    """Read one uncompressed C-order uint8 chunk. Never fill absent data."""
    parts = list(map(str, index))
    if local is None:
        url = ROOT + VOLUMES[scan] + "/".join(parts)
        req = urllib.request.Request(url, headers={"Accept-Encoding": "identity"})
        with urllib.request.urlopen(req, timeout=90) as response:
            data = response.read()
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
    else:
        data = (local / scan / ("_".join(parts) + ".raw")).read_bytes()
    if len(data) != 128**3:
        raise ValueError(f"unexpected chunk length in {scan} {parts}")
    checksum.update(data)
    return np.frombuffer(data, dtype=np.uint8).reshape(128, 128, 128)


def inverse(matrix, xyz):
    return np.linalg.solve(matrix[:, :3], (xyz - matrix[:, 3]).T).T


def mask(image):
    # Allow clipped isolated zeros. Exclude entirely empty 3-cubes plus a 3-voxel margin.
    maxima = ndi.maximum_filter(image, size=3)
    return (ndi.minimum_filter(maxima, size=7) > 0).astype(np.float32)


def smooth(image, support, sigma):
    mass = ndi.gaussian_filter(support, sigma)
    value = ndi.gaussian_filter(image * support, sigma)
    return value / np.maximum(mass, 1e-5), mass


def features(intensity, support):
    valid = (support >= 0.95).astype(np.float32)
    near, n = smooth(intensity, valid, 0.8)
    far, f = smooth(intensity, valid, 3.2)
    ok = (valid > 0) & (n >= 0.99) & (f >= 0.97)
    core = np.s_[6:-6, 6:-6, 6:-6]
    return intensity[core], (near - far)[core], ok[core]


def corr(a, b, valid):
    x = a[valid].astype(float)
    y = b[valid].astype(float)
    if not len(x):
        return np.nan
    x -= x.mean()
    y -= y.mean()
    den = np.sqrt((x @ x) * (y @ y))
    return (x @ y) / den if den > 1e-10 else np.nan


def measure(site, corrected, local):
    xyz, expected = SITES[site]
    fixed = np.array(xyz)
    matrices = (PUBLISHED, corrected)
    check = hashlib.sha256()
    zyx = fixed[::-1]
    f = block("F0", zyx // 128, local, check)
    crop = tuple(slice(i - 26, i + 26) for i in zyx % 128)
    f = f[crop].astype(np.float32)
    if f.shape != (52, 52, 52):
        raise ValueError("unexpected fixed block boundary")
    ref = features(f, mask(f))

    # The midpoint determines which eight blocks to read. Neither transform is fitted.
    mid = np.mean([inverse(m, fixed) for m in matrices], axis=0)[::-1]
    first = np.rint(mid / 128).astype(int) - 1
    mov = np.empty((256, 256, 256), np.uint8)
    for idx in itertools.product(range(2), repeat=3):
        tile = tuple(slice(i * 128, (i + 1) * 128) for i in idx)
        mov[tile] = block("M0", first + idx, local, check)
    if check.hexdigest() != expected:
        raise ValueError(f"input bytes changed at site {site}")
    origin = np.rint(mid).astype(int) - 122
    tile = tuple(slice(i, i + 245) for i in origin - first * 128)
    crop = mov[tile]
    if crop.shape != (245, 245, 245):
        raise ValueError("unexpected moving block boundary")
    image, support = smooth(crop.astype(np.float32), mask(crop), 1.0)

    offsets = np.moveaxis(np.mgrid[-26:26, -26:26, -26:26], 0, -1)
    points = (fixed + offsets[..., ::-1]).reshape(-1, 3)
    output = []
    for matrix in matrices:
        q = inverse(matrix, points)[:, ::-1] - origin
        if q.min() < 4 or q.max() > 240:
            raise ValueError("sampling outside common field")
        coords = q.T.reshape(3, 52, 52, 52)
        output.append(features(*(ndi.map_coordinates(x, coords, order=1)
                                  for x in (image, support))))
    valid = ref[2] & output[0][2] & output[1][2]
    scores = [corr(ref[k], arm[k], valid) for k in (0, 1) for arm in output]
    return valid.mean(), scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("transform", type=Path, help="corrected transform.json")
    parser.add_argument("--case", type=int, choices=range(len(SITES)), help="inspect a single site")
    parser.add_argument("--blocks", type=Path, help="offline directory with F0/z_y_x.raw and M0/z_y_x.raw")
    args = parser.parse_args()
    corrected = np.array(json.loads(args.transform.read_text())["transformation_matrix"], dtype=float)
    if corrected.shape != (3, 4) or not np.isfinite(corrected).all():
        parser.error("expected a finite 3 by 4 transformation_matrix")
    sites = range(len(SITES)) if args.case is None else [args.case]
    kept = []
    print("site,x,y,z,coverage,accepted,old_intensity,new_intensity,old_texture,new_texture")
    for i in sites:
        coverage, scores = measure(i, corrected, args.blocks)
        accept = coverage >= 0.75
        if accept:
            if not np.isfinite(scores).all():
                raise ValueError(f"undefined correlation at site {i}")
            kept.append(scores)
        print(i, *SITES[i][0], coverage, int(accept), *scores, sep=",", flush=True)
    print(f"{len(kept)} of {len(sites)} sites have at least 75% common support.", file=sys.stderr)
    if kept:
        for name, (old, new) in zip(("intensity", "texture"), np.array(kept).T.reshape(2, 2, -1)):
            print(f"{name} median {np.median(old):.6f} -> {np.median(new):.6f}, "
                  f"{(new > old).sum()} improved", file=sys.stderr)


if __name__ == "__main__":
    main()
