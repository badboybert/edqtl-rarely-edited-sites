# Post hoc descriptives (written by scripts/04_posthoc.py; not pre-registered; made after the rule results had been seen)

Author: Bertrand Chin-Ming Tan

## 1. Opposite-sign share by sign of b, two-sided

V1, |b/SE| >= 1.96: b > 0 1696/2972 (0.571); b < 0 738/958 (0.770); odds ratio 0.396, two-sided Fisher P = 9.13e-30
V1, all: b > 0 5539/7513 (0.737); b < 0 3206/3824 (0.838); odds ratio 0.541, two-sided Fisher P = 3.93e-35
V2, |b/SE| >= 1.96: b > 0 1459/2753 (0.530); b < 0 724/945 (0.766); odds ratio 0.344, two-sided Fisher P = 7.44e-39
V2, all: b > 0 5374/7369 (0.729); b < 0 3468/4070 (0.852); odds ratio 0.468, two-sided Fisher P = 2.41e-53
V3, |b/SE| >= 1.96: b > 0 618/1663 (0.372); b < 0 5356/5799 (0.924); odds ratio 0.049, two-sided Fisher P = 0
V3, all: b > 0 1614/3290 (0.491); b < 0 7131/8047 (0.886); odds ratio 0.124, two-sided Fisher P = 0
V4, |b/SE| >= 1.96: b > 0 665/1599 (0.416); b < 0 2321/2737 (0.848); odds ratio 0.128, two-sided Fisher P = 7.62e-192
V4, all: b > 0 2931/4497 (0.652); b < 0 5878/6913 (0.850); odds ratio 0.330, two-sided Fisher P = 4.24e-132

## 2. Opposite-sign share by editing level and by missingness (pairs with a matrix row: 11633)

| stratum | pairs | opposite sign | share |
|---|---|---|---|
| median editing ratio = 0 | 7567 | 6998 | 0.925 |
| median editing ratio > 0 | 4066 | 2029 | 0.499 |
| mean editing ratio in [0.00, 0.01) | 6755 | 6329 | 0.937 |
| mean editing ratio in [0.01, 0.05) | 1828 | 1355 | 0.741 |
| mean editing ratio in [0.05, 0.20) | 1711 | 819 | 0.479 |
| mean editing ratio in [0.20, 1.01) | 1339 | 524 | 0.391 |
| share of measured samples with ratio 0 in [0.00, 0.50) | 4060 | 2024 | 0.499 |
| share of measured samples with ratio 0 in [0.50, 0.80) | 1671 | 1453 | 0.870 |
| share of measured samples with ratio 0 in [0.80, 0.95) | 2580 | 2422 | 0.939 |
| share of measured samples with ratio 0 in [0.95, 1.01) | 3322 | 3128 | 0.942 |
| missing fraction quartile 1 (0.00 to 0.07) | 2906 | 2298 | 0.791 |
| missing fraction quartile 2 (0.07 to 0.25) | 2909 | 2419 | 0.832 |
| missing fraction quartile 3 (0.25 to 0.51) | 2909 | 2275 | 0.782 |
| missing fraction quartile 4 (0.51 to 0.90) | 2909 | 2035 | 0.700 |
| median = 0, missing fraction quartile 1 | 1824 | 1715 | 0.940 |
| median = 0, missing fraction quartile 2 | 2072 | 1975 | 0.953 |
| median = 0, missing fraction quartile 3 | 2013 | 1843 | 0.916 |
| median = 0, missing fraction quartile 4 | 1658 | 1465 | 0.884 |
| median > 0, missing fraction quartile 1 | 1082 | 583 | 0.539 |
| median > 0, missing fraction quartile 2 | 837 | 444 | 0.530 |
| median > 0, missing fraction quartile 3 | 896 | 432 | 0.482 |
| median > 0, missing fraction quartile 4 | 1251 | 570 | 0.456 |

Median 0 versus median > 0: odds ratio 12.35, two-sided Fisher P = 0. Opposite share at median > 0 against one half: two-sided binomial P = 0.913.
Cluster level, median = 0: opposite 4582, same 381, tied 16.
Cluster level, median > 0: opposite 1416, same 1395, tied 78.

| tissue | median = 0: opposite/pairs (share) | median > 0: opposite/pairs (share) |
|---|---|---|
| Adipose-Subcutaneous | 1527/1707 (0.895) | 460/997 (0.461) |
| Adipose-Visceral-Omentum | 919/989 (0.929) | 216/408 (0.529) |
| Artery-Aorta | 676/724 (0.934) | 273/532 (0.513) |
| Artery-Tibial | 940/1056 (0.890) | 416/849 (0.490) |
| Heart-Atrial-Appendage | 674/709 (0.951) | 93/201 (0.463) |
| Heart-Left-Ventricle | 531/557 (0.953) | 47/131 (0.359) |
| Liver | 182/184 (0.989) | 62/99 (0.626) |
| Pancreas | 670/710 (0.944) | 121/242 (0.500) |
| Whole-Blood | 879/931 (0.944) | 341/607 (0.562) |

Manuscript set (713 pairs; 701 with a matrix row): median = 0, 376/411 opposite; median > 0, 182/290 opposite.

## 3. Opposite-sign share by median editing ratio and sign of b

| stratum | pairs | opposite sign | share |
|---|---|---|---|
| V1, median = 0, b > 0 | 4889 | 4484 | 0.917 |
| V1, median = 0, b < 0 | 2382 | 2232 | 0.937 |
| V1, median > 0, b > 0 | 2624 | 1055 | 0.402 |
| V1, median > 0, b < 0 | 1442 | 974 | 0.675 |
| V3, median = 0, b > 0 | 955 | 747 | 0.782 |
| V3, median = 0, b < 0 | 6316 | 5969 | 0.945 |
| V3, median > 0, b > 0 | 2335 | 867 | 0.371 |
| V3, median > 0, b < 0 | 1731 | 1162 | 0.671 |

## 4. Sign of the observed slope against +b*a (the association expected if the phenotype were NOT adjusted for expression and editing tracked expression across samples)

V1: sign(obs) = sign(+b*a) at 5180/11337 (0.457); median |obs|/|b*a| = 10.0; median |b*a| = 0.025
V2: sign(obs) = sign(+b*a) at 5463/11439 (0.478); median |obs|/|b*a| = 10.6; median |b*a| = 0.023
V3: sign(obs) = sign(+b*a) at 8807/11337 (0.777); median |obs|/|b*a| = 5.6; median |b*a| = 0.044
V4: sign(obs) = sign(+b*a) at 7444/11410 (0.652); median |obs|/|b*a| = 12.1; median |b*a| = 0.021

## 5. |b| needed for -b*a/sqrt(1-b^2) to equal the observed slope

Genome-wide (V1 pairs, n = 11337): median needed |b| = 0.571 (quartiles 0.350 to 0.815); median estimated |b| = 0.075; estimated |b| reaches the needed value at 154 pairs (0.014); of those, 56 also have the predicted sign.
TRAP1 site, subcutaneous adipose: needed b = 0.303; estimated b and 95% CI: V1 0.095 (0.006 to 0.184); V2 0.110 (0.021 to 0.199); V3 -0.036 (-0.117 to 0.046); V4 0.015 (-0.067 to 0.096).
