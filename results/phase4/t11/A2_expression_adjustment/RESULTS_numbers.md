# Numbers (written by scripts/03_analyze.py; do not edit by hand)

Author: Bertrand Chin-Ming Tan

## Coverage by tissue

| tissue | sites tested (.edsite) | significant sites | host from project strand-aware tables | host from GTF unique-span rule | lead is a significant host-gene eQTL | matrix samples | with TPM |
|---|---|---|---|---|---|---|---|
| Adipose-Subcutaneous | 73822 | 7090 | 5903 | 256 | 2731 | 581 | 581 |
| Adipose-Visceral-Omentum | 62357 | 4154 | 3450 | 132 | 1408 | 469 | 469 |
| Artery-Aorta | 60113 | 3861 | 3241 | 129 | 1290 | 387 | 387 |
| Artery-Tibial | 55813 | 5467 | 4632 | 166 | 1925 | 584 | 584 |
| Heart-Atrial-Appendage | 50828 | 2807 | 2255 | 136 | 927 | 372 | 372 |
| Heart-Left-Ventricle | 39123 | 1997 | 1648 | 92 | 690 | 386 | 386 |
| Liver | 48456 | 1663 | 1309 | 88 | 305 | 208 | 208 |
| Pancreas | 49846 | 2711 | 2244 | 121 | 1000 | 305 | 305 |
| Whole-Blood | 32785 | 3859 | 3252 | 167 | 1538 | 670 | 670 |

Genome-wide set (significant site, lead is a significant eQTL of the host gene, same tissue): 11814 site-tissue pairs, 6253 unique sites, 7719 clusters (tissue, host gene, lead); 11302 with a strand-aware host, 512 with the GTF unique-span host; 11633 have a row in the editing matrix.

## Opposite-sign share (edQTL slope versus host-gene eQTL slope of the same lead variant)

| set | pairs | same sign | opposite sign | opposite share |
|---|---|---|---|---|
| manuscript set, keys of results/phase3/xref/orientation_anchor_pairs.tsv | 713 | 148 | 565 | 0.792 |
| manuscript set, re-derived here (screen-associated site, its screen tissue, strand-aware host, lead is a host eQTL) | 713 | 148 | 565 | 0.792 |
| genome-wide, all | 11814 | 2680 | 9134 | 0.773 |
| genome-wide, strand-aware host | 11302 | 2552 | 8750 | 0.774 |
| genome-wide, GTF unique-span host | 512 | 128 | 384 | 0.750 |
| genome-wide, alternative allele minor | 8568 | 1989 | 6579 | 0.768 |
| genome-wide, alternative allele major | 3246 | 691 | 2555 | 0.787 |
| genome-wide, Adipose-Subcutaneous | 2731 | 730 | 2001 | 0.733 |
| genome-wide, Adipose-Visceral-Omentum | 1408 | 268 | 1140 | 0.810 |
| genome-wide, Artery-Aorta | 1290 | 325 | 965 | 0.748 |
| genome-wide, Artery-Tibial | 1925 | 563 | 1362 | 0.708 |
| genome-wide, Heart-Atrial-Appendage | 927 | 148 | 779 | 0.840 |
| genome-wide, Heart-Left-Ventricle | 690 | 111 | 579 | 0.839 |
| genome-wide, Liver | 305 | 49 | 256 | 0.839 |
| genome-wide, Pancreas | 1000 | 168 | 832 | 0.832 |
| genome-wide, Whole-Blood | 1538 | 318 | 1220 | 0.793 |

Cluster level (one vote per tissue, host gene and lead): opposite 5865, same 1727, tied 127.
Manuscript count re-derived: 713 pairs, 148 same sign (project table: 713 rows); re-derived key set identical to the project table: True; slopes and leads identical: True.

## Rules, scope = genomewide (11814 pairs; 11633 with a matrix row)

| quantity | V1 | V2 | V3 | V4 |
|---|---|---|---|---|
| n_pairs | 11337 | 11439 | 11337 | 11410 |
| sign_match | 6157 | 5976 | 2530 | 3966 |
| sign_match_share | 0.543 | 0.522 | 0.223 | 0.348 |
| sign_binom_p | 2.32e-20 | 8.43e-07 | 1 | 1 |
| cl_voting | 7029 | 7052 | 7199 | 7122 |
| cl_match | 3762 | 3662 | 1554 | 2383 |
| cl_match_share | 0.535 | 0.519 | 0.216 | 0.335 |
| cl_binom_p | 1.88e-09 | 0.000624 | 1 | 1 |
| R1a | no | no | no | no |
| bsig_n_bpos | 2972 | 2753 | 1663 | 1599 |
| bsig_opp_bpos | 1696 | 1459 | 618 | 665 |
| bsig_opp_share_bpos | 0.571 | 0.53 | 0.372 | 0.416 |
| bsig_n_bneg | 958 | 945 | 5799 | 2737 |
| bsig_opp_bneg | 738 | 724 | 5356 | 2321 |
| bsig_same_share_bneg | 0.23 | 0.234 | 0.0764 | 0.152 |
| bsig_fisher_p | 1 | 1 | 1 | 1 |
| R1b | no | no | no | no |
| R1 | no | no | no | no |
| ball_n_bpos | 7513 | 7369 | 3290 | 4497 |
| ball_opp_bpos | 5539 | 5374 | 1614 | 2931 |
| ball_n_bneg | 3824 | 4070 | 8047 | 6913 |
| ball_opp_bneg | 3206 | 3468 | 7131 | 5878 |
| ball_fisher_p | 1 | 1 | 1 | 1 |
| median_ratio | 2.05 | 1.55 | -2.14 | -4.05 |
| slope_origin | -0.291 | -0.397 | -0.874 | -1.71 |
| slope_ci_lo | -0.462 | -0.558 | -0.926 | -1.88 |
| slope_ci_hi | -0.108 | -0.228 | -0.83 | -1.55 |
| spearman_abs | 0.264 | 0.271 | -0.0808 | 0.222 |
| spearman_abs_p_one_sided | 1.4e-180 | 6.92e-192 | 1 | 3.12e-127 |
| R2 | no | no | no | no |
| median_abs_ratio_signmatch | 8.97 | 9.82 | 15.8 | 16.6 |
| R3 | yes | yes | yes | yes |
| median_abs_obs | 0.246 | 0.246 | 0.246 | 0.246 |
| median_abs_pred | 0.0251 | 0.0235 | 0.0453 | 0.0207 |
| median_abs_b | 0.0746 | 0.07 | 0.143 | 0.0658 |
| median_abs_a | 0.346 | 0.347 | 0.346 | 0.347 |
| share_pred_ge_half_obs_and_match | 0.0406 | 0.0406 | 0.00864 | 0.0107 |
| share_abs_ratio_gt2_all | 0.927 | 0.927 | 0.728 | 0.935 |
| outcome | C | C | C | C |

## Rules, scope = genomewide_strand_aware_host (11302 pairs; 11134 with a matrix row)

| quantity | V1 | V2 | V3 | V4 |
|---|---|---|---|---|
| n_pairs | 10848 | 10945 | 10848 | 10921 |
| sign_match | 5911 | 5734 | 2415 | 3816 |
| sign_match_share | 0.545 | 0.524 | 0.223 | 0.349 |
| sign_binom_p | 4.46e-21 | 3.01e-07 | 1 | 1 |
| cl_voting | 6730 | 6751 | 6894 | 6814 |
| cl_match | 3613 | 3516 | 1494 | 2297 |
| cl_match_share | 0.537 | 0.521 | 0.217 | 0.337 |
| cl_binom_p | 7.87e-10 | 0.000327 | 1 | 1 |
| R1a | no | no | no | no |
| bsig_n_bpos | 2862 | 2652 | 1612 | 1546 |
| bsig_opp_bpos | 1637 | 1407 | 603 | 643 |
| bsig_opp_share_bpos | 0.572 | 0.531 | 0.374 | 0.416 |
| bsig_n_bneg | 911 | 893 | 5535 | 2600 |
| bsig_opp_bneg | 702 | 684 | 5120 | 2206 |
| bsig_same_share_bneg | 0.229 | 0.234 | 0.075 | 0.152 |
| bsig_fisher_p | 1 | 1 | 1 | 1 |
| R1b | no | no | no | no |
| R1 | no | no | no | no |
| ball_n_bpos | 7204 | 7068 | 3170 | 4344 |
| ball_opp_bpos | 5322 | 5163 | 1557 | 2840 |
| ball_n_bneg | 3644 | 3877 | 7678 | 6577 |
| ball_opp_bneg | 3055 | 3306 | 6820 | 5601 |
| ball_fisher_p | 1 | 1 | 1 | 1 |
| median_ratio | 2.07 | 1.57 | -2.14 | -4 |
| slope_origin | -0.28 | -0.389 | -0.886 | -1.72 |
| slope_ci_lo | -0.467 | -0.569 | -0.937 | -1.89 |
| slope_ci_hi | -0.0926 | -0.218 | -0.842 | -1.54 |
| spearman_abs | 0.266 | 0.272 | -0.0811 | 0.221 |
| spearman_abs_p_one_sided | 1.98e-175 | 6.95e-186 | 1 | 2.09e-121 |
| R2 | no | no | no | no |
| median_abs_ratio_signmatch | 8.89 | 9.74 | 15.6 | 16.4 |
| R3 | yes | yes | yes | yes |
| median_abs_obs | 0.247 | 0.246 | 0.247 | 0.246 |
| median_abs_pred | 0.0254 | 0.0238 | 0.0458 | 0.0209 |
| median_abs_b | 0.0748 | 0.0702 | 0.143 | 0.0655 |
| median_abs_a | 0.348 | 0.349 | 0.348 | 0.349 |
| share_pred_ge_half_obs_and_match | 0.0412 | 0.0413 | 0.00903 | 0.0111 |
| share_abs_ratio_gt2_all | 0.926 | 0.926 | 0.726 | 0.934 |
| outcome | C | C | C | C |

## Rules, scope = genomewide_gtf_host (512 pairs; 499 with a matrix row)

| quantity | V1 | V2 | V3 | V4 |
|---|---|---|---|---|
| n_pairs | 489 | 494 | 489 | 489 |
| sign_match | 246 | 242 | 115 | 150 |
| sign_match_share | 0.503 | 0.49 | 0.235 | 0.307 |
| sign_binom_p | 0.464 | 0.69 | 1 | 1 |
| cl_voting | 372 | 375 | 379 | 373 |
| cl_match | 186 | 183 | 79 | 107 |
| cl_match_share | 0.5 | 0.488 | 0.208 | 0.287 |
| cl_binom_p | 0.521 | 0.697 | 1 | 1 |
| R1a | no | no | no | no |
| bsig_n_bpos | 110 | 101 | 51 | 53 |
| bsig_opp_bpos | 59 | 52 | 15 | 22 |
| bsig_opp_share_bpos | 0.536 | 0.515 | 0.294 | 0.415 |
| bsig_n_bneg | 47 | 52 | 264 | 137 |
| bsig_opp_bneg | 36 | 40 | 236 | 115 |
| bsig_same_share_bneg | 0.234 | 0.231 | 0.106 | 0.161 |
| bsig_fisher_p | 0.998 | 0.999 | 1 | 1 |
| R1b | no | no | no | no |
| R1 | no | no | no | no |
| ball_n_bpos | 309 | 301 | 120 | 153 |
| ball_opp_bpos | 217 | 211 | 57 | 91 |
| ball_n_bneg | 180 | 193 | 369 | 336 |
| ball_opp_bneg | 151 | 162 | 311 | 277 |
| ball_fisher_p | 1 | 1 | 1 | 1 |
| median_ratio | 1.14 | -0.677 | -2.21 | -5.86 |
| slope_origin | -0.516 | -0.558 | -0.678 | -1.63 |
| slope_ci_lo | -0.787 | -0.81 | -0.895 | -2.44 |
| slope_ci_hi | -0.237 | -0.292 | -0.564 | -1.18 |
| spearman_abs | 0.215 | 0.23 | -0.0814 | 0.228 |
| spearman_abs_p_one_sided | 7.85e-07 | 1.14e-07 | 0.964 | 1.76e-07 |
| R2 | no | no | no | no |
| median_abs_ratio_signmatch | 11.1 | 13.1 | 23.2 | 18.6 |
| R3 | yes | yes | yes | yes |
| median_abs_obs | 0.237 | 0.237 | 0.237 | 0.237 |
| median_abs_pred | 0.0194 | 0.0184 | 0.037 | 0.0184 |
| median_abs_b | 0.0733 | 0.0652 | 0.146 | 0.0706 |
| median_abs_a | 0.262 | 0.262 | 0.262 | 0.262 |
| share_pred_ge_half_obs_and_match | 0.0266 | 0.0243 | 0 | 0.00204 |
| share_abs_ratio_gt2_all | 0.945 | 0.943 | 0.753 | 0.955 |
| outcome | C | C | C | C |

## Rules, scope = manuscript_713 (713 pairs; 701 with a matrix row)

| quantity | V1 | V2 | V3 | V4 |
|---|---|---|---|---|
| n_pairs | 691 | 692 | 691 | 694 |
| sign_match | 351 | 341 | 170 | 246 |
| sign_match_share | 0.508 | 0.493 | 0.246 | 0.354 |
| sign_binom_p | 0.352 | 0.662 | 1 | 1 |
| cl_voting | 451 | 448 | 463 | 458 |
| cl_match | 236 | 230 | 120 | 167 |
| cl_match_share | 0.523 | 0.513 | 0.259 | 0.365 |
| cl_binom_p | 0.173 | 0.302 | 1 | 1 |
| R1a | no | no | no | no |
| bsig_n_bpos | 114 | 114 | 63 | 64 |
| bsig_opp_bpos | 69 | 68 | 28 | 34 |
| bsig_opp_share_bpos | 0.605 | 0.596 | 0.444 | 0.531 |
| bsig_n_bneg | 75 | 73 | 384 | 223 |
| bsig_opp_bneg | 64 | 61 | 349 | 189 |
| bsig_same_share_bneg | 0.147 | 0.164 | 0.0911 | 0.152 |
| bsig_fisher_p | 1 | 1 | 1 | 1 |
| R1b | no | no | no | no |
| R1 | no | no | no | no |
| ball_n_bpos | 386 | 376 | 159 | 217 |
| ball_opp_bpos | 297 | 287 | 93 | 160 |
| ball_n_bneg | 305 | 316 | 532 | 477 |
| ball_opp_bneg | 251 | 262 | 455 | 391 |
| ball_fisher_p | 0.966 | 0.987 | 1 | 0.995 |
| median_ratio | 1.4 | -1.21 | -1.85 | -3.63 |
| slope_origin | -0.202 | -0.202 | -0.738 | -1.67 |
| slope_ci_lo | -0.733 | -0.748 | -0.857 | -2.06 |
| slope_ci_hi | 0.391 | 0.373 | -0.639 | -1.3 |
| spearman_abs | 0.128 | 0.113 | -0.314 | 0.0642 |
| spearman_abs_p_one_sided | 0.000367 | 0.0015 | 1 | 0.0455 |
| R2 | no | no | no | no |
| median_abs_ratio_signmatch | 11.1 | 11.3 | 20.9 | 17.8 |
| R3 | yes | yes | yes | yes |
| median_abs_obs | 0.244 | 0.244 | 0.244 | 0.244 |
| median_abs_pred | 0.0194 | 0.0181 | 0.0295 | 0.0171 |
| median_abs_b | 0.066 | 0.0646 | 0.126 | 0.0706 |
| median_abs_a | 0.271 | 0.273 | 0.271 | 0.274 |
| share_pred_ge_half_obs_and_match | 0.0232 | 0.0231 | 0.00868 | 0.00865 |
| share_abs_ratio_gt2_all | 0.948 | 0.949 | 0.724 | 0.932 |
| outcome | C | C | C | C |

Variants: V1 = rank-normal editing, NA dropped; rank-normal TPM; V2 = logit((p+0.01)/1.02), NA dropped; log2(TPM+1); V3 = rank-normal editing, NA = site mean; rank-normal TPM; V4 = logit((p+0.01)/1.02), NA = site mean; log2(TPM+1).
Key to rows: sign_match = pairs with sign(pred) = sign(obs); cl_* = one vote per cluster; bsig_* = pairs with |b/SE| >= 1.96, ball_* = all pairs; opp = edQTL and eQTL slopes of opposite sign; fisher_p one-sided (opposite share higher where b > 0); slope_origin = OLS slope of obs on pred through the origin with cluster-bootstrap 95% CI; median_abs_ratio_signmatch = median |obs|/|pred| among sign-matching pairs.

## Distribution of b (V1), genome-wide set

b quantiles 5/25/50/75/95%: -0.171, -0.024, 0.040, 0.117, 0.309; share b > 0: 0.663; share with |b/SE| >= 1.96: 0.347; median n = 343.

| stratum (V1) | pairs | opposite sign | share | median b | median abs pred | median abs obs |
|---|---|---|---|---|---|---|
| b > 0 | 7513 | 5539 | 0.737 | 0.086 | 0.031 | 0.248 |
| b < 0 | 3824 | 3206 | 0.838 | -0.056 | 0.017 | 0.243 |
| b > 0, |b/SE| >= 1.96 | 2972 | 1696 | 0.571 | 0.187 | 0.074 | 0.280 |
| b < 0, |b/SE| >= 1.96 | 958 | 738 | 0.770 | -0.189 | 0.045 | 0.294 |
| |b/SE| < 1.96 | 7407 | 6311 | 0.852 | 0.019 | 0.014 | 0.228 |
| median editing ratio = 0 | 7271 | 6716 | 0.924 | 0.034 | 0.022 | 0.213 |
| median editing ratio > 0 | 4066 | 2029 | 0.499 | 0.073 | 0.032 | 0.312 |
| |b| >= 0.3 | 800 | 285 | 0.356 | 0.355 | 0.138 | 0.307 |
| |b| < 0.1 | 6898 | 5957 | 0.864 | 0.017 | 0.013 | 0.224 |

Pairs of the genome-wide set without a matrix row or with fewer than 30 measured samples with TPM (b not estimable): 477; their opposite-sign share: 389/477 (0.816).

## TRAP1 site chr16_3678761, every tissue of the nine in which the site was tested

| tissue | site | lead | significant | qval | obs | edqtl_se | edqtl_p | lead_is_host_eqtl | a | eqtl_p | in_matrix | n_measured | median_ratio | mean_ratio | frac_zero |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Adipose-Subcutaneous | chr16_3678761 | chr16_3678516_C_T_b38 | yes | 6.51e-10 | -0.296 | 0.0359 | 1.15e-15 | yes | 0.933 | 7.69e-122 | yes | 482 | 0 | 0.00676 | 0.745 |
| Adipose-Visceral-Omentum | chr16_3678761 | chr16_3831493_T_C_b38 | no | 0.555 | -0.276 | 0.0701 | 9.81e-05 | no | NA | NA | yes | 160 | 0 | 0.0252 | 0.588 |
| Artery-Aorta | chr16_3678761 | chr16_3678516_C_T_b38 | no | 0.18 | -0.208 | 0.0454 | 6.51e-06 | yes | 0.904 | 2.53e-86 | yes | 230 | 0 | 0.00934 | 0.761 |
| Artery-Tibial | chr16_3678761 | chr16_3678707_T_C_b38 | yes | 5.38e-05 | -0.221 | 0.0348 | 4e-10 | yes | 0.69 | 7.96e-86 | yes | 435 | 0 | 0.00773 | 0.736 |
| Pancreas | chr16_3678761 | chr16_3678516_C_T_b38 | yes | 0.0344 | -0.22 | 0.0418 | 2.9e-07 | yes | 0.607 | 2.95e-47 | yes | 144 | 0 | 0.00808 | 0.819 |

| tissue | site | significant | b_V1 | se_V1 | n_V1 | pred_V1 | pred_se_V1 | ratio_V1 | b_V2 | se_V2 | n_V2 | pred_V2 | pred_se_V2 | ratio_V2 | b_V3 | se_V3 | n_V3 | pred_V3 | pred_se_V3 | ratio_V3 | b_V4 | se_V4 | n_V4 | pred_V4 | pred_se_V4 | ratio_V4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Adipose-Subcutaneous | chr16_3678761 | yes | 0.0951 | 0.0454 | 482 | -0.0891 | 0.043 | 3.33 | 0.11 | 0.0454 | 482 | -0.103 | 0.0432 | 2.88 | -0.0355 | 0.0415 | 581 | 0.0331 | 0.0388 | -8.95 | 0.0146 | 0.0416 | 581 | -0.0136 | 0.0388 | 21.8 |
| Adipose-Visceral-Omentum | chr16_3678761 | no | 0.152 | 0.0786 | 160 | NA | NA | NA | 0.183 | 0.0782 | 160 | NA | NA | NA | 0.0568 | 0.0462 | 469 | NA | NA | NA | -0.04 | 0.0462 | 469 | NA | NA | NA |
| Artery-Aorta | chr16_3678761 | no | 0.259 | 0.064 | 230 | -0.243 | 0.0648 | 0.856 | 0.271 | 0.0638 | 230 | -0.254 | 0.0652 | 0.818 | 0.012 | 0.051 | 387 | -0.0109 | 0.0461 | 19.2 | 0.0617 | 0.0509 | 387 | -0.0558 | 0.0463 | 3.72 |
| Artery-Tibial | chr16_3678761 | yes | 0.0865 | 0.0479 | 435 | -0.0599 | 0.0335 | 3.7 | 0.103 | 0.0478 | 435 | -0.0712 | 0.0336 | 3.11 | -0.0507 | 0.0414 | 584 | 0.035 | 0.0287 | -6.33 | -0.0101 | 0.0414 | 584 | 0.00696 | 0.0286 | -31.8 |
| Pancreas | chr16_3678761 | yes | 0.305 | 0.0799 | 144 | -0.194 | 0.0572 | 1.13 | 0.323 | 0.0794 | 144 | -0.207 | 0.058 | 1.06 | -0.0851 | 0.0572 | 305 | 0.0518 | 0.0352 | -4.24 | 0.0131 | 0.0574 | 305 | -0.00797 | 0.0349 | 27.5 |

## Neighbour chr16_3678734

| tissue | site | lead | significant | qval | obs | edqtl_se | edqtl_p | lead_is_host_eqtl | a | eqtl_p | in_matrix | n_measured | median_ratio | mean_ratio | frac_zero |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Adipose-Subcutaneous | chr16_3678734 | chr16_3678707_T_C_b38 | yes | 2.94e-18 | -0.503 | 0.0381 | 7e-35 | yes | 0.772 | 3.47e-77 | yes | 433 | 0.667 | 0.67 | 0 |
| Adipose-Visceral-Omentum | chr16_3678734 | chr16_3572085_T_C_b38 | no | 0.137 | 0.7 | 0.141 | 1.07e-06 | no | NA | NA | yes | 114 | 0.6 | 0.558 | 0 |
| Artery-Aorta | chr16_3678734 | chr16_3678583_C_T_b38 | yes | 0.0202 | -0.237 | 0.0427 | 5.81e-08 | yes | 0.385 | 1.18e-12 | yes | 177 | 0.364 | 0.364 | 0 |
| Artery-Tibial | chr16_3678734 | chr16_3678707_T_C_b38 | yes | 0.000173 | -0.198 | 0.0317 | 7.94e-10 | yes | 0.69 | 7.96e-86 | yes | 374 | 0.369 | 0.38 | 0 |
| Pancreas | chr16_3678734 | chr16_3678707_T_C_b38 | no | 0.158 | -0.203 | 0.0438 | 5.31e-06 | yes | 0.529 | 1.44e-34 | yes | 111 | 0.455 | 0.469 | 0 |

| tissue | site | significant | b_V1 | se_V1 | n_V1 | pred_V1 | pred_se_V1 | ratio_V1 | b_V2 | se_V2 | n_V2 | pred_V2 | pred_se_V2 | ratio_V2 | b_V3 | se_V3 | n_V3 | pred_V3 | pred_se_V3 | ratio_V3 | b_V4 | se_V4 | n_V4 | pred_V4 | pred_se_V4 | ratio_V4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Adipose-Subcutaneous | chr16_3678734 | yes | 0.124 | 0.0478 | 433 | -0.0961 | 0.038 | 5.24 | 0.1 | 0.0479 | 433 | -0.0778 | 0.0377 | 6.47 | 0.0914 | 0.0414 | 581 | -0.0708 | 0.0325 | 7.11 | 0.101 | 0.0413 | 581 | -0.0786 | 0.0326 | 6.4 |
| Adipose-Visceral-Omentum | chr16_3678734 | no | 0.0365 | 0.0944 | 114 | NA | NA | NA | 0.0486 | 0.0944 | 114 | NA | NA | NA | 0.104 | 0.046 | 469 | NA | NA | NA | 0.0326 | 0.0462 | 469 | NA | NA | NA |
| Artery-Aorta | chr16_3678734 | yes | 0.35 | 0.0708 | 177 | -0.144 | 0.0384 | 1.64 | 0.363 | 0.0704 | 177 | -0.15 | 0.0391 | 1.58 | 0.193 | 0.05 | 387 | -0.0758 | 0.0228 | 3.12 | 0.178 | 0.0502 | 387 | -0.0694 | 0.0223 | 3.41 |
| Artery-Tibial | chr16_3678734 | yes | 0.000211 | 0.0518 | 374 | -0.000146 | 0.0358 | 1.36e+03 | -0.00257 | 0.0518 | 374 | 0.00177 | 0.0358 | -112 | -0.0199 | 0.0414 | 584 | 0.0138 | 0.0286 | -14.4 | -0.0221 | 0.0414 | 584 | 0.0153 | 0.0286 | -13 |
| Pancreas | chr16_3678734 | no | 0.326 | 0.0905 | 111 | -0.183 | 0.0581 | 1.11 | 0.369 | 0.089 | 111 | -0.21 | 0.0605 | 0.965 | 0.125 | 0.057 | 305 | -0.0665 | 0.0312 | 3.05 | 0.18 | 0.0565 | 305 | -0.0969 | 0.0321 | 2.1 |

## TRAP1 intron (chr16:3,658,000-3,718,000), significant sites: 44 site-tissue pairs, 32 with a lead that is a significant TRAP1 eQTL

Host of every window site (as assigned): [["gtf_unique_span", NaN, 74], ["host_v3_allsites", "ENSG00000126602", 51], ["registry", "ENSG00000126602", 48]]

Significant TRAP1 eQTL variants per tissue (file) and smallest |slope| among them: Adipose-Subcutaneous 365 (0.168); Adipose-Visceral-Omentum 164 (0.141); Artery-Aorta 163 (0.216); Artery-Tibial 256 (0.151); Heart-Atrial-Appendage 25 (0.122); Heart-Left-Ventricle 31 (0.120); Liver 1 (0.157); Pancreas 118 (0.192); Whole-Blood 168 (0.086)

| tissue | site | lead | obs | edqtl_p | host | lead_is_host_eqtl | a | n_measured | median_ratio | b_V1 | se_V1 | n_V1 | pred_V1 | ratio_V1 | b_V2 | pred_V2 | b_V3 | pred_V3 | b_V4 | pred_V4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Adipose-Subcutaneous | chr16_3678549 | chr16_4015064_C_T_b38 | 0.201 | 1.44e-06 | ENSG00000126602 | no | NA | 341 | 0 | 0.0152 | 0.0543 | 341 | NA | NA | 0.0464 | NA | -1.95e-05 | NA | -0.103 | NA |
| Adipose-Subcutaneous | chr16_3678592 | chr16_4602335_A_G_b38 | -0.882 | 2.29e-07 | ENSG00000126602 | no | NA | 300 | 0.156 | 0.00957 | 0.0579 | 300 | NA | NA | 0.0141 | NA | 0.00232 | NA | -0.0559 | NA |
| Adipose-Subcutaneous | chr16_3678596 | chr16_3694718_T_C_b38 | -0.265 | 9.73e-07 | ENSG00000126602 | yes | 0.282 | 296 | 0.04 | 0.114 | 0.0579 | 296 | -0.0324 | 8.17 | 0.129 | -0.0367 | 0.0164 | -0.00461 | -0.0555 | 0.0156 |
| Adipose-Subcutaneous | chr16_3678633 | chr16_3679135_C_G_b38 | -0.829 | 1.8e-22 | ENSG00000126602 | no | NA | 226 | 0.304 | 0.294 | 0.0639 | 226 | NA | NA | 0.206 | NA | 0.129 | NA | 0.052 | NA |
| Adipose-Subcutaneous | chr16_3678636 | chr16_3679135_C_G_b38 | -0.821 | 2.48e-22 | ENSG00000126602 | no | NA | 192 | 0.35 | 0.182 | 0.0713 | 192 | NA | NA | 0.155 | NA | 0.0958 | NA | 0.0326 | NA |
| Adipose-Subcutaneous | chr16_3678733 | chr16_3678707_T_C_b38 | -0.292 | 9.64e-15 | ENSG00000126602 | yes | 0.772 | 433 | 0.141 | 0.0546 | 0.0481 | 433 | -0.0422 | 6.92 | 0.0961 | -0.0745 | 0.0246 | -0.019 | 0.0186 | -0.0144 |
| Adipose-Subcutaneous | chr16_3678734 | chr16_3678707_T_C_b38 | -0.503 | 7e-35 | ENSG00000126602 | yes | 0.772 | 433 | 0.667 | 0.124 | 0.0478 | 433 | -0.0961 | 5.24 | 0.1 | -0.0778 | 0.0914 | -0.0708 | 0.101 | -0.0786 |
| Adipose-Subcutaneous | chr16_3678761 | chr16_3678516_C_T_b38 | -0.296 | 1.15e-15 | ENSG00000126602 | yes | 0.933 | 482 | 0 | 0.0951 | 0.0454 | 482 | -0.0891 | 3.33 | 0.11 | -0.103 | -0.0355 | 0.0331 | 0.0146 | -0.0136 |
| Adipose-Subcutaneous | chr16_3678768 | chr16_3678707_T_C_b38 | -0.363 | 6.12e-23 | ENSG00000126602 | yes | 0.772 | 490 | 0 | 0.131 | 0.0449 | 490 | -0.102 | 3.56 | 0.136 | -0.106 | -0.0402 | 0.031 | 0.0407 | -0.0314 |
| Adipose-Subcutaneous | chr16_3679061 | chr16_3678516_C_T_b38 | -0.271 | 5.83e-11 | ENSG00000126602 | yes | 0.933 | 490 | 0 | 0.0508 | 0.0452 | 490 | -0.0475 | 5.71 | 0.0572 | -0.0535 | -0.0442 | 0.0412 | -0.0177 | 0.0165 |
| Adipose-Subcutaneous | chr16_3679110 | chr16_3678516_C_T_b38 | -0.281 | 1.28e-09 | ENSG00000126602 | yes | 0.933 | 407 | 0.023 | 0.102 | 0.0494 | 407 | -0.0953 | 2.95 | 0.134 | -0.126 | 0.0114 | -0.0107 | -0.0221 | 0.0206 |
| Adipose-Subcutaneous | chr16_3679133 | chr16_3679135_C_G_b38 | -1.08 | 1.68e-31 | ENSG00000126602 | no | NA | 317 | 0.63 | 0.149 | 0.0557 | 317 | NA | NA | 0.141 | NA | 0.0996 | NA | 0.109 | NA |
| Adipose-Subcutaneous | chr16_3679153 | chr16_3678516_C_T_b38 | -0.173 | 2.14e-07 | ENSG00000126602 | yes | 0.933 | 320 | 0 | 0.126 | 0.0556 | 320 | -0.118 | 1.47 | 0.136 | -0.128 | -0.133 | 0.125 | -0.0409 | 0.0382 |
| Adipose-Subcutaneous | chr16_3679172 | chr16_3678516_C_T_b38 | -0.204 | 6.99e-15 | ENSG00000126602 | yes | 0.933 | 326 | 0 | 0.0351 | 0.0555 | 326 | -0.0328 | 6.24 | 0.0309 | -0.0289 | -0.387 | 0.391 | -0.068 | 0.0636 |
| Adipose-Subcutaneous | chr16_3679183 | chr16_3678583_C_T_b38 | 0.197 | 4.45e-09 | ENSG00000126602 | yes | 0.305 | 361 | 0.25 | 0.199 | 0.0517 | 361 | -0.0619 | -3.19 | 0.199 | -0.0619 | 0.12 | -0.0368 | 0.0859 | -0.0263 |
| Adipose-Subcutaneous | chr16_3679204 | chr16_3678583_C_T_b38 | -0.291 | 5.22e-17 | ENSG00000126602 | yes | 0.305 | 395 | 0.203 | 0.229 | 0.0491 | 395 | -0.0717 | 4.06 | 0.231 | -0.0722 | 0.146 | -0.0451 | 0.111 | -0.0341 |
| Adipose-Subcutaneous | chr16_3679209 | chr16_3678583_C_T_b38 | 0.154 | 1.14e-06 | ENSG00000126602 | yes | 0.305 | 407 | 0.317 | 0.385 | 0.0459 | 407 | -0.127 | -1.21 | 0.384 | -0.127 | 0.266 | -0.0841 | 0.242 | -0.076 |
| Adipose-Subcutaneous | chr16_3679228 | chr16_3678583_C_T_b38 | -0.266 | 1.3e-08 | ENSG00000126602 | yes | 0.305 | 453 | 0.024 | 0.148 | 0.0466 | 453 | -0.0456 | 5.83 | 0.161 | -0.0499 | 0.0923 | -0.0282 | 0.0375 | -0.0114 |
| Adipose-Subcutaneous | chr16_3679233 | chr16_3678583_C_T_b38 | -0.216 | 1.31e-06 | ENSG00000126602 | yes | 0.305 | 449 | 0.029 | 0.303 | 0.0451 | 449 | -0.0968 | 2.24 | 0.35 | -0.114 | 0.214 | -0.0668 | 0.178 | -0.0552 |
| Artery-Aorta | chr16_3678734 | chr16_3678583_C_T_b38 | -0.237 | 5.81e-08 | ENSG00000126602 | yes | 0.385 | 177 | 0.364 | 0.35 | 0.0708 | 177 | -0.144 | 1.64 | 0.363 | -0.15 | 0.193 | -0.0758 | 0.178 | -0.0694 |
| Artery-Aorta | chr16_3678768 | chr16_3678707_T_C_b38 | -0.27 | 5.25e-14 | ENSG00000126602 | yes | 0.769 | 255 | 0 | 0.293 | 0.0601 | 255 | -0.236 | 1.14 | 0.302 | -0.244 | -0.125 | 0.0971 | 0.133 | -0.103 |
| Artery-Aorta | chr16_3679061 | chr16_3678516_C_T_b38 | -0.272 | 1.99e-07 | ENSG00000126602 | yes | 0.904 | 264 | 0 | 0.101 | 0.0615 | 264 | -0.0914 | 2.98 | 0.147 | -0.135 | 0.0253 | -0.0229 | -0.00463 | 0.00418 |
| Artery-Aorta | chr16_3679133 | chr16_3679135_C_G_b38 | -0.695 | 1.35e-12 | ENSG00000126602 | no | NA | 102 | 0.387 | -0.0375 | 0.0999 | 102 | NA | NA | -0.00764 | NA | -0.0153 | NA | -0.023 | NA |
| Artery-Tibial | chr16_3678733 | chr16_3678707_T_C_b38 | -0.238 | 1.44e-08 | ENSG00000126602 | yes | 0.69 | 369 | 0.083 | 0.115 | 0.0519 | 369 | -0.0797 | 2.98 | 0.162 | -0.113 | 0.0259 | -0.0179 | 0.0267 | -0.0185 |
| Artery-Tibial | chr16_3678734 | chr16_3678707_T_C_b38 | -0.198 | 7.94e-10 | ENSG00000126602 | yes | 0.69 | 374 | 0.369 | 0.000211 | 0.0518 | 374 | -0.000146 | 1.36e+03 | -0.00257 | 0.00177 | -0.0199 | 0.0138 | -0.0221 | 0.0153 |
| Artery-Tibial | chr16_3678761 | chr16_3678707_T_C_b38 | -0.221 | 4e-10 | ENSG00000126602 | yes | 0.69 | 435 | 0 | 0.0865 | 0.0479 | 435 | -0.0599 | 3.7 | 0.103 | -0.0712 | -0.0507 | 0.035 | -0.0101 | 0.00696 |
| Artery-Tibial | chr16_3678768 | chr16_3678516_C_T_b38 | -0.267 | 1.89e-18 | ENSG00000126602 | yes | 0.779 | 443 | 0 | 0.107 | 0.0473 | 443 | -0.0842 | 3.17 | 0.105 | -0.0821 | -0.182 | 0.144 | 0.00643 | -0.005 |
| Artery-Tibial | chr16_3679133 | chr16_3691725_CTCA_C_b38 | -0.691 | 6.93e-17 | ENSG00000126602 | no | NA | 218 | 0.457 | 0.144 | 0.0673 | 218 | NA | NA | 0.139 | NA | 0.0834 | NA | 0.046 | NA |
| Artery-Tibial | chr16_3679143 | chr16_3668700_C_T_b38 | 0.586 | 2.35e-09 | ENSG00000126602 | no | NA | 167 | 0.037 | 0.00209 | 0.0778 | 167 | NA | NA | 0.0469 | NA | -0.0343 | NA | -0.153 | NA |
| Artery-Tibial | chr16_3679191 | chr16_3678583_C_T_b38 | -0.228 | 1.31e-11 | ENSG00000126602 | yes | 0.314 | 175 | 0.455 | 0.0728 | 0.0758 | 175 | -0.0229 | 9.96 | 0.0681 | -0.0214 | 0.0167 | -0.00524 | 0.0149 | -0.00469 |
| Artery-Tibial | chr16_3679204 | chr16_3678583_C_T_b38 | -0.282 | 2.17e-16 | ENSG00000126602 | yes | 0.314 | 271 | 0.633 | -0.00217 | 0.061 | 271 | 0.000682 | -414 | 0.000495 | -0.000155 | 0.0376 | -0.0118 | 0.0239 | -0.00751 |
| Artery-Tibial | chr16_3679205 | chr16_3678583_C_T_b38 | -0.248 | 1.78e-09 | ENSG00000126602 | yes | 0.314 | 278 | 0.708 | 0.118 | 0.0598 | 278 | -0.0374 | 6.63 | 0.118 | -0.0374 | 0.0911 | -0.0287 | 0.112 | -0.0354 |
| Artery-Tibial | chr16_3679227 | chr16_3683312_C_T_b38 | -0.627 | 4.27e-07 | ENSG00000126602 | no | NA | 393 | 0.346 | 0.115 | 0.0502 | 393 | NA | NA | 0.127 | NA | 0.0942 | NA | 0.0622 | NA |
| Artery-Tibial | chr16_3679233 | chr16_3678707_T_C_b38 | -0.25 | 1.44e-08 | ENSG00000126602 | yes | 0.69 | 408 | 0.0185 | -0.0294 | 0.0496 | 408 | 0.0203 | -12.3 | 0.0136 | -0.00938 | -0.042 | 0.029 | -0.0946 | 0.0656 |
| Pancreas | chr16_3678585 | chr16_3678707_T_C_b38 | -0.158 | 1.66e-07 | ENSG00000126602 | yes | 0.529 | 92 | 0 | 0.0279 | 0.105 | 92 | -0.0148 | 10.7 | 0.0232 | -0.0123 | -0.305 | 0.169 | -0.118 | 0.0627 |
| Pancreas | chr16_3678633 | chr16_3679713_G_A_b38 | -0.846 | 1.57e-10 | ENSG00000126602 | no | NA | 62 | 0.228 | 0.419 | 0.117 | 62 | NA | NA | 0.45 | NA | 0.15 | NA | 0.0807 | NA |
| Pancreas | chr16_3678761 | chr16_3678516_C_T_b38 | -0.22 | 2.9e-07 | ENSG00000126602 | yes | 0.607 | 144 | 0 | 0.305 | 0.0799 | 144 | -0.194 | 1.13 | 0.323 | -0.207 | -0.0851 | 0.0518 | 0.0131 | -0.00797 |
| Pancreas | chr16_3678768 | chr16_3678516_C_T_b38 | -0.255 | 1.96e-08 | ENSG00000126602 | yes | 0.607 | 160 | 0 | 0.114 | 0.079 | 160 | -0.0699 | 3.65 | 0.123 | -0.0755 | -0.213 | 0.132 | -0.0756 | 0.046 |
| Pancreas | chr16_3679061 | chr16_3678516_C_T_b38 | -0.282 | 1.67e-11 | ENSG00000126602 | yes | 0.607 | 155 | 0 | 0.044 | 0.0808 | 155 | -0.0268 | 10.5 | 0.05 | -0.0304 | -0.221 | 0.138 | -0.0771 | 0.0469 |
| Pancreas | chr16_3679127 | chr16_4090931_T_C_b38 | -0.874 | 1.55e-07 | ENSG00000126602 | no | NA | 65 | 0.15 | 0.29 | 0.121 | 65 | NA | NA | 0.252 | NA | 0.0858 | NA | 0.00459 | NA |
| Pancreas | chr16_3679133 | chr16_3684288_A_T_b38 | -0.592 | 5.05e-08 | ENSG00000126602 | no | NA | 64 | 0.455 | 0.329 | 0.12 | 64 | NA | NA | 0.342 | NA | 0.126 | NA | 0.112 | NA |
| Pancreas | chr16_3679153 | chr16_3678583_C_T_b38 | -0.197 | 1.3e-09 | ENSG00000126602 | yes | 0.306 | 81 | 0 | 0.0541 | 0.112 | 81 | -0.0166 | 11.9 | 0.0428 | -0.0131 | -0.325 | 0.105 | -0.105 | 0.0325 |
| Pancreas | chr16_3679172 | chr16_3678583_C_T_b38 | -0.195 | 1.29e-10 | ENSG00000126602 | yes | 0.306 | 104 | 0 | 0.0975 | 0.0985 | 104 | -0.03 | 6.48 | 0.0833 | -0.0256 | -0.389 | 0.129 | -0.0227 | 0.00695 |
| Pancreas | chr16_3679228 | chr16_3678516_C_T_b38 | -0.248 | 2.54e-08 | ENSG00000126602 | yes | 0.607 | 135 | 0 | 0.194 | 0.0851 | 135 | -0.12 | 2.07 | 0.221 | -0.137 | -0.124 | 0.076 | -0.00456 | 0.00277 |

TRAP1 intron, rule quantities by variant: {"V1": {"n_assessable": 32, "n_b_ci_excl_0": 18, "sign_match_among_bsig": 16, "share": 0.8888888888888888, "sign_match_all": 28, "median_ratio": 3.6055103058860487, "median_abs_ratio": 3.879146956943032, "max_abs_pred": 0.2356243609776331, "median_abs_obs": 0.2488685}, "V2": {"n_assessable": 32, "n_b_ci_excl_0": 21, "sign_match_among_bsig": 19, "share": 0.9047619047619048, "sign_match_all": 29, "median_ratio": 3.409007133281406, "median_abs_ratio": 3.6762264904455098, "max_abs_pred": 0.24372415034843434, "median_abs_obs": 0.2488685}, "V3": {"n_assessable": 32, "n_b_ci_excl_0": 18, "sign_match_among_bsig": 6, "share": 0.3333333333333333, "sign_match_all": 13, "median_ratio": -1.4462545739562072, "median_abs_ratio": 6.391505423263518, "max_abs_pred": 0.3910694974802741, "median_abs_obs": 0.2488685}, "V4": {"n_assessable": 32, "n_b_ci_excl_0": 10, "sign_match_among_bsig": 6, "share": 0.6, "sign_match_all": 15, "median_ratio": -2.275274638778588, "median_abs_ratio": 12.224861093529372, "max_abs_pred": 0.10339513791061627, "median_abs_obs": 0.2488685}}

b (V1) of all significant window site-tissue pairs with an estimable b: n = 44, median 0.115, range -0.038 to 0.419; b > 0 in 41.

## Request C: tests with strong or moderate support (tier_1e5) that share the TRAP1 profile

{
 "n_tests": 218,
 "not_assessable_no_host": 13,
 "not_assessable_no_matrix_row": 0,
 "assessable": 205,
 "median_zero": 76,
 "lead_host_eqtl": 97,
 "lead_host_eqtl_opposite": 83,
 "median_zero_and_eqtl_any_sign": 61,
 "trap1_profile": 56,
 "trap1_profile_unique_site_tissue": 55,
 "assessable_unique_site_tissue": 194,
 "trap1_profile_unique_genes": [
  "AHSA2",
  "ARL16",
  "CD302",
  "CEBPZOS",
  "CEP104",
  "CWF19L1",
  "FUT11",
  "GGCX",
  "GINM1",
  "GNB4",
  "HSD17B12",
  "LARS",
  "MEGF9",
  "MYOZ1",
  "NBEAL1",
  "NPC1",
  "NPLOC4",
  "PALMD",
  "RAB29",
  "SMC6",
  "TRAP1",
  "WHAMM"
 ],
 "no_matrix_row_with_eqtl_opposite": 0,
 "no_host_median_zero": 3
}

Tests with the profile:

| gene | editing_site | tissue | outcome | tier_1e5 | n_measured | mean_ratio | frac_zero | obs | a | b_V1 | pred_V1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| AHSA2 | chr2_61178346 | Whole-Blood | AF | Moderate | 525 | 0.00449 | 0.821 | 0.152 | -0.349 | 0.0648 | 0.0226 |
| ARL16 | chr17_81681323 | Whole-Blood | AF | Moderate | 501 | 0.000856 | 0.962 | 0.217 | -1.11 | 0.0647 | 0.0721 |
| ARL16 | chr17_81681310 | Whole-Blood | AF | Moderate | 477 | 0.00108 | 0.962 | 0.251 | -1.14 | 0.0118 | 0.0135 |
| ARL16 | chr17_81681377 | Whole-Blood | AF | Moderate | 476 | 0.00154 | 0.939 | 0.234 | -1.13 | 0.0692 | 0.0784 |
| CD302 | chr2_159769486 | Whole-Blood | AF | Moderate | 641 | 0.0025 | 0.688 | 0.151 | -0.0581 | 0.225 | 0.0134 |
| CEBPZOS | chr2_37202541 | Adipose-Subcutaneous | AF | Moderate | 503 | 0.00141 | 0.952 | 0.114 | -0.228 | 0.0107 | 0.00243 |
| CEBPZOS | chr2_37204507 | Heart-Atrial-Appendage | Stroke | Strong | 369 | 0.00118 | 0.924 | 0.155 | -0.153 | -0.043 | -0.0066 |
| CEP104 | chr1_3813267 | Artery-Tibial | eGFR | Moderate | 411 | 0.0383 | 0.72 | 1.78 | -0.157 | -0.0362 | -0.00569 |
| CWF19L1 | chr10_100233110 | Artery-Tibial | eGFR | Moderate | 451 | 0.0222 | 0.512 | -0.222 | 0.225 | -0.0232 | 0.00524 |
| FUT11 | chr10_73778892 | Adipose-Subcutaneous | eGFR | Moderate | 397 | 0.0175 | 0.632 | -0.265 | 0.209 | 0.0733 | -0.0153 |
| GGCX | chr2_85549598 | Adipose-Visceral-Omentum | HF | Strong | 370 | 0.00298 | 0.916 | -0.157 | 0.246 | -0.0545 | 0.0134 |
| GGCX | chr2_85549579 | Pancreas | HF | Strong | 267 | 0.000779 | 0.974 | -0.152 | 0.281 | 0.0663 | -0.0187 |
| GINM1 | chr6_149591140 | Whole-Blood | eGFR | Moderate | 419 | 0.00168 | 0.947 | 0.122 | -0.27 | -0.0103 | -0.00278 |
| GNB4 | chr3_179397802 | Heart-Atrial-Appendage | AF | Strong | 234 | 0.000996 | 0.97 | -0.304 | 1.09 | -0.104 | 0.114 |
| GNB4 | chr3_179397809 | Heart-Atrial-Appendage | AF | Strong | 238 | 0.00285 | 0.912 | -0.304 | 1.09 | 0.0109 | -0.0119 |
| HSD17B12 | chr11_43856410 | Whole-Blood | HF | Moderate | 426 | 0.000904 | 0.967 | 0.143 | -0.672 | 0.0214 | 0.0144 |
| LARS | chr5_146113202 | Adipose-Subcutaneous | Stroke | Moderate | 563 | 0.0112 | 0.552 | -0.272 | 0.419 | 0.0713 | -0.03 |
| LARS | chr5_146113314 | Adipose-Subcutaneous | Stroke | Moderate | 566 | 0.00435 | 0.807 | -0.212 | 0.422 | 0.0547 | -0.0231 |
| LARS | chr5_146113315 | Adipose-Subcutaneous | Stroke | Moderate | 566 | 0.00571 | 0.753 | -0.215 | 0.422 | 0.0338 | -0.0143 |
| LARS | chr5_146113297 | Adipose-Subcutaneous | Stroke | Moderate | 567 | 0.00073 | 0.968 | -0.277 | 0.422 | 0.00804 | -0.00339 |
| LARS | chr5_146113268 | Adipose-Subcutaneous | Stroke | Moderate | 566 | 0.00269 | 0.866 | -0.279 | 0.422 | 0.0519 | -0.0219 |
| LARS | chr5_146113336 | Adipose-Visceral-Omentum | Stroke | Moderate | 447 | 0.0101 | 0.664 | -0.235 | 0.453 | 0.134 | -0.0611 |
| LARS | chr5_146113337 | Artery-Tibial | Stroke | Moderate | 557 | 0.0102 | 0.627 | -0.257 | 0.454 | -0.00996 | 0.00452 |
| LARS | chr5_146113197 | Heart-Atrial-Appendage | Stroke | Moderate | 359 | 0.000432 | 0.978 | -0.271 | 0.352 | -0.0144 | 0.00505 |
| LARS | chr5_146113266 | Heart-Left-Ventricle | Stroke | Moderate | 352 | 0.00127 | 0.94 | -0.288 | 0.164 | 0.038 | -0.00624 |
| LARS | chr5_146113238 | Heart-Left-Ventricle | Stroke | Moderate | 356 | 0.00187 | 0.916 | -0.3 | 0.164 | 0.00861 | -0.00141 |
| LARS | chr5_146113221 | Heart-Left-Ventricle | Stroke | Moderate | 362 | 0.00517 | 0.785 | -0.352 | 0.156 | -0.145 | 0.0228 |
| LARS | chr5_146113170 | Pancreas | Stroke | Moderate | 289 | 0.00155 | 0.941 | -0.28 | 0.702 | -0.00877 | 0.00615 |
| MEGF9 | chr9_120602082 | Adipose-Subcutaneous | eGFR | Moderate | 506 | 0.000409 | 0.98 | 0.226 | -0.575 | 0.0692 | 0.0399 |
| MEGF9 | chr9_120602198 | Adipose-Subcutaneous | eGFR | Moderate | 510 | 0.00138 | 0.943 | 0.246 | -0.532 | 0.0732 | 0.0391 |
| MEGF9 | chr9_120602183 | Adipose-Subcutaneous | eGFR | Moderate | 499 | 0.0023 | 0.908 | 0.238 | -0.525 | 0.0883 | 0.0465 |
| MEGF9 | chr9_120602095 | Adipose-Subcutaneous | eGFR | Strong | 519 | 0.0045 | 0.836 | 0.246 | -0.553 | 0.0231 | 0.0128 |
| MYOZ1 | chr10_73637911 | Heart-Atrial-Appendage | HF | Strong | 324 | 0.000231 | 0.988 | -0.884 | 1.08 | 0.0343 | -0.0371 |
| MYOZ1 | chr10_73637911 | Heart-Atrial-Appendage | AF | Strong | 324 | 0.000231 | 0.988 | -0.884 | 1.08 | 0.0343 | -0.0371 |
| NBEAL1 | chr2_203222152 | Artery-Tibial | Stroke | Moderate | 464 | 0.000287 | 0.991 | 0.287 | -0.657 | -0.03 | -0.0197 |
| NPC1 | chr18_23531699 | Heart-Atrial-Appendage | HF | Moderate | 357 | 0.000342 | 0.986 | -0.103 | 0.289 | 0.0086 | -0.00248 |
| NPLOC4 | chr17_81560660 | Adipose-Subcutaneous | eGFR | Moderate | 459 | 0.00588 | 0.824 | 0.34 | -0.225 | -0.1 | -0.0226 |
| NPLOC4 | chr17_81560644 | Adipose-Subcutaneous | eGFR | Moderate | 460 | 0.0159 | 0.593 | 0.233 | -0.224 | -0.104 | -0.0234 |
| PALMD | chr1_99682759 | Heart-Left-Ventricle | AF | Strong | 286 | 0.00921 | 0.636 | -0.4 | 0.152 | -0.0184 | 0.0028 |
| RAB29 | chr1_205768717 | Adipose-Subcutaneous | AF | Moderate | 497 | 0.00135 | 0.956 | 0.145 | -0.413 | 0.0759 | 0.0315 |
| RAB29 | chr1_205768710 | Adipose-Subcutaneous | AF | Strong | 509 | 0.000548 | 0.98 | 0.134 | -0.413 | 0.0353 | 0.0146 |
| RAB29 | chr1_205768736 | Artery-Tibial | AF | Moderate | 472 | 0.00115 | 0.964 | 0.102 | -0.413 | 0.00411 | 0.0017 |
| RAB29 | chr1_205769641 | Artery-Tibial | AF | Moderate | 472 | 0.0121 | 0.648 | 0.203 | -0.39 | -0.0506 | -0.0198 |
| RAB29 | chr1_205768729 | Artery-Tibial | AF | Strong | 512 | 0.000713 | 0.975 | 0.135 | -0.413 | 0.0267 | 0.011 |
| RAB29 | chr1_205768702 | Whole-Blood | AF | Strong | 469 | 0.00248 | 0.921 | 0.117 | -0.266 | 0.0265 | 0.00705 |
| SMC6 | chr2_17683714 | Liver | HF | Moderate | 181 | 0.00233 | 0.912 | 0.331 | -0.627 | 0.0399 | 0.025 |
| TRAP1 | chr16_3678761 | Adipose-Subcutaneous | eGFR | Strong | 482 | 0.00676 | 0.745 | -0.296 | 0.933 | 0.0951 | -0.0891 |
| WHAMM | chr15_82834066 | Adipose-Subcutaneous | eGFR | Strong | 568 | 0.000833 | 0.954 | -0.145 | 0.664 | 0.0166 | -0.011 |
| WHAMM | chr15_82834176 | Adipose-Subcutaneous | eGFR | Strong | 573 | 0.00141 | 0.92 | -0.174 | 0.669 | -0.0111 | 0.0074 |
| WHAMM | chr15_82833991 | Adipose-Subcutaneous | eGFR | Strong | 563 | 0.00202 | 0.901 | -0.14 | 0.664 | -0.00511 | 0.00339 |
| WHAMM | chr15_82833914 | Adipose-Subcutaneous | eGFR | Strong | 562 | 0.000562 | 0.973 | -0.114 | 0.669 | 0.0707 | -0.0474 |
| WHAMM | chr15_82833946 | Adipose-Subcutaneous | eGFR | Strong | 556 | 0.00467 | 0.815 | -0.163 | 0.664 | 0.0152 | -0.0101 |
| WHAMM | chr15_82833721 | Adipose-Subcutaneous | eGFR | Strong | 548 | 0.00265 | 0.905 | -0.127 | 0.657 | 0.0222 | -0.0146 |
| WHAMM | chr15_82834228 | Adipose-Subcutaneous | eGFR | Strong | 567 | 0.00424 | 0.79 | -0.152 | 0.564 | 0.0422 | -0.0239 |
| WHAMM | chr15_82833921 | Adipose-Subcutaneous | eGFR | Strong | 557 | 0.00253 | 0.899 | -0.13 | 0.601 | 0.00167 | -0.001 |
| WHAMM | chr15_82834086 | Liver | eGFR | Strong | 184 | 0.00712 | 0.761 | -0.293 | 0.695 | -0.1 | 0.0698 |

