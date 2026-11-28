# Follow-up 'large' (M = 200)

Field 40 x 20; budgets [80, 140, 200]; pilot 40. Reproducibility: not applicable (different field).

## rmse (mean)

| method | anisotropic_matern B=80 | anisotropic_matern B=140 | anisotropic_matern B=200 | hotspot B=80 | hotspot B=140 | hotspot B=200 | linear_gradient B=80 | linear_gradient B=140 | linear_gradient B=200 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK(q=5) | 0.623 | 0.483 | 0.419 | 0.771 | 0.652 | 0.586 | 0.702 | 0.532 | 0.448 |
| AL-MI+OK(q=5) | 0.625 | 0.484 | 0.421 | 0.77 | 0.652 | 0.584 | 0.718 | 0.53 | 0.451 |
| Maximin+OK | 0.626 | 0.493 | 0.425 | 0.788 | 0.653 | 0.59 | 0.715 | 0.534 | 0.45 |
| SRS+OK | 0.726 | 0.571 | 0.485 | 0.825 | 0.697 | 0.629 | 0.715 | 0.57 | 0.486 |
| Systematic+OK | 0.658 | 0.476 | 0.417 | 0.762 | 0.647 | 0.581 | 0.691 | 0.535 | 0.453 |

## coverage95 (mean)

| method | anisotropic_matern B=80 | anisotropic_matern B=140 | anisotropic_matern B=200 | hotspot B=80 | hotspot B=140 | hotspot B=200 | linear_gradient B=80 | linear_gradient B=140 | linear_gradient B=200 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK(q=5) | 0.894 | 0.914 | 0.934 | 0.85 | 0.875 | 0.897 | 0.69 | 0.827 | 0.877 |
| AL-MI+OK(q=5) | 0.892 | 0.911 | 0.93 | 0.851 | 0.875 | 0.894 | 0.68 | 0.833 | 0.873 |
| Maximin+OK | 0.877 | 0.907 | 0.933 | 0.81 | 0.865 | 0.896 | 0.647 | 0.819 | 0.872 |
| SRS+OK | 0.921 | 0.942 | 0.949 | 0.9 | 0.915 | 0.915 | 0.762 | 0.86 | 0.885 |
| Systematic+OK | 0.868 | 0.939 | 0.938 | 0.872 | 0.885 | 0.887 | 0.704 | 0.843 | 0.872 |

## crps (mean)

| method | anisotropic_matern B=80 | anisotropic_matern B=140 | anisotropic_matern B=200 | hotspot B=80 | hotspot B=140 | hotspot B=200 | linear_gradient B=80 | linear_gradient B=140 | linear_gradient B=200 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK(q=5) | 0.355 | 0.276 | 0.238 | 0.435 | 0.368 | 0.329 | 0.43 | 0.31 | 0.256 |
| AL-MI+OK(q=5) | 0.356 | 0.276 | 0.239 | 0.435 | 0.368 | 0.328 | 0.442 | 0.308 | 0.258 |
| Maximin+OK | 0.359 | 0.28 | 0.241 | 0.454 | 0.37 | 0.33 | 0.446 | 0.311 | 0.257 |
| SRS+OK | 0.397 | 0.311 | 0.265 | 0.452 | 0.383 | 0.346 | 0.418 | 0.32 | 0.272 |
| Systematic+OK | 0.373 | 0.27 | 0.235 | 0.429 | 0.365 | 0.329 | 0.419 | 0.307 | 0.258 |

## hotspot_f1 (mean)

| method | anisotropic_matern B=80 | anisotropic_matern B=140 | anisotropic_matern B=200 | hotspot B=80 | hotspot B=140 | hotspot B=200 | linear_gradient B=80 | linear_gradient B=140 | linear_gradient B=200 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK(q=5) | 0.63 | 0.715 | 0.754 | 0.604 | 0.675 | 0.709 | 0.705 | 0.774 | 0.809 |
| AL-MI+OK(q=5) | 0.631 | 0.712 | 0.75 | 0.608 | 0.677 | 0.711 | 0.701 | 0.773 | 0.806 |
| Maximin+OK | 0.622 | 0.708 | 0.751 | 0.569 | 0.679 | 0.707 | 0.696 | 0.774 | 0.811 |
| SRS+OK | 0.58 | 0.676 | 0.719 | 0.54 | 0.641 | 0.688 | 0.697 | 0.753 | 0.801 |
| Systematic+OK | 0.604 | 0.716 | 0.752 | 0.607 | 0.682 | 0.714 | 0.702 | 0.772 | 0.804 |

## re_block (mean)

| method | anisotropic_matern B=80 | anisotropic_matern B=140 | anisotropic_matern B=200 | hotspot B=80 | hotspot B=140 | hotspot B=200 | linear_gradient B=80 | linear_gradient B=140 | linear_gradient B=200 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK(q=5) | 2.725 | 3.28 | 3.572 | 1.87 | 2.255 | 2.485 | 3.478 | 3.948 | 4.186 |
| AL-MI+OK(q=5) | 2.711 | 3.277 | 3.563 | 1.874 | 2.251 | 2.487 | 3.434 | 3.956 | 4.182 |
| Maximin+OK | 2.711 | 3.238 | 3.53 | 1.842 | 2.249 | 2.462 | 3.438 | 3.93 | 4.178 |
| SRS+OK | 2.34 | 2.901 | 3.257 | 1.697 | 2.061 | 2.302 | 3.443 | 3.844 | 4.081 |
| Systematic+OK | 2.565 | 3.309 | 3.575 | 1.876 | 2.252 | 2.496 | 3.489 | 3.931 | 4.172 |

## at_bound (mean)

| method | anisotropic_matern B=80 | anisotropic_matern B=140 | anisotropic_matern B=200 | hotspot B=80 | hotspot B=140 | hotspot B=200 | linear_gradient B=80 | linear_gradient B=140 | linear_gradient B=200 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK(q=5) | 0.285 | 0.13 | 0.02 | 0.38 | 0.14 | 0.03 | 0.17 | 0.015 | 0.0 |
| AL-MI+OK(q=5) | 0.28 | 0.12 | 0.025 | 0.385 | 0.16 | 0.035 | 0.21 | 0.005 | 0.0 |
| Maximin+OK | 0.37 | 0.145 | 0.035 | 0.33 | 0.19 | 0.025 | 0.29 | 0.005 | 0.0 |
| SRS+OK | 0.095 | 0.01 | 0.0 | 0.1 | 0.01 | 0.005 | 0.1 | 0.005 | 0.0 |
| Systematic+OK | 0.6 | 0.06 | 0.015 | 0.36 | 0.12 | 0.06 | 0.18 | 0.015 | 0.0 |

## CRN-paired rmse difference vs Maximin+OK

| scenario | budget | method | diff_rmse | diff_mcse | ratio | ratio_mcse | p_better | n_pairs |
|---|---|---|---|---|---|---|---|---|
| anisotropic_matern | 80 | AL-IMSE+OK(q=5) | -0.003 | 0.0056 | 0.9953 | 0.0089 | 0.5 | 200 |
| anisotropic_matern | 80 | AL-MI+OK(q=5) | -0.0011 | 0.0054 | 0.9982 | 0.0086 | 0.48 | 200 |
| anisotropic_matern | 80 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 80 | SRS+OK | 0.1004 | 0.0063 | 1.1605 | 0.0108 | 0.115 | 200 |
| anisotropic_matern | 80 | Systematic+OK | 0.0327 | 0.0053 | 1.0522 | 0.0088 | 0.255 | 200 |
| anisotropic_matern | 140 | AL-IMSE+OK(q=5) | -0.0094 | 0.0028 | 0.9808 | 0.0056 | 0.57 | 200 |
| anisotropic_matern | 140 | AL-MI+OK(q=5) | -0.009 | 0.0028 | 0.9817 | 0.0057 | 0.54 | 200 |
| anisotropic_matern | 140 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 140 | SRS+OK | 0.0784 | 0.0041 | 1.1592 | 0.0088 | 0.08 | 200 |
| anisotropic_matern | 140 | Systematic+OK | -0.0164 | 0.0032 | 0.9668 | 0.0063 | 0.65 | 200 |
| anisotropic_matern | 200 | AL-IMSE+OK(q=5) | -0.0061 | 0.0022 | 0.9857 | 0.0052 | 0.605 | 200 |
| anisotropic_matern | 200 | AL-MI+OK(q=5) | -0.0039 | 0.002 | 0.9909 | 0.0048 | 0.575 | 200 |
| anisotropic_matern | 200 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 200 | SRS+OK | 0.0599 | 0.0031 | 1.1409 | 0.0075 | 0.055 | 200 |
| anisotropic_matern | 200 | Systematic+OK | -0.0086 | 0.0021 | 0.9798 | 0.0049 | 0.58 | 200 |
| hotspot | 80 | AL-IMSE+OK(q=5) | -0.0168 | 0.008 | 0.9787 | 0.0101 | 0.525 | 200 |
| hotspot | 80 | AL-MI+OK(q=5) | -0.018 | 0.0082 | 0.9772 | 0.0103 | 0.535 | 200 |
| hotspot | 80 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 80 | SRS+OK | 0.0368 | 0.0083 | 1.0467 | 0.0109 | 0.285 | 200 |
| hotspot | 80 | Systematic+OK | -0.0263 | 0.0072 | 0.9666 | 0.0088 | 0.595 | 200 |
| hotspot | 140 | AL-IMSE+OK(q=5) | -0.0009 | 0.0031 | 0.9986 | 0.0048 | 0.525 | 200 |
| hotspot | 140 | AL-MI+OK(q=5) | -0.001 | 0.003 | 0.9984 | 0.0046 | 0.525 | 200 |
| hotspot | 140 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 140 | SRS+OK | 0.0436 | 0.004 | 1.0667 | 0.0063 | 0.18 | 200 |
| hotspot | 140 | Systematic+OK | -0.0058 | 0.0027 | 0.991 | 0.0041 | 0.585 | 200 |
| hotspot | 200 | AL-IMSE+OK(q=5) | -0.004 | 0.0023 | 0.9932 | 0.0039 | 0.59 | 200 |
| hotspot | 200 | AL-MI+OK(q=5) | -0.0051 | 0.0023 | 0.9914 | 0.0039 | 0.55 | 200 |
| hotspot | 200 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 200 | SRS+OK | 0.039 | 0.003 | 1.0661 | 0.0052 | 0.155 | 200 |
| hotspot | 200 | Systematic+OK | -0.0085 | 0.0023 | 0.9856 | 0.0039 | 0.575 | 200 |
| linear_gradient | 80 | AL-IMSE+OK(q=5) | -0.0121 | 0.0076 | 0.983 | 0.0105 | 0.48 | 200 |
| linear_gradient | 80 | AL-MI+OK(q=5) | 0.0039 | 0.0082 | 1.0054 | 0.0115 | 0.485 | 200 |
| linear_gradient | 80 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 80 | SRS+OK | 0.0005 | 0.0077 | 1.0007 | 0.0107 | 0.495 | 200 |
| linear_gradient | 80 | Systematic+OK | -0.0239 | 0.0075 | 0.9666 | 0.0103 | 0.585 | 200 |
| linear_gradient | 140 | AL-IMSE+OK(q=5) | -0.0021 | 0.0054 | 0.9961 | 0.01 | 0.555 | 200 |
| linear_gradient | 140 | AL-MI+OK(q=5) | -0.004 | 0.0051 | 0.9925 | 0.0096 | 0.53 | 200 |
| linear_gradient | 140 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 140 | SRS+OK | 0.0362 | 0.0048 | 1.0677 | 0.0094 | 0.27 | 200 |
| linear_gradient | 140 | Systematic+OK | 0.0002 | 0.0047 | 1.0004 | 0.0088 | 0.5 | 200 |
| linear_gradient | 200 | AL-IMSE+OK(q=5) | -0.0026 | 0.0026 | 0.9943 | 0.0058 | 0.53 | 200 |
| linear_gradient | 200 | AL-MI+OK(q=5) | 0.0004 | 0.0027 | 1.0009 | 0.0059 | 0.49 | 200 |
| linear_gradient | 200 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 200 | SRS+OK | 0.0359 | 0.003 | 1.0797 | 0.0069 | 0.175 | 200 |
| linear_gradient | 200 | Systematic+OK | 0.0031 | 0.0026 | 1.0068 | 0.0057 | 0.47 | 200 |

## CRN-paired coverage95 difference vs Maximin+OK

| scenario | budget | method | diff_coverage95 | diff_mcse | ratio | ratio_mcse | p_better | n_pairs |
|---|---|---|---|---|---|---|---|---|
| anisotropic_matern | 80 | AL-IMSE+OK(q=5) | 0.0166 | 0.0065 | 1.019 | 0.0075 | 0.435 | 200 |
| anisotropic_matern | 80 | AL-MI+OK(q=5) | 0.0149 | 0.0057 | 1.017 | 0.0066 | 0.435 | 200 |
| anisotropic_matern | 80 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 80 | SRS+OK | 0.0433 | 0.006 | 1.0494 | 0.0071 | 0.295 | 200 |
| anisotropic_matern | 80 | Systematic+OK | -0.0096 | 0.0062 | 0.9891 | 0.007 | 0.575 | 200 |
| anisotropic_matern | 140 | AL-IMSE+OK(q=5) | 0.007 | 0.0054 | 1.0077 | 0.006 | 0.46 | 200 |
| anisotropic_matern | 140 | AL-MI+OK(q=5) | 0.0043 | 0.0058 | 1.0048 | 0.0065 | 0.49 | 200 |
| anisotropic_matern | 140 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 140 | SRS+OK | 0.0347 | 0.0051 | 1.0382 | 0.0058 | 0.355 | 200 |
| anisotropic_matern | 140 | Systematic+OK | 0.0319 | 0.0051 | 1.0351 | 0.0058 | 0.285 | 200 |
| anisotropic_matern | 200 | AL-IMSE+OK(q=5) | 0.0012 | 0.0044 | 1.0013 | 0.0047 | 0.465 | 200 |
| anisotropic_matern | 200 | AL-MI+OK(q=5) | -0.0026 | 0.0043 | 0.9973 | 0.0046 | 0.485 | 200 |
| anisotropic_matern | 200 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 200 | SRS+OK | 0.0165 | 0.004 | 1.0177 | 0.0044 | 0.355 | 200 |
| anisotropic_matern | 200 | Systematic+OK | 0.0058 | 0.0038 | 1.0062 | 0.004 | 0.42 | 200 |
| hotspot | 80 | AL-IMSE+OK(q=5) | 0.0401 | 0.013 | 1.0496 | 0.0166 | 0.485 | 200 |
| hotspot | 80 | AL-MI+OK(q=5) | 0.0407 | 0.0133 | 1.0502 | 0.017 | 0.425 | 200 |
| hotspot | 80 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 80 | SRS+OK | 0.0898 | 0.0124 | 1.1109 | 0.0168 | 0.225 | 200 |
| hotspot | 80 | Systematic+OK | 0.0622 | 0.0118 | 1.0768 | 0.0156 | 0.33 | 200 |
| hotspot | 140 | AL-IMSE+OK(q=5) | 0.0103 | 0.0068 | 1.0119 | 0.0079 | 0.435 | 200 |
| hotspot | 140 | AL-MI+OK(q=5) | 0.01 | 0.0062 | 1.0116 | 0.0072 | 0.455 | 200 |
| hotspot | 140 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 140 | SRS+OK | 0.0509 | 0.0055 | 1.0588 | 0.0067 | 0.24 | 200 |
| hotspot | 140 | Systematic+OK | 0.0209 | 0.0057 | 1.0241 | 0.0067 | 0.38 | 200 |
| hotspot | 200 | AL-IMSE+OK(q=5) | 0.0011 | 0.0046 | 1.0012 | 0.0052 | 0.45 | 200 |
| hotspot | 200 | AL-MI+OK(q=5) | -0.0014 | 0.0047 | 0.9985 | 0.0052 | 0.51 | 200 |
| hotspot | 200 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 200 | SRS+OK | 0.0194 | 0.0034 | 1.0217 | 0.0039 | 0.295 | 200 |
| hotspot | 200 | Systematic+OK | -0.0089 | 0.006 | 0.99 | 0.0066 | 0.495 | 200 |
| linear_gradient | 80 | AL-IMSE+OK(q=5) | 0.0428 | 0.0123 | 1.0661 | 0.0197 | 0.465 | 200 |
| linear_gradient | 80 | AL-MI+OK(q=5) | 0.033 | 0.0134 | 1.051 | 0.0212 | 0.48 | 200 |
| linear_gradient | 80 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 80 | SRS+OK | 0.1149 | 0.0132 | 1.1774 | 0.0225 | 0.26 | 200 |
| linear_gradient | 80 | Systematic+OK | 0.0567 | 0.012 | 1.0876 | 0.0195 | 0.335 | 200 |
| linear_gradient | 140 | AL-IMSE+OK(q=5) | 0.0076 | 0.0087 | 1.0092 | 0.0107 | 0.45 | 200 |
| linear_gradient | 140 | AL-MI+OK(q=5) | 0.0143 | 0.0083 | 1.0175 | 0.0102 | 0.42 | 200 |
| linear_gradient | 140 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 140 | SRS+OK | 0.0408 | 0.0078 | 1.0499 | 0.0099 | 0.355 | 200 |
| linear_gradient | 140 | Systematic+OK | 0.0236 | 0.0076 | 1.0289 | 0.0095 | 0.34 | 200 |
| linear_gradient | 200 | AL-IMSE+OK(q=5) | 0.005 | 0.0039 | 1.0058 | 0.0044 | 0.465 | 200 |
| linear_gradient | 200 | AL-MI+OK(q=5) | 0.0007 | 0.0043 | 1.0008 | 0.005 | 0.525 | 200 |
| linear_gradient | 200 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 200 | SRS+OK | 0.0134 | 0.0043 | 1.0153 | 0.005 | 0.38 | 200 |
| linear_gradient | 200 | Systematic+OK | 0.0001 | 0.0039 | 1.0001 | 0.0044 | 0.51 | 200 |
