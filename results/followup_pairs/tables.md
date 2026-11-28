# Follow-up: close pairs (M = 200)

Reproducibility: 3600 shared rows compared with the main study, 0 differ.

## coverage95 (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| Maximin+OK | 0.793 | 0.812 | 0.852 | 0.791 | 0.807 | 0.802 | 0.742 | 0.767 | 0.804 |
| MaximinPairs10+OK | 0.819 | 0.854 | 0.868 | 0.826 | 0.842 | 0.846 | 0.733 | 0.761 | 0.802 |
| MaximinPairs20+OK | 0.854 | 0.878 | 0.896 | 0.827 | 0.855 | 0.874 | 0.749 | 0.762 | 0.802 |
| MaximinPairs30+OK | 0.86 | 0.886 | 0.903 | 0.823 | 0.861 | 0.874 | 0.747 | 0.774 | 0.819 |
| SRS+OK | 0.849 | 0.89 | 0.902 | 0.85 | 0.871 | 0.887 | 0.778 | 0.805 | 0.831 |

## rmse (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| Maximin+OK | 0.716 | 0.544 | 0.46 | 1.05 | 0.743 | 0.639 | 0.691 | 0.571 | 0.493 |
| MaximinPairs10+OK | 0.709 | 0.539 | 0.464 | 1.046 | 0.762 | 0.651 | 0.695 | 0.575 | 0.499 |
| MaximinPairs20+OK | 0.695 | 0.552 | 0.465 | 1.092 | 0.788 | 0.666 | 0.69 | 0.583 | 0.497 |
| MaximinPairs30+OK | 0.738 | 0.552 | 0.471 | 1.117 | 0.818 | 0.684 | 0.703 | 0.58 | 0.495 |
| SRS+OK | 0.79 | 0.62 | 0.517 | 1.076 | 0.862 | 0.726 | 0.788 | 0.621 | 0.539 |

## at_bound (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| Maximin+OK | 0.435 | 0.46 | 0.26 | 0.545 | 0.65 | 0.525 | 0.64 | 0.345 | 0.155 |
| MaximinPairs10+OK | 0.47 | 0.275 | 0.205 | 0.44 | 0.45 | 0.29 | 0.565 | 0.32 | 0.175 |
| MaximinPairs20+OK | 0.4 | 0.235 | 0.085 | 0.41 | 0.42 | 0.205 | 0.51 | 0.32 | 0.155 |
| MaximinPairs30+OK | 0.32 | 0.17 | 0.1 | 0.455 | 0.3 | 0.205 | 0.45 | 0.245 | 0.12 |
| SRS+OK | 0.35 | 0.17 | 0.075 | 0.505 | 0.285 | 0.14 | 0.395 | 0.235 | 0.115 |

## re_block (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| Maximin+OK | 2.332 | 2.845 | 3.189 | 1.883 | 2.63 | 2.961 | 3.58 | 3.873 | 4.075 |
| MaximinPairs10+OK | 2.333 | 2.842 | 3.151 | 1.842 | 2.589 | 2.928 | 3.575 | 3.873 | 4.058 |
| MaximinPairs20+OK | 2.337 | 2.814 | 3.142 | 1.742 | 2.514 | 2.888 | 3.608 | 3.846 | 4.062 |
| MaximinPairs30+OK | 2.189 | 2.803 | 3.11 | 1.724 | 2.421 | 2.802 | 3.583 | 3.85 | 4.083 |
| SRS+OK | 2.067 | 2.556 | 2.912 | 1.83 | 2.304 | 2.683 | 3.415 | 3.766 | 3.99 |

## CRN-paired RMSE difference vs Maximin+OK

| scenario | budget | method | diff_rmse | diff_mcse | ratio | ratio_mcse | p_better | n_pairs |
|---|---|---|---|---|---|---|---|---|
| anisotropic_matern | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 20 | MaximinPairs10+OK | -0.0073 | 0.0108 | 0.9898 | 0.0151 | 0.53 | 200 |
| anisotropic_matern | 20 | MaximinPairs20+OK | -0.0217 | 0.0114 | 0.9697 | 0.0156 | 0.56 | 200 |
| anisotropic_matern | 20 | MaximinPairs30+OK | 0.0216 | 0.0108 | 1.0302 | 0.0153 | 0.415 | 200 |
| anisotropic_matern | 20 | SRS+OK | 0.0738 | 0.0138 | 1.103 | 0.0203 | 0.345 | 200 |
| anisotropic_matern | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 35 | MaximinPairs10+OK | -0.0053 | 0.0069 | 0.9902 | 0.0126 | 0.525 | 200 |
| anisotropic_matern | 35 | MaximinPairs20+OK | 0.0081 | 0.0073 | 1.0149 | 0.0135 | 0.455 | 200 |
| anisotropic_matern | 35 | MaximinPairs30+OK | 0.0085 | 0.0073 | 1.0156 | 0.0134 | 0.485 | 200 |
| anisotropic_matern | 35 | SRS+OK | 0.0759 | 0.0085 | 1.1396 | 0.0165 | 0.25 | 200 |
| anisotropic_matern | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 50 | MaximinPairs10+OK | 0.0048 | 0.0047 | 1.0104 | 0.0102 | 0.51 | 200 |
| anisotropic_matern | 50 | MaximinPairs20+OK | 0.005 | 0.0051 | 1.0108 | 0.0111 | 0.485 | 200 |
| anisotropic_matern | 50 | MaximinPairs30+OK | 0.0114 | 0.0049 | 1.0248 | 0.0107 | 0.42 | 200 |
| anisotropic_matern | 50 | SRS+OK | 0.0569 | 0.0061 | 1.1237 | 0.0138 | 0.295 | 200 |
| hotspot | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 20 | MaximinPairs10+OK | -0.0043 | 0.0167 | 0.9959 | 0.0158 | 0.485 | 200 |
| hotspot | 20 | MaximinPairs20+OK | 0.042 | 0.0167 | 1.04 | 0.0162 | 0.42 | 200 |
| hotspot | 20 | MaximinPairs30+OK | 0.0669 | 0.0161 | 1.0637 | 0.0159 | 0.4 | 200 |
| hotspot | 20 | SRS+OK | 0.0258 | 0.018 | 1.0246 | 0.0173 | 0.47 | 200 |
| hotspot | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 35 | MaximinPairs10+OK | 0.0185 | 0.0092 | 1.0249 | 0.0125 | 0.42 | 200 |
| hotspot | 35 | MaximinPairs20+OK | 0.0447 | 0.0097 | 1.0602 | 0.0133 | 0.36 | 200 |
| hotspot | 35 | MaximinPairs30+OK | 0.0753 | 0.0109 | 1.1014 | 0.0154 | 0.29 | 200 |
| hotspot | 35 | SRS+OK | 0.1186 | 0.0127 | 1.1596 | 0.018 | 0.225 | 200 |
| hotspot | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 50 | MaximinPairs10+OK | 0.012 | 0.0054 | 1.0188 | 0.0085 | 0.46 | 200 |
| hotspot | 50 | MaximinPairs20+OK | 0.027 | 0.0058 | 1.0423 | 0.0092 | 0.365 | 200 |
| hotspot | 50 | MaximinPairs30+OK | 0.0449 | 0.0061 | 1.0703 | 0.0097 | 0.3 | 200 |
| hotspot | 50 | SRS+OK | 0.0877 | 0.0079 | 1.1373 | 0.0128 | 0.235 | 200 |
| linear_gradient | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 20 | MaximinPairs10+OK | 0.0042 | 0.0066 | 1.006 | 0.0096 | 0.455 | 200 |
| linear_gradient | 20 | MaximinPairs20+OK | -0.0009 | 0.0064 | 0.9987 | 0.0093 | 0.455 | 200 |
| linear_gradient | 20 | MaximinPairs30+OK | 0.012 | 0.0073 | 1.0174 | 0.0106 | 0.4 | 200 |
| linear_gradient | 20 | SRS+OK | 0.0967 | 0.0126 | 1.14 | 0.0186 | 0.27 | 200 |
| linear_gradient | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 35 | MaximinPairs10+OK | 0.0036 | 0.0066 | 1.0063 | 0.0115 | 0.51 | 200 |
| linear_gradient | 35 | MaximinPairs20+OK | 0.0121 | 0.0067 | 1.0211 | 0.0118 | 0.45 | 200 |
| linear_gradient | 35 | MaximinPairs30+OK | 0.0087 | 0.007 | 1.0152 | 0.0124 | 0.475 | 200 |
| linear_gradient | 35 | SRS+OK | 0.0494 | 0.0085 | 1.0865 | 0.0154 | 0.37 | 200 |
| linear_gradient | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 50 | MaximinPairs10+OK | 0.0063 | 0.0053 | 1.0128 | 0.0108 | 0.485 | 200 |
| linear_gradient | 50 | MaximinPairs20+OK | 0.0041 | 0.0053 | 1.0084 | 0.0109 | 0.505 | 200 |
| linear_gradient | 50 | MaximinPairs30+OK | 0.0022 | 0.0062 | 1.0046 | 0.0127 | 0.5 | 200 |
| linear_gradient | 50 | SRS+OK | 0.0458 | 0.0067 | 1.093 | 0.0141 | 0.295 | 200 |

## CRN-paired coverage difference vs Maximin+OK

| scenario | budget | method | diff_coverage95 | diff_mcse | ratio | ratio_mcse | p_better | n_pairs |
|---|---|---|---|---|---|---|---|---|
| anisotropic_matern | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 20 | MaximinPairs10+OK | 0.0254 | 0.0112 | 1.032 | 0.0143 | 0.41 | 200 |
| anisotropic_matern | 20 | MaximinPairs20+OK | 0.061 | 0.012 | 1.0768 | 0.0158 | 0.32 | 200 |
| anisotropic_matern | 20 | MaximinPairs30+OK | 0.0672 | 0.0117 | 1.0847 | 0.0155 | 0.34 | 200 |
| anisotropic_matern | 20 | SRS+OK | 0.056 | 0.0114 | 1.0706 | 0.0151 | 0.365 | 200 |
| anisotropic_matern | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 35 | MaximinPairs10+OK | 0.042 | 0.01 | 1.0516 | 0.0126 | 0.355 | 200 |
| anisotropic_matern | 35 | MaximinPairs20+OK | 0.0655 | 0.0104 | 1.0806 | 0.0134 | 0.275 | 200 |
| anisotropic_matern | 35 | MaximinPairs30+OK | 0.074 | 0.0095 | 1.091 | 0.0123 | 0.285 | 200 |
| anisotropic_matern | 35 | SRS+OK | 0.0774 | 0.009 | 1.0954 | 0.0118 | 0.25 | 200 |
| anisotropic_matern | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 50 | MaximinPairs10+OK | 0.0154 | 0.0105 | 1.018 | 0.0124 | 0.405 | 200 |
| anisotropic_matern | 50 | MaximinPairs20+OK | 0.0436 | 0.0103 | 1.0511 | 0.0124 | 0.42 | 200 |
| anisotropic_matern | 50 | MaximinPairs30+OK | 0.0508 | 0.0095 | 1.0596 | 0.0116 | 0.35 | 200 |
| anisotropic_matern | 50 | SRS+OK | 0.0495 | 0.0103 | 1.0581 | 0.0125 | 0.355 | 200 |
| hotspot | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 20 | MaximinPairs10+OK | 0.0356 | 0.0114 | 1.0451 | 0.0148 | 0.46 | 200 |
| hotspot | 20 | MaximinPairs20+OK | 0.036 | 0.0108 | 1.0455 | 0.0141 | 0.39 | 200 |
| hotspot | 20 | MaximinPairs30+OK | 0.0329 | 0.0118 | 1.0416 | 0.0154 | 0.445 | 200 |
| hotspot | 20 | SRS+OK | 0.0595 | 0.0122 | 1.0753 | 0.0161 | 0.305 | 200 |
| hotspot | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 35 | MaximinPairs10+OK | 0.0353 | 0.0096 | 1.0438 | 0.0121 | 0.41 | 200 |
| hotspot | 35 | MaximinPairs20+OK | 0.0475 | 0.0081 | 1.0589 | 0.0104 | 0.34 | 200 |
| hotspot | 35 | MaximinPairs30+OK | 0.0537 | 0.0086 | 1.0665 | 0.011 | 0.29 | 200 |
| hotspot | 35 | SRS+OK | 0.0641 | 0.0085 | 1.0794 | 0.011 | 0.28 | 200 |
| hotspot | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 50 | MaximinPairs10+OK | 0.044 | 0.0112 | 1.0548 | 0.0144 | 0.405 | 200 |
| hotspot | 50 | MaximinPairs20+OK | 0.0712 | 0.0111 | 1.0887 | 0.0145 | 0.315 | 200 |
| hotspot | 50 | MaximinPairs30+OK | 0.0712 | 0.0108 | 1.0887 | 0.0142 | 0.32 | 200 |
| hotspot | 50 | SRS+OK | 0.0848 | 0.0111 | 1.1057 | 0.0148 | 0.345 | 200 |
| linear_gradient | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 20 | MaximinPairs10+OK | -0.009 | 0.009 | 0.9879 | 0.012 | 0.505 | 200 |
| linear_gradient | 20 | MaximinPairs20+OK | 0.0074 | 0.0098 | 1.01 | 0.0132 | 0.48 | 200 |
| linear_gradient | 20 | MaximinPairs30+OK | 0.005 | 0.0098 | 1.0067 | 0.0133 | 0.5 | 200 |
| linear_gradient | 20 | SRS+OK | 0.0364 | 0.0095 | 1.049 | 0.013 | 0.39 | 200 |
| linear_gradient | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 35 | MaximinPairs10+OK | -0.006 | 0.0091 | 0.9922 | 0.0119 | 0.495 | 200 |
| linear_gradient | 35 | MaximinPairs20+OK | -0.0054 | 0.0089 | 0.993 | 0.0116 | 0.495 | 200 |
| linear_gradient | 35 | MaximinPairs30+OK | 0.0075 | 0.0094 | 1.0098 | 0.0123 | 0.49 | 200 |
| linear_gradient | 35 | SRS+OK | 0.0384 | 0.0098 | 1.0501 | 0.0131 | 0.345 | 200 |
| linear_gradient | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 50 | MaximinPairs10+OK | -0.0014 | 0.0074 | 0.9982 | 0.0092 | 0.495 | 200 |
| linear_gradient | 50 | MaximinPairs20+OK | -0.0015 | 0.0084 | 0.9981 | 0.0104 | 0.465 | 200 |
| linear_gradient | 50 | MaximinPairs30+OK | 0.0159 | 0.0091 | 1.0198 | 0.0115 | 0.41 | 200 |
| linear_gradient | 50 | SRS+OK | 0.0273 | 0.009 | 1.0339 | 0.0114 | 0.42 | 200 |
