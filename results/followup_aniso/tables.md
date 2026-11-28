# Follow-up 'aniso' (M = 200)

Field 20 x 10; budgets [20, 35, 50]; pilot 10. Reproducibility: 3600 shared rows compared with the main study, 0 differ.

## rmse (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK | 0.686 | 0.529 | 0.458 | 0.982 | 0.735 | 0.652 | 0.686 | 0.571 | 0.494 |
| AL-IMSE+OK-aniso | 0.687 | 0.497 | 0.416 | 1.225 | 0.844 | 0.692 | 0.726 | 0.607 | 0.529 |
| Maximin+OK | 0.716 | 0.544 | 0.46 | 1.05 | 0.743 | 0.639 | 0.691 | 0.571 | 0.493 |
| Maximin+OK-aniso | 0.674 | 0.508 | 0.411 | 1.236 | 0.793 | 0.655 | 0.694 | 0.574 | 0.505 |

## coverage95 (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK | 0.824 | 0.836 | 0.851 | 0.806 | 0.811 | 0.799 | 0.733 | 0.768 | 0.8 |
| AL-IMSE+OK-aniso | 0.727 | 0.795 | 0.845 | 0.69 | 0.752 | 0.765 | 0.682 | 0.714 | 0.75 |
| Maximin+OK | 0.793 | 0.812 | 0.852 | 0.791 | 0.807 | 0.802 | 0.742 | 0.767 | 0.804 |
| Maximin+OK-aniso | 0.777 | 0.822 | 0.879 | 0.749 | 0.78 | 0.787 | 0.712 | 0.748 | 0.772 |

## crps (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK | 0.403 | 0.313 | 0.27 | 0.562 | 0.426 | 0.381 | 0.414 | 0.34 | 0.292 |
| AL-IMSE+OK-aniso | 0.409 | 0.296 | 0.245 | 0.709 | 0.486 | 0.403 | 0.443 | 0.367 | 0.317 |
| Maximin+OK | 0.427 | 0.324 | 0.271 | 0.599 | 0.431 | 0.374 | 0.415 | 0.341 | 0.291 |
| Maximin+OK-aniso | 0.397 | 0.298 | 0.238 | 0.697 | 0.458 | 0.383 | 0.419 | 0.344 | 0.3 |

## hotspot_f1 (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK | 0.556 | 0.637 | 0.674 | 0.55 | 0.731 | 0.79 | 0.728 | 0.759 | 0.784 |
| AL-IMSE+OK-aniso | 0.56 | 0.672 | 0.726 | 0.417 | 0.66 | 0.763 | 0.702 | 0.752 | 0.773 |
| Maximin+OK | 0.496 | 0.614 | 0.689 | 0.519 | 0.729 | 0.801 | 0.721 | 0.756 | 0.789 |
| Maximin+OK-aniso | 0.55 | 0.646 | 0.722 | 0.385 | 0.69 | 0.786 | 0.721 | 0.756 | 0.781 |

## re_block (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK | 2.349 | 2.894 | 3.168 | 2.009 | 2.649 | 2.925 | 3.604 | 3.886 | 4.067 |
| AL-IMSE+OK-aniso | 2.424 | 3.081 | 3.42 | 1.56 | 2.31 | 2.786 | 3.484 | 3.774 | 3.98 |
| Maximin+OK | 2.332 | 2.845 | 3.189 | 1.883 | 2.63 | 2.961 | 3.58 | 3.873 | 4.075 |
| Maximin+OK-aniso | 2.439 | 3.02 | 3.429 | 1.472 | 2.49 | 2.905 | 3.556 | 3.849 | 4.027 |

## at_bound (mean)

| method | anisotropic_matern B=20 | anisotropic_matern B=35 | anisotropic_matern B=50 | hotspot B=20 | hotspot B=35 | hotspot B=50 | linear_gradient B=20 | linear_gradient B=35 | linear_gradient B=50 |
|---|---|---|---|---|---|---|---|---|---|
| AL-IMSE+OK | 0.555 | 0.42 | 0.235 | 0.72 | 0.7 | 0.475 | 0.565 | 0.275 | 0.14 |
| AL-IMSE+OK-aniso | 0.665 | 0.43 | 0.21 | 0.76 | 0.68 | 0.525 | 0.705 | 0.57 | 0.34 |
| Maximin+OK | 0.435 | 0.46 | 0.26 | 0.545 | 0.65 | 0.525 | 0.64 | 0.345 | 0.155 |
| Maximin+OK-aniso | 0.555 | 0.33 | 0.1 | 0.675 | 0.69 | 0.51 | 0.73 | 0.53 | 0.34 |

## CRN-paired rmse difference vs Maximin+OK

| scenario | budget | method | diff_rmse | diff_mcse | ratio | ratio_mcse | p_better | n_pairs |
|---|---|---|---|---|---|---|---|---|
| anisotropic_matern | 20 | AL-IMSE+OK | -0.0306 | 0.0106 | 0.9573 | 0.0144 | 0.555 | 200 |
| anisotropic_matern | 20 | AL-IMSE+OK-aniso | -0.0292 | 0.0159 | 0.9592 | 0.0218 | 0.525 | 200 |
| anisotropic_matern | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 20 | Maximin+OK-aniso | -0.0423 | 0.0141 | 0.941 | 0.0192 | 0.555 | 200 |
| anisotropic_matern | 35 | AL-IMSE+OK | -0.0153 | 0.0066 | 0.9718 | 0.0119 | 0.585 | 200 |
| anisotropic_matern | 35 | AL-IMSE+OK-aniso | -0.0471 | 0.0083 | 0.9134 | 0.0146 | 0.665 | 200 |
| anisotropic_matern | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 35 | Maximin+OK-aniso | -0.0355 | 0.0081 | 0.9347 | 0.0144 | 0.595 | 200 |
| anisotropic_matern | 50 | AL-IMSE+OK | -0.0013 | 0.0049 | 0.9973 | 0.0106 | 0.52 | 200 |
| anisotropic_matern | 50 | AL-IMSE+OK-aniso | -0.0437 | 0.0057 | 0.9048 | 0.0119 | 0.7 | 200 |
| anisotropic_matern | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 50 | Maximin+OK-aniso | -0.0487 | 0.0055 | 0.8941 | 0.0115 | 0.77 | 200 |
| hotspot | 20 | AL-IMSE+OK | -0.0676 | 0.017 | 0.9356 | 0.0156 | 0.65 | 200 |
| hotspot | 20 | AL-IMSE+OK-aniso | 0.1752 | 0.0192 | 1.1669 | 0.0195 | 0.265 | 200 |
| hotspot | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 20 | Maximin+OK-aniso | 0.1856 | 0.019 | 1.1768 | 0.0196 | 0.27 | 200 |
| hotspot | 35 | AL-IMSE+OK | -0.0078 | 0.008 | 0.9894 | 0.0107 | 0.53 | 200 |
| hotspot | 35 | AL-IMSE+OK-aniso | 0.1015 | 0.0129 | 1.1366 | 0.0179 | 0.265 | 200 |
| hotspot | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 35 | Maximin+OK-aniso | 0.0504 | 0.0122 | 1.0679 | 0.0167 | 0.38 | 200 |
| hotspot | 50 | AL-IMSE+OK | 0.013 | 0.0057 | 1.0203 | 0.0091 | 0.44 | 200 |
| hotspot | 50 | AL-IMSE+OK-aniso | 0.0531 | 0.007 | 1.0831 | 0.0112 | 0.23 | 200 |
| hotspot | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 50 | Maximin+OK-aniso | 0.0162 | 0.0061 | 1.0254 | 0.0096 | 0.455 | 200 |
| linear_gradient | 20 | AL-IMSE+OK | -0.0051 | 0.0069 | 0.9926 | 0.0099 | 0.505 | 200 |
| linear_gradient | 20 | AL-IMSE+OK-aniso | 0.0355 | 0.0087 | 1.0514 | 0.0128 | 0.41 | 200 |
| linear_gradient | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 20 | Maximin+OK-aniso | 0.0031 | 0.007 | 1.0044 | 0.0102 | 0.52 | 200 |
| linear_gradient | 35 | AL-IMSE+OK | -0.0003 | 0.0066 | 0.9994 | 0.0115 | 0.475 | 200 |
| linear_gradient | 35 | AL-IMSE+OK-aniso | 0.0362 | 0.0075 | 1.0633 | 0.0135 | 0.375 | 200 |
| linear_gradient | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 35 | Maximin+OK-aniso | 0.0033 | 0.007 | 1.0058 | 0.0123 | 0.48 | 200 |
| linear_gradient | 50 | AL-IMSE+OK | 0.0009 | 0.0057 | 1.0019 | 0.0116 | 0.48 | 200 |
| linear_gradient | 50 | AL-IMSE+OK-aniso | 0.0365 | 0.0073 | 1.074 | 0.0151 | 0.385 | 200 |
| linear_gradient | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 50 | Maximin+OK-aniso | 0.0123 | 0.0059 | 1.0249 | 0.0122 | 0.46 | 200 |

## CRN-paired coverage95 difference vs Maximin+OK

| scenario | budget | method | diff_coverage95 | diff_mcse | ratio | ratio_mcse | p_better | n_pairs |
|---|---|---|---|---|---|---|---|---|
| anisotropic_matern | 20 | AL-IMSE+OK | 0.0305 | 0.0125 | 1.0384 | 0.0161 | 0.41 | 200 |
| anisotropic_matern | 20 | AL-IMSE+OK-aniso | -0.0661 | 0.0139 | 0.9167 | 0.0169 | 0.665 | 200 |
| anisotropic_matern | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 20 | Maximin+OK-aniso | -0.0159 | 0.012 | 0.9799 | 0.015 | 0.56 | 200 |
| anisotropic_matern | 35 | AL-IMSE+OK | 0.0234 | 0.0095 | 1.0287 | 0.0118 | 0.42 | 200 |
| anisotropic_matern | 35 | AL-IMSE+OK-aniso | -0.0168 | 0.0103 | 0.9793 | 0.0126 | 0.53 | 200 |
| anisotropic_matern | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 35 | Maximin+OK-aniso | 0.0094 | 0.0103 | 1.0115 | 0.0128 | 0.495 | 200 |
| anisotropic_matern | 50 | AL-IMSE+OK | -0.0019 | 0.0109 | 0.9978 | 0.0128 | 0.485 | 200 |
| anisotropic_matern | 50 | AL-IMSE+OK-aniso | -0.0073 | 0.0118 | 0.9915 | 0.0138 | 0.545 | 200 |
| anisotropic_matern | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| anisotropic_matern | 50 | Maximin+OK-aniso | 0.0262 | 0.0108 | 1.0308 | 0.0129 | 0.44 | 200 |
| hotspot | 20 | AL-IMSE+OK | 0.0151 | 0.0114 | 1.0191 | 0.0146 | 0.435 | 200 |
| hotspot | 20 | AL-IMSE+OK-aniso | -0.101 | 0.0126 | 0.8722 | 0.0149 | 0.75 | 200 |
| hotspot | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 20 | Maximin+OK-aniso | -0.0414 | 0.012 | 0.9477 | 0.0147 | 0.68 | 200 |
| hotspot | 35 | AL-IMSE+OK | 0.0037 | 0.0078 | 1.0046 | 0.0097 | 0.475 | 200 |
| hotspot | 35 | AL-IMSE+OK-aniso | -0.0552 | 0.0082 | 0.9316 | 0.0099 | 0.7 | 200 |
| hotspot | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 35 | Maximin+OK-aniso | -0.027 | 0.0093 | 0.9665 | 0.0113 | 0.625 | 200 |
| hotspot | 50 | AL-IMSE+OK | -0.0036 | 0.0115 | 0.9955 | 0.0143 | 0.52 | 200 |
| hotspot | 50 | AL-IMSE+OK-aniso | -0.0374 | 0.0124 | 0.9534 | 0.0151 | 0.605 | 200 |
| hotspot | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| hotspot | 50 | Maximin+OK-aniso | -0.0152 | 0.0112 | 0.9811 | 0.0138 | 0.54 | 200 |
| linear_gradient | 20 | AL-IMSE+OK | -0.0094 | 0.0093 | 0.9873 | 0.0125 | 0.55 | 200 |
| linear_gradient | 20 | AL-IMSE+OK-aniso | -0.0598 | 0.01 | 0.9193 | 0.013 | 0.68 | 200 |
| linear_gradient | 20 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 20 | Maximin+OK-aniso | -0.03 | 0.0091 | 0.9596 | 0.012 | 0.57 | 200 |
| linear_gradient | 35 | AL-IMSE+OK | 0.0009 | 0.0094 | 1.0012 | 0.0123 | 0.49 | 200 |
| linear_gradient | 35 | AL-IMSE+OK-aniso | -0.053 | 0.009 | 0.9308 | 0.0113 | 0.65 | 200 |
| linear_gradient | 35 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 35 | Maximin+OK-aniso | -0.0188 | 0.0095 | 0.9754 | 0.0123 | 0.54 | 200 |
| linear_gradient | 50 | AL-IMSE+OK | -0.0032 | 0.0085 | 0.996 | 0.0105 | 0.505 | 200 |
| linear_gradient | 50 | AL-IMSE+OK-aniso | -0.0534 | 0.0102 | 0.9335 | 0.0123 | 0.65 | 200 |
| linear_gradient | 50 | Maximin+OK | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 200 |
| linear_gradient | 50 | Maximin+OK-aniso | -0.0318 | 0.0089 | 0.9604 | 0.0109 | 0.605 | 200 |
