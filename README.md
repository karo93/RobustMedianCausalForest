# RobustMedianCausalForest

Replication materials for a study on the robustness of median-based causal
trees and forests in the presence of outcome irregularities. Building on [Median-based Splitting Rules for Causal Trees and Forests](https://arxiv.org/abs/2609.07888), the study investigates CATE estimation accuracy, statistical inference, and robustness to outcome contamination within the honest causal forest framework (Athey and Imbens, 2016; Wager and Athey, 2018).

## Overview

The study compares conventional mean-based causal tree splitting with
three median-based splitting criteria anchored on the Hodges–Lehmann
location-shift estimator: Median Squared Deviation (MSD), Median Absolute
Deviation (MAD), and Least Median Squares (LMS).

The simulation study investigates estimation accuracy under heavy-tailed
outcome noise, pointwise confidence intervals using the Bootstrap of
Little Bags (BLB) and the Infinitesimal Jackknife (IJ), and robustness
to mean-shift and variance contamination. The empirical applications
examine sensitivity to outcome contamination using the ACIC, Lalonde,
and Breast Cancer datasets.

The repository provides the methodological implementations and
replication code for the simulation study and empirical applications
reported in the paper.
