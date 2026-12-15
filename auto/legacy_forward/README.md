# Archived forward-delay results

These files record the pre-correction calculations for both runs. They use a different signal definition from the current results in [SNR/auto](../README.md). The one exception is `bsr_steps24975/fixed_bin_signals.csv`, the independent fixed-bin diagnostic used to validate the change. The original trajectories and settings remain in the active run directories.

The following notes describe the historical analysis. The corresponding CPU solver outside this directory is unchanged. The active CPU diagnostic integrates the same grid with the corrected placement weight.

## Endpoint diagnostic

The [original solver](../../g3cDiff_QRT_CPU.jl#L124) requests times using a floating-point step up to a difference of two times. Rounding can leave the range one point short. The corresponding G3 entries remain zero, while the other terms in the connected correlation are evaluated. At width 2 this happened in 113 of 401 rows of the upper triangle. At width 3 it happened in 21. The mirror operation propagates these omissions to the lower triangle.

The diagnostic repeats each original Float32 calculation using a range with an explicit endpoint and integer length. The omitted entries explain the signal difference to within 4 × 10⁻¹¹ in all six cases. For the same measured bias, the missing endpoints increase BSR by 0.54% to 11.94%. The primary table uses the complete grid. The original manuscript's exact numerical inputs are unavailable, so the diagnostic describes the current CPU script and cannot prove how the published table was produced.

As a consistency check, the total number of lost triples implied by a published BSR is BSR × |ΔS| × (trajectory count) × B w³ / 27. It should be an integer up to numerical and reporting precision. The original CPU grid gives totals within 0.022 of 294, 635, 35, 79, 3 and 17 in table order. The complete grid instead gives 329.09, 653.10, 36.47, 79.82, 3.07 and 17.09. This is evidence that the earlier grid may have been used. The new simulation directly counted 285, 590, 32, 68, 2 and 9 lost triples.
