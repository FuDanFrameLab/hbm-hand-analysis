# HBM Hand | In-hand transfer and little-finger workspaces

MATLAB analysis for *A hybrid biomorphic robotic hand for multimodal manipulation*.
This code folder covers the lower plots of Fig. 4a and Extended Data Figs. 3b,c and 4a,b. The representative hand configurations above the plots in Fig. 4a and the demonstration in Fig. 4b are experimental illustrations outside this analysis.

## MATLAB reproduction

The transfer analyses were tested with MATLAB R2022a and R2022b on Windows. They require only MATLAB and the files in this folder. Keep the folder structure and UTF-8 encoding intact. See the [repository README](../README.md) for the separate geometry requirements.

The runner creates `results/` and saves the generated tables and plots there. To regenerate all five analyses, run the following command from the `transfer/` folder.

```matlab
run_hbm
```

For a single analysis, use one call from the table below. Each job writes under `results/` in a subfolder named after the job. Files of the same name are overwritten. The runner restores the working directory, MATLAB path and random generator state on exit. Allow several minutes for the full run. Motion capture processing and vector graphics export can take longer on some systems.

| Call | Panel | Output |
| --- | --- | --- |
| `run_hbm('fig4a')` | Fig. 4a, lower row | Three diameter-response plots (PDF, PNG) and `*_FINAL_summary.csv` |
| `run_hbm('ed3b')` | Extended Data Fig. 3b | Signed radial–axial profiles and boundary error (PDF, PNG), polygon vertices, error samples and summary metrics (CSV) |
| `run_hbm('ed3c')` | Extended Data Fig. 3c | Fig_Overlay_Min.pdf, Fig_Overlay_Max.pdf and corresponding CSV outlines. The two grids and area comparison are diagnostics. |
| `run_hbm('ed4a')` | Extended Data Fig. 4a | Pinch, Scissor and Hook workspace maps (PDF), per-state masks and counts (CSV) |
| `run_hbm('ed4b')` | Extended Data Fig. 4b | Heatmap_TI, Heatmap_IM and Heatmap_Ring (PDF and CSV) |

The scripts produce analytical plots before final figure assembly. Fonts, transparency and layout may vary by renderer. The code does not reproduce manual figure composition.

## Model inputs and sampling

The solver computes the diameter-dependent G, L and H values and writes the summary CSV files to results/fig4a. It starts from fixed receiver samples for pinch and scissor grip. These are intermediate model inputs. The original index and middle sampling routine drew 1,000 points per finger without recording a random seed in the script. Reading the saved points preserves the sample set used for the analysis. The ring-finger models generate their receiver states at runtime. The recorded transfer outcomes and motion capture trajectories are experimental inputs.

## Inputs and conventions

* [data/transfer_trials.csv](data/transfer_trials.csv) contains the 75 transfer attempts summarized in Supplementary Fig. 10. The Pinch, Scissor and Hook labels correspond to the Pinch, Scissor grip and Fixed hook sheets. Trial IDs are local to each path. The unused date column is omitted. The three Fig. 4a scripts call hbmSuccess to count successes from Outcome separately for each path and diameter. All five trials per condition enter the denominator. The recorded failure types, including Other, are retained. The original trial workbook is not required at runtime.
* data/50-pulp-new.xlsx and 50-side-new.xlsx contain thumb–index grasp candidates for pinch. data/10-nn.xlsx and 10-vv.xlsx contain index–middle candidates for the scissor workspace maps. Columns 2–4 give object centres and 5–7 and 8–10 give contact points in mm. Their Euclidean separation gives the candidate diameter.
* data/index_workspace_samples.csv and middle_workspace_samples.csv contain sampled XYZ positions in mm for the Fig. 4a scissor calculation. It constructs receiver candidates from the two samples. The workspace maps use the precomputed spreadsheets above.
* The fixed-hook models generate ring-finger states directly from the geometry in computeRingGraspCentersAndDiameters_relaxed.m and computeRingBendGraspCentersAndDiameters_firstCapture.m.
* [data/mocap/](data/mocap/README.md) contains four pairs of reference and fingertip marker recordings for Extended Data Fig. 3b. See the linked file guide for recording orientations, frame counts, marker labels and synchronization.

## Reading the results

Fig. 4a evaluates diameters 10, 20, 30, 40 and 50 mm. ThumbIndex, MiddleIndex and Ring denote Twist-to-Pinch, Twist-to-Scissor-grip and Twist-to-Fixed-hook. In the first two paths, G is the normalized receiver candidate count, L combines spatial compatibility and residual mobility, and H = G × L. For the hook, use GR_RingReceiverCapability, LR_RingTransferFactor and HR_Final. The ring calculation combines lock availability and bend closure margin with local residual mobility. Columns labelled Diagnostic are auxiliary quantities.

Extended Data Fig. 3b reports experimental minus theoretical radial boundary at each axial coordinate Z. The two polygon CSVs contain signed R and Z in mm, with NaN separators where applicable. Extended Data Fig. 3c reports ordered convex hulls in **cm** grouped by grasp joint count n. Min uses the fixed minimum diameter and Max uses the capacity of each configuration.

Extended Data Fig. 4a uses the endpoint profiles of the feasible grasp joint counts. The shaded surface is evaluated at the largest feasible n. FT, LT and NT are the plotted full, limited and non-transferable masks. Coverage is 100 × (FT + LT) / total for these disjoint masks. Extended Data Fig. 4b counts the values of n satisfying both size and spatial criteria per candidate state. Only positive counts are plotted. The colour scale spans 1–16. Multiple candidates may project onto the same location. This count is distinct from the percentage of experimental successes.

The original configuration ranges are preserved. Fig. 4a and Extended Data Fig. 4a start with n = 6–22. Extended Data Figs. 3c and 4b use n = 6–21.
