# Motion capture recordings for Extended Data Fig. 3b

These four recordings measure the reachable workspace of the HBM Hand little finger. Each recording consists of two synchronized TRC files. The named markers define the local coordinate frame. The unnamed markers track the fingertip.

| Run | Orientation | Reference markers | Fingertip markers | Recorded frames per file |
| --- | --- | --- | --- | ---: |
| 1 | Normal, first recording | `little_octompus_grid1-octopus.trc` | `little_octompus_grid1-Unnamed.trc` | 76,744 |
| 2 | Normal, second recording | `octompus_hand2-octopus.trc` | `octompus_hand2-Unnamed.trc` | 22,060 |
| 3 | Inverted | `octompus_reverse1-octopus.trc` | `octompus_reverse1-Unnamed.trc` | 48,915 |
| 4 | Side | `octompus_cemian1-octopus2.trc` | `octompus_cemian1-Unnamed.trc` | 19,750 |

## Reading the files

The file headers specify a nominal sampling rate of 90 Hz and coordinates in millimetres. The analysis estimates the sampling interval from the `Time` column by taking the median interval within each run and then the median across runs. With millisecond precision, this gives 0.011 s, or approximately 90.91 Hz, in the exported metrics. Each row begins with `Frame#`, `Time` (seconds) and `Timestamp`, followed by XYZ coordinate triplets. The MATLAB script matches the two files within each run by `Timestamp` (column 3). The counts above include frames with missing markers.

- Runs 1-3 contain `w1`, `w2`, `w3`, `o1` and `o2`. The midpoint of `o1` and `o2` defines the origin. The projection of `o1 - o2` onto the horizontal plane defines local X. Run 3 reverses local Y and Z to account for the inverted orientation.
- Run 4 contains `o1`, `o2` and `o3`. The origin is again the midpoint of `o1` and `o2`. The three markers define the reference plane for the side view.
- Each `-Unnamed.trc` header reports `NumMarkers = 0`. The data rows can still contain up to three XYZ triplets, depending on visibility. The script estimates the fingertip centre by averaging the retained marker positions. A row with no visible markers contains only the frame and time fields.

## Reproducing the workspace comparison

Keep the original filenames, including the spelling `octompus` and the `-octopus2.trc` suffix for run 4. From the repository’s `transfer/` directory, run `run_hbm('ed3b')` in MATLAB. The analysis uses all valid frames at the default sampling interval. Mirroring across the local Y-Z plane compensates for occlusion and adds no independent recordings.

The [analysis script](../../src/compare_little_finger_workspace_theory_experiment_FINAL.m) writes the workspace plots through the MATLAB runner. After the run, `transfer/results/ed3b/` contains the measured and theoretical profiles, signed radial errors (measured minus theoretical), summary metrics and plots.
