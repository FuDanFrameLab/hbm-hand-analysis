# HBM Hand analysis

MATLAB code and input data for *A hybrid biomorphic robotic hand for multimodal manipulation*.

This repository compares the fingertip workspaces of the hybrid biomorphic (HBM) Hand and a matched anthropomorphic hand. It also examines how object diameter affects in-hand transfers from the little finger to a pinch, scissor grip or fixed hook. The code covers numerical analysis. Robot control, language-model planning and figure assembly are outside its scope.

## Quick start for Fig. 4a

Download and extract the repository to a writable folder. In MATLAB R2022a or R2022b on Windows, set **Current Folder** to the repository root, where `geometry` and `transfer` appear side by side. Run the following commands in the Command Window.

```matlab
cd transfer
run_hbm('fig4a')
cd ..
```

Open `transfer/results/fig4a/`. Each path has a summary CSV and plots in PDF and PNG formats. The column `ExperimentalSuccessRate_pct` should match the percentages below. Each cell represents five attempts, for 75 attempts in total.

| Transfer path | 10 mm | 20 mm | 30 mm | 40 mm | 50 mm |
| --- | ---: | ---: | ---: | ---: | ---: |
| Twist to pinch | 0 | 20 | 40 | 20 | 0 |
| Twist to scissor grip | 0 | 40 | 20 | 20 | 0 |
| Twist to fixed hook | 100 | 100 | 80 | 60 | 40 |

The experimental rates come from [the trial records](transfer/data/transfer_trials.csv). The model computes the transferability index *H* separately. Its values describe transfer capability and do not represent success probabilities.

## Requirements

- The transfer analysis runs with MATLAB alone and reads the supplied inputs.
- For the geometry analyses, use MATLAB R2022a on Windows as a reference environment. The thumb, index and middle finger plots also require Statistics and Machine Learning Toolbox in this release.
- No robot hardware, external services or additional data downloads are needed. Keep the directory structure and input filenames intact.

## Analyses by figure

| Figure | MATLAB command | What it produces |
| --- | --- | --- |
| Fig. 1d, reachability | `compare_hbm_and_conventional_hand` | Fingertip workspace volumes and the union volume for each hand |
| Fig. 3e, model workspaces | `plot_thumb_workspace`, `plot_index_workspace`, `plot_middle_workspace`, `plot_ring_workspace` | Individual finger workspaces and model trajectories |
| Fig. 4a, lower panels | `run_hbm('fig4a')` | Model indices and experimental success rates by diameter |
| Extended Data Fig. 3b | `run_hbm('ed3b')` | Measured and theoretical workspace boundaries and signed errors |
| Extended Data Fig. 3c | `run_hbm('ed3c')` | Workspace outlines for minimum and maximum object sizes |
| Extended Data Fig. 4a | `run_hbm('ed4a')` | Transfer state classifications and coverage by path |
| Extended Data Fig. 4b | `run_hbm('ed4b')` | Counts of feasible grasp joint configurations for each candidate state |

### Transfer analyses

Run the `run_hbm` commands from `transfer/`. Calling `run_hbm` without arguments runs all five transfer analyses and can take several minutes. The runner creates subfolders under `transfer/results/` and overwrites outputs with matching names. See the [transfer guide](transfer/README.md) for the model inputs, units and output columns, and the [motion capture guide](transfer/data/mocap/README.md) for the four paired recordings.

### Geometry analyses

Set **Current Folder** to `geometry/` and run one function at a time. Save any open figures and work in a fresh MATLAB session because these functions close figures and some clear the workspace.

`compare_hbm_and_conventional_hand` uses a fixed seed of 42 and a 2 mm voxel grid. It writes `finger_workspace_volume_comparison.csv`, `whole_hand_workspace_union_comparison.csv` and `normal_hbm_workspace_comparison.mat` to the current folder. For the reachability axis of Fig. 1d, take the cube root of each hand’s union volume and divide both values by the larger cube root.

The other geometry functions display plots and print diagnostics in MATLAB. The four `plot_*_workspace` functions sample points randomly. For repeatable sampling, reset the generator immediately before each function call as shown below.

```matlab
rng(0,'twister')
plot_thumb_workspace
```

This seed allows repeat runs under the same conditions. The sampled points can differ from those used to assemble the original illustration.
