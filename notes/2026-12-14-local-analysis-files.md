# Local analysis files: contents and how to reproduce them (2026-12-14)

On 2026-12-14 the uncommitted working files from the pretwitch orientation,
posttwitch export and strain-averaging work were moved out of the repo root
into one local, uncommitted directory:

```
scratch/2026-12-14-pretwitch-posttwitch-analysis-files/
  2026-06-13-posttwitch-snapshot-and-strain-checks/   (was tmp_posttwitch/)
  2026-06-18-strain-averaging-by-lineage-time/        (was strain_averaging/)
  2026-07-23-pretwitch-orientation-axis-movies/       (were in the repo root)
  2026-11-24-ribl-left-right-report/                  (was in the repo root)
```

Each subfolder is dated by when its contents were made. This note records what
each holds and how to regenerate what was generated, so the folder can be
deleted and rebuilt. Nothing here is source of truth: the live pipeline data are
on the OpenShift PVC (`/data/annotations/`), not in these local copies.

Commands are run from the repo root unless stated otherwise. Use Julia 1.12
(`julia +1.12`), which this workspace's `Manifest.toml` is resolved for.

## Getting files from the PVC

Several files below are downloaded recompute-pipeline outputs. Each pipeline run
writes timestamped files (`<ts>` = `yyyy_mm_dd_HHMMSS`) to
`/data/annotations/recompute/`. At the start of the next run, the previous run's
top-level files are moved into `/data/annotations/recompute/archive_<ts>/`.
So an older run's files are normally in its `archive_<ts>/` folder.

The web pods mount the PVC read-only, which is enough to copy files out. `oc` is
provided by the pixi environment in `deployment/` (see `CLAUDE.md`):

```bash
cd deployment
pixi run oc get pods -n shroff-data                        # pick the shroff-data pod
POD=<pod name>
pixi run oc exec -n shroff-data -c show-average-annotations $POD -- \
    ls /data/annotations/recompute/archive_2026_06_13_163834/
pixi run oc cp -n shroff-data -c show-average-annotations \
    $POD:/data/annotations/recompute/archive_2026_06_13_163834/posttwitch_2026_06_13_163834.csv \
    ../scratch/2026-12-14-pretwitch-posttwitch-analysis-files/2026-06-13-posttwitch-snapshot-and-strain-checks/
```

Check with `ls` first: old archives may have been removed. If a run's files are
gone, re-running the pipeline (`notes/trigger-recompute-pipeline.md`) produces
files of the same kind. They get a new timestamp and include every annotation
edit made since, so they won't match the old snapshot.

## 2026-06-13-posttwitch-snapshot-and-strain-checks/

A downloaded snapshot of recompute run `2026_06_13_163834`, and one-off scripts
(17 June 2026) that investigated duplicate (lineage, time) rows in its
posttwitch CSV and checked the fix, plus a per-strain export.

| File | What it is | How to reproduce |
|---|---|---|
| `edited_smoothed_average_annotations_r020_theta020_z030_2026_06_13_163834.h5` | Averaged, smoothed posttwitch annotations, per strain (pipeline step 7) | Copy from the PVC (`archive_2026_06_13_163834/`) |
| `posttwitch_2026_06_13_163834.csv` | Explicit-schema posttwitch CSV: lineage name, minutes post first cleavage, LR/DV/AP µm (pipeline step 8a) | Copy from the PVC, same folder |
| `posttwitch_with_strain_2026_06_13_163834.csv` | The posttwitch rows kept per strain (not averaged), with positional-model cell names | `julia +1.12 --project=. scratch/2026-12-14-pretwitch-posttwitch-analysis-files/2026-06-13-posttwitch-snapshot-and-strain-checks/build_posttwitch_with_strain.jl` (reads the `.h5`, the posttwitch CSV and `ryan_data/MIPAV_PositionalModel_Packer_Naming_Correlations_v6.csv`) |
| `build_posttwitch_with_strain.jl` | Builds the per-strain CSV above | Source |
| `explore.jl`, `explore2.jl`, `explore3.jl` | Find the source of duplicate (lineage, time) rows: positional-model names that map to the same lineage (e.g. ABplapapap / ABprapapap), cells with no lineage mapping, and seam-cell names. Print results; write nothing | Source |
| `diffcheck.jl` | For one seam lineage and timepoint, prints the `.h5` seam-cell coordinates next to the matching rows of the downloaded posttwitch CSV | Source |
| `verify_canon.jl`, `verify_fix.jl` | Check the duplicate-row fix: re-run `resave_for_ben` on the `.h5` and count remaining duplicated (lineage, time) pairs. `verify_canon.jl` also tests `canonical_cell_name_map` and expects 123172 posttwitch rows. Both write intermediate `_for_ben_*.csv` files in this folder and delete them | Source |

The scripts use repo-root-relative paths to this folder. They were updated
when it moved from `tmp_posttwitch/`. Run them with
`julia +1.12 --project=. <path to script>`.

The posttwitch CSV is also the input of `scripts/pretwitch_ap_rank_export.jl`
(PRs #77/#78). That script's default path was `tmp_posttwitch/…`, so pass this
file, or a current pipeline CSV, as its first argument.

## 2026-06-18-strain-averaging-by-lineage-time/

| File | What it is | How to reproduce |
|---|---|---|
| `combined_2026_06_18_160520.csv` | Explicit-schema combined pretwitch + posttwitch CSV from recompute run `2026_06_18_160520`: lineage name, minutes post first cleavage, LR/DV/AP µm (pipeline step 8a) | Copy from the PVC: `/data/annotations/recompute/archive_2026_06_18_160520/combined_2026_06_18_160520.csv` (or top level if that is still the latest run) |
| `average_by_lineage_time.jl` | Interactive analysis: mean, std and count of the coordinates per (lineage, minute), then the lineages present at every minute from 376 to 384. Writes no file; results are left in variables (`averaged`, `df3`) | Source. It reads the CSV by bare file name, so run it from inside this folder: `cd scratch/2026-12-14-pretwitch-posttwitch-analysis-files/2026-06-18-strain-averaging-by-lineage-time && julia +1.12 --project=../../.. -i average_by_lineage_time.jl` |

## 2026-07-23-pretwitch-orientation-axis-movies/

Outputs of the pretwitch orientation-axis work (commit 18d0491 and follow-ups,
merged in PR #65). The generating scripts are on `main` and write to the repo
root. Run them from a checkout of `main` (they aren't on older branches), then
move the outputs here.

| File | What it shows | How to reproduce |
|---|---|---|
| `pretwitch_axis_regression_weights.csv` | Per-lineage ridge-regression weights (`name, n_frames, dv_weight, lr_weight`) that reconstruct DV/LR axes from ~1300 cells' directions from the body centroid (Approach 3) | `julia +1.12 --project=web scripts/regress_pretwitch_axis_weights.jl` |
| `pretwitch_axes_regression.mp4` | Regression-reconstructed AP/DV/LR axes over the pretwitch window. Cells are colored by fitted DV (top) and LR (bottom) weight on a scale fixed for the whole movie | `julia +1.12 --project=web scripts/movie_pretwitch_axes_regression.jl` (needs the weights CSV in the repo root; also saves a few `pretwitch_axes_regression_frame*.png` snapshots) |
| `pretwitch_axes_regression_perframe.mp4` | Same, with the color scale renormalized every frame | `julia +1.12 --project=web scripts/movie_pretwitch_axes_regression_perframe.jl` (same input; same kind of snapshots) |
| `pretwitch_central_spline.mp4` | Pretwitch central spline through terminal seam-cell pairs (none before frame 170), with ancestor cells, L/R connectors and the medial axis | `julia +1.12 --project=web scripts/movie_pretwitch_central_spline.jl` renders this movie and the next one |
| `pretwitch_central_spline_with_surface.mp4` | Same, with the tapered body-surface tube | Same command (also saves snapshot PNGs at frames 1, 31, 91, 151, 181, 271, 361) |
| `pretwitch_orientation_axes.mp4`, `pretwitch_orientation_axes_v2.mp4` | Pretwitch cells with labeled AP/DV/LR axes; earlier versions made before the regression movies | **No generating script was kept.** None is in git history, PR #65 or the saved session transcripts. The axes come from package functions on `main` (`src/demo_averaging/pretwitch_orientation.jl`): `pretwitch_reference_axes` / `pretwitch_axes_at_time` (Approach 1, WormGuides compass) and `pretwitch_axes_from_group_midpoints` (Approach 2, founder-descendant centroids). Which approach each version shows is not recorded. |
| `pretwitch_axis_candidates.mp4` | Candidate DV/LR marker lineages (Approach 3) | **No generating script was kept.** `scripts/scan_pretwitch_axis_candidates.jl` computes and prints the candidate ranking but renders no movie. |

## 2026-11-24-ribl-left-right-report/

| File | What it is | How to reproduce |
|---|---|---|
| `ryan_note_2026_11_24.txt` | Ryan's 2026-11-24 report that RIBL appears on different sides (L vs R) in Show Average Annotations and between timepoints 15 and 16 of `OD1599_NU 120619_Pos2` in the Fix Annotation AP axis tool | Not generated; copied from his message. PR #74 fixed the swapped seam labels behind it, and the Twisted/Untwisted viewer (PR #79) compares a cell's side between the twisted and straightened views. |
