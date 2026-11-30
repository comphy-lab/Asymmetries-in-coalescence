# Asymmetries-in-coalescence
Asymmetries in coalescence: size asymmetry. Still axially symmetric.

## Basilisk (Required)

First-time install (or reinstall):
```bash
curl -sL https://raw.githubusercontent.com/comphy-lab/basilisk-C/main/reset_install_basilisk-ref-locked.sh | bash -s -- --ref=v2026-07-20 --hard
```

Subsequent runs (reuses existing `basilisk/` if same ref):
```bash
curl -sL https://raw.githubusercontent.com/comphy-lab/basilisk-C/main/reset_install_basilisk-ref-locked.sh | bash -s -- --ref=v2026-07-20
```

> **Note**: Replace `v2026-07-20` with the [latest release tag](https://github.com/comphy-lab/basilisk-C/releases).

## Shell Requirements

The runners and shell libraries require **bash 4.2 or newer** for associative
arrays and `declare -g`. Hamilton, Snellius and any current Linux workstation
satisfy this. On macOS the system `/bin/bash` is 3.2 and has never been
supported; install a current bash (for example `brew install bash`) and run the
scripts with that.

## Repository Structure

```
├── simulationCases/                 Main simulation code
│   ├── coalescenceBubble.c         General driver: finite Rr, arbitrary χ
│   ├── burstingBubbleInfiniteRr.c  Rr→∞ driver, arbitrary χ: foot.dat + every component + jet history
│   └── coalescenceBubble-tag.c     Shape tracking (swimming-bubbles project)
├── src-local/                       Custom Basilisk headers
│   ├── two-phase-tag.h             Two-phase flow with interface tagging
│   ├── parse_params.sh             Parameter file parsing library
│   └── solver_args.sh              Canonical 25-argument solver contract
├── postProcess/                     Post-processing tools
│   ├── getData-generic.c           Field extraction on structured grids
│   ├── getFacet.c                  Interface geometry extraction
│   ├── getCOM.c                    Center of mass extraction
│   ├── Video-generic.py            Frame-by-frame visualization pipeline
│   └── render_contour_pulse.py     Render lightweight live contour interfaces
├── BayesianWorkflow/                 Bayesian contour campaign state machine
│   ├── contour_campaign.py         Propose, submit, collect, and gate iterations
│   ├── materialize_cases.py        Validate proposals against initial shapes
│   ├── result_quality.py            Compute KE/facet corruption evidence
│   └── run_one_contour_case.sh     Run and classify one OpenMP case
├── runSimulation.sh                 Single case runner (OpenMP/MPI)
├── runParameterSweep.sh             Parameter sweep runner
├── runPostProcess-Ncases.sh         Batch post-processing runner
├── default.params                   Single-case configuration
├── sweep.params                     Sweep configuration template
├── runSweepSnellius.sbatch          SLURM script for Snellius HPC
├── runSweepHamilton.sbatch          Legacy sequential MPI runner
├── runBurstingBubbleInfiniteRr.sbatch  Packed Rr→∞ ladder (Snellius, genoa)
├── runContourHamilton.sbatch        Packed 16-case Hamilton runner
├── runContourSnellius.sbatch        Packed 16-case Snellius (genoa) runner
├── runContourLocal.sh               Bounded local-systemd/OpenMP runner
├── docs/                            Authored public reports (Markdown, LaTeX, PDF)
└── .github/docs/                    Generated GitHub Pages site (do not hand-edit)
```

## Simulation Files

This project contains three simulation drivers:

### coalescenceBubble.c (Primary)
The main simulation file used for all production runs. Outputs:
- `i dt t ke Xc Vcm` (6 columns)

### burstingBubbleInfiniteRr.c
The $R_r \to \infty$ driver for arbitrary wall clearance $\chi$ — near-wall
half-space ($\chi \ll 1$, `wallClearance` small) through bulk
($\chi \to \infty$, `wallClearance = -1`). Wraps `coalescenceBubble.c`
(same solver stack, same argv contract) and adds the jet-foot series
(`foot.dat`), a per-component census (`components.log`), the jet time series
(`jet.log`, including the jet radius at the undisturbed-surface station),
and `DETACH_STOP=0` so every case runs to its horizon. Supersedes the former
`halfspaceJet.c` and `burstingBubbleDropMap.c`.

### coalescenceBubble-tag.c (different project)
Belongs to the **swimming-bubbles** project (currently awaiting Detlef's
review); it lives here for historical reasons only. Interface tagging for
detailed shape tracking of the largest connected bubble region. Outputs:
- `i dt t ke Xc Vcm Re ZNp ZSp` (9 columns)
- `Re`: Equatorial radius at center of mass
- `ZNp`: North pole position (positive x on axis)
- `ZSp`: South pole position (negative x on axis)

**Note:** Finite-$R_r$ cases run with `coalescenceBubble.c`; $R_r \to \infty$ cases (any $\chi$) run with `burstingBubbleInfiniteRr.c`. The `-tag.c` variant belongs to the swimming-bubbles project.

## Why coalescenceBubble.c (not coalescenceBubble-tag.c)

The running scripts use `coalescenceBubble.c` because:

1. **`distance.h` is incompatible with MPI** - The `distance.h` header (used for computing initial conditions from shape files) cannot be compiled with `-D_MPI=1`
2. **OpenMP is compatible** - `distance.h` works fine with OpenMP (`-fopenmp`)
3. **Two-stage execution** - We first run briefly with OpenMP to generate the restart file with initial conditions, then run the full simulation with MPI (which restores from the restart file, bypassing `distance.h`)

The `coalescenceBubble-tag.c` file additionally uses `tag.h` for tracking shape metrics, which adds complexity not needed for basic coalescence studies.

## Running with Scripts (Recommended)

### Single Case
```bash
# Serial execution (both stages: OpenMP for restart, then serial)
./runSimulation.sh default.params
```

```bash
# MPI execution (Stage 1: OpenMP, Stage 2: MPI)
./runSimulation.sh --mpi --cores 8 default.params
```

```bash
# Compile only (check for errors)
./runSimulation.sh --compile-only default.params
```

### Parameter Sweep
```bash
# Dry run (see parameter combinations)
./runParameterSweep.sh --dry-run
```

Sweep files are read as data, never executed. Each non-comment line must be
one of:

- `BASE_CONFIG=<path>`: characters `[A-Za-z0-9._/+-]`, not starting with `-`;
- `CASE_START=<NNNN>` and `CASE_END=<NNNN>`: integers 1000–9999;
- `OUTPUT_TEMPLATE=<template>` (optional): characters `[A-Za-z0-9._/+{}-]`,
  not starting with `-`. Only the `generate_sweep_cases` library function in
  `src-local/parse_params.sh` uses it (`{name}` becomes the value of
  `SWEEP_name`); the launchers accept and ignore it;
- `SWEEP_<name>=<v1>,<v2>,...`: `<name>` is an identifier other than `CaseNo`;
  each value uses `[A-Za-z0-9._+-]` and may start with `-` only before a digit
  or `.` (e.g. `-1.5`).

Any other line is rejected before cases are generated, in both the local and
the cluster launchers.

```bash
# Run all combinations (serial)
./runParameterSweep.sh sweep.params
```

```bash
# Run with MPI (8 cores per case)
./runParameterSweep.sh --mpi --cores 8 sweep.params
```

### HPC (Snellius)
```bash
# Submit parameter sweep to SLURM
sbatch runSweepSnellius.sbatch
```

### Bayesian contour campaign

The rearmable contour workflow uses batches of 16 simulations. Hamilton and
Snellius each run one 16-case Slurm allocation; the local backend launches a
user-systemd unit
and executes three cases at a time by default. Each case receives eight OpenMP
threads, so the workstation default is 24 concurrent threads. The local runner
enforces a hard 48-thread ceiling through `CONTOUR_MAX_THREADS` and uses no MPI.
The simulation detects the first persistent leading-tip detachment during
runtime, writes `classification.status`, and stops after a component above the
configured radius cutoff persists for three checks. It is labelled as an
injected drop only when its volume-weighted axial velocity is positive at
pinch-off. A zero or negative velocity is no-drop; later Rayleigh--Plateau
breakup along the jet is deliberately excluded. The contour-case observation
horizon is `t=1.0` by default.

The campaign controller requires a Bayesian Contour Predictor checkout with
the `--x-candidates` interface (AnjaliML/Bayesian-Contour-Predictor PR #3 or a
later release). Initialise from a canonical seed and exclude any known
configuration-confounded column before proposing:

```bash
module load python/3.10.8
python3 BayesianWorkflow/contour_campaign.py \
  --campaign-root /nobackup/$USER/drop-injection-confined \
  --project-root "$PWD" \
  --predictor-root /nobackup/$USER/Bayesian-Contour-Predictor \
  init --seed NumConfinementSweep-0.csv --exclude-x 8

python3 BayesianWorkflow/contour_campaign.py \
  --campaign-root /nobackup/$USER/drop-injection-confined \
  --project-root "$PWD" \
  --predictor-root /nobackup/$USER/Bayesian-Contour-Predictor \
  advance --submit
```

On a controlled Linux workstation, select the local backend explicitly:

```bash
python3 BayesianWorkflow/contour_campaign.py \
  --campaign-root /path/to/drop-injection-confined \
  --project-root "$PWD" \
  --predictor-root /path/to/Bayesian-Contour-Predictor \
  --backend local \
  advance --submit
```

`runContourLocal.sh` compiles against the ref-locked Basilisk sources under the
project and uses a host-built `qcc`. Set `CONTOUR_QCC` only when `qcc` is not on
the non-interactive `PATH`. Its rolling queue launches a new case as soon as a
worker finishes. Machine-wide per-CPU locks prevent independent contour units
from binding over one another. `CONTOUR_CPU_START` and `CONTOUR_CPU_COUNT`
select the shared physical-core pool; the workstation defaults use CPUs 0--23,
leaving CPUs 24--31 free for interactive work. Do not count SMT siblings as
extra CFD cores without a measured scaling benefit.

`advance --submit` is idempotent. It collects only complete 16-row result
tables, submits the next batch, stops for manual selection after iteration 8,
and stops permanently at the configured final iteration. Radius-ratio
proposals are confined to `simulationCases/DataFiles/`; post-hoc rounding is
rejected because it changes acquisition scores.

At the iteration-8 checkpoint, generate (but do not approve) the review file
with `propose-manual-batch`, edit it only for an explicit physics or
information-gain reason, then install it with `approve-manual-batch`. A failed
or timed-out allocation remains unresolved; after inspection, `retry --submit`
creates a clean `attempt-NN` directory containing only unresolved cases at
adjacent, non-colliding Oh values (1% steps by default). Every replacement is
recorded in `replacements.csv`; superseded evidence stays auditable but can
never be promoted under the new coordinate.
Collection merges resolved labels across attempts in the original 16-case order
without overwriting earlier evidence.

Contour runs can enable the feature-driven drill with
`CONTOUR_DRILL_AMR=1`. The controller begins at a configured lower level and
uses persistent target-region curvature demand to arm. Before ARM, the entire
domain is capped at `CONTOUR_DRILL_START`; after ARM, `MAXlevel` is released
only in the capillary-wave, focusing and jet band while the parent-bubble
exterior remains capped at `CONTOUR_DRILL_FOCUS`. FIRE records persistent tip
advance for diagnostics. The public defaults are conservative; the drill is
off unless a campaign explicitly enables it. Calibrate labels and first-drop
radii against fixed-level references before production. Rayleigh--Plateau
component counts are not drill triggers.

`CONTOUR_DRILL_REGIONAL_ONLY=1` is the conservative mode: the complete
wave/focus/jet band remains at `MAXlevel` for the whole run and only the parent
bubble exterior is capped. Use this when dynamic pre-jet coarsening changes a
boundary label or first-drop size.

### Half-space asymptote (`Rr -> infinity`)

The large-radius limit is not represented by an arbitrarily large second
bubble. It is a unit bubble coalescing with a locally flat gas--liquid
interface. The reusable `Bo0.0000.dat` geometry is generated from the
Bursting-Bubble sphere--plane construction:

```bash
python3 postProcess/generate_Bo0_IC.py \
  --delta 0.01 --rmax 32 \
  --out simulationCases/DataFiles/Bo0.0000.dat
```

Run this limit as a separate anchor with `x=inf` in its `cases.csv`; do not
feed it into Bayesian acquisition. `CONTOUR_WALL_CLEARANCE=0.027` matches the
physical south-pole clearance of the finite-map runs at nominal
`zWall=0.05`. The solver retains the canonical Bursting-Bubble right boundary
at `x=4`, giving `L0=min(zWall+6,16)=6.0472`. At Level 11 the 0.027 wall film
spans about 9.15 cells. Keep the map-wide physical detection threshold
`dropRadiusMin=0.015625`; do not silently shrink it when the half-space domain
is narrowed.

```bash
CONTOUR_GEOMETRY_MODE=halfspace \
CONTOUR_WALL_CLEARANCE=0.027 \
CONTOUR_MAXLEVEL=11 \
CONTOUR_DROP_RADIUS_MIN=0.015625 \
CONTOUR_THREADS_PER_CASE=8 \
CONTOUR_WORKERS=2 \
CONTOUR_MAX_THREADS=48 \
./runContourLocal.sh /path/to/halfspace-anchor-batch
```

Plot the resolved half-space transition at `1/Rr=0`. The `x=inf` sentinel is
accepted only by `geometryMode=halfspace`; finite-radius materialisation still
requires an exact `InitialConditionRr-*.dat` match.

### Near-symmetric radius ratios (`Rr` in `(1, ~1.15)`)

`InitialConditionRr-*.dat` files are generated by
[`Circles-in-contact`](https://github.com/comphy-lab/Circles-in-contact)'s
`generate_initial_condition.py`, which places a regularised capillary-bridge
fillet of radius `delta` between the two circles (curvature scales as
`~1/delta`). Every `InitialConditionRr-*.dat` in this repository uses
`delta=0.023` **except** `Rr = 1.02, 1.05, 1.07, 1.10`, which use `delta=0.1`.

Reason: `delta=0.023` gives these four points (the closest finite radius
ratios to the exactly-symmetric `Rr=1` case) a fillet curvature sharp enough
to blow up the pressure Poisson solve within the first ~100 timesteps
(`t<0.013`), regardless of drill settings, wisp-removal, or parallelism
(ruled out serial-vs-parallel: identical crash timestep either way). `Rr=1`
itself is unaffected (256 historical runs, all clean). `delta=0.1` resolves
all four cleanly to `t=1`; `delta=0.05` was tested and is insufficient (still
fails, in some cases earlier than the unpatched `delta=0.023` run). Regenerate
with:

```bash
python3 generate_initial_condition.py --delta 0.1 --Rr 1.02,1.05,1.07,1.10 \
  --data-folder simulationCases/DataFiles
```

The original `delta=0.023` files for these four points are archived at
`simulationCases/DataFiles-ORIGINAL-delta0.023-backup-20260715/` on the
Stokes deployment for provenance; they are deterministically regenerable via
the command above with `--delta 0.023` and are not otherwise unique.

For a bounded unattended workstation campaign, initialise a fresh campaign
with explicit numerical and acquisition settings, then run the shell driver:

```bash
python3 BayesianWorkflow/contour_campaign.py \
  --campaign-root /path/to/confined-l11 \
  --project-root "$PWD" \
  --predictor-root /path/to/Bayesian-Contour-Predictor \
  --backend inline init \
  --seed /path/to/resolved-seed.csv \
  --final-iteration 20 --no-manual-checkpoint \
  --case-id-start 6000 --n-new 14 --n-repeats 2 \
  --max-level 11 --drop-radius-min 0.015625 \
  --workers 6 --threads-per-case 4 --max-threads 48 \
  --unit-prefix dropinj-l11 --allow-unbracketed-edges \
  --posterior-samples 64

./runContourCampaignLoop.sh \
  /path/to/confined-l11 \
  /path/to/Bayesian-Contour-Predictor
```

Run the driver in a detached `tmux` session. Its inline backend avoids depending
on login-session-scoped user-systemd services. The driver permits one selective
retry of unresolved cases, then stops with
`needs_attention`. It never reruns resolved cases. Full per-batch measurements,
including first-persistent-detachment radius and volume, are retained under
`measurements/`; the four-column `completed/` tables remain predictor input.

New Hamilton result rows include `max_ke`, `facet_lines`, `quality_state`, and
`quality_reason`. A row fails the conservative corruption gate when its maximum
kinetic energy exceeds 1000, its latest interface has more than 8000 nonblank
facet lines, or either evidence source is missing/non-finite. Failed rows remain
auditable in their attempt but are not promoted or counted as resolved. Rows
without quality columns are backfilled from retained attempt case evidence;
archived legacy tables with no retained `cases/` tree remain valid unless
manually quarantined.

Manual review can quarantine one exact piece of evidence by creating
`quality-quarantine.csv` in the campaign root:

```csv
iteration,attempt,caseId,reason
1,1,5000,corrupt interface confirmed by visual review
```

The exclusion applies only to that iteration, attempt, and case; a clean retry
of the same case remains eligible for collection.

For a full-node launch test, override the production header without editing
the file:

```bash
sbatch -p test --time=00:15:00 runContourHamilton.sbatch \
  /path/to/campaign/iterations/iteration-01
```

On Snellius the equivalent launcher takes the initial-shape directory as a
second argument and forwards any remaining options to `materialize_cases.py`,
so a campaign pins its resolution and geometry at submission time rather than
by editing the script. The accounting project is not hardcoded:

```bash
sbatch -A <account> runContourSnellius.sbatch \
  /scratch-shared/<user>/campaign/iterations/iteration-01 \
  /scratch-shared/<user>/campaign/DataFiles \
  --MAXlevel 14 --tmax 1.0 --dropRadiusMin 0.021005127
```

### Post-Processing
```bash
# Process multiple cases with default settings
./runPostProcess-Ncases.sh 3000 3001 3002
```

```bash
# Process a range of cases
./runPostProcess-Ncases.sh 3000-3010
```

```bash
# Process with 8 CPUs and custom snapshot count
./runPostProcess-Ncases.sh --CPUs 8 --nGFS 100 3000
```

```bash
# Skip video encoding (only generate frames)
./runPostProcess-Ncases.sh --skip-video-encode 3000
```

```bash
# Dry run to preview commands
./runPostProcess-Ncases.sh --dry-run 3000
```

**C Helper Tools** (must be compiled before running):
```bash
qcc -O2 -Wall -disable-dimensions postProcess/getFacet.c -o postProcess/getFacet -lm
qcc -O2 -Wall -disable-dimensions postProcess/getData-generic.c -o postProcess/getData-generic -lm
qcc -O2 -Wall -disable-dimensions postProcess/getCOM.c -o postProcess/getCOM -lm
```

- `getFacet`: Extracts interface facets using PLIC reconstruction
- `getData-generic`: Samples velocity/strain-rate fields on structured grids
- `getCOM`: Computes center of mass position and velocity

**Output locations:**
- `simulationCases/<CaseNo>/Video/` - PNG frames
- `simulationCases/<CaseNo>/<CaseNo>_COMData.csv` - COM time series
- `simulationCases/<CaseNo>/<CaseNo>.mp4` - Encoded video

### Command Line Parameters
The simulation takes 6 arguments: `OhOut RhoIn Rr MAXlevel tmax zWall`
- `OhOut`: Ohnesorge number for outer fluid, based on the small-bubble radius `R_s` (e.g., 1e-2)
- `RhoIn`: Density ratio inner/outer (e.g., 1e-3)
- `Rr`: Radius ratio `R_l/R_s` with `R_s = 1` and `R_l = Rr`; available values: 1.00, 1.50, 2.00, 4.00, 8.00 (matching DataFiles)
- `MAXlevel`: Maximum refinement level (e.g., 10)
- `tmax`: Maximum simulation time (e.g., 40.0)
- `zWall`: Wall position (e.g., 0.01)

## Running Manually (Legacy)

There are two ways to run the codes:

1. Using the vanilla basilisk method:

```bash
cd simulationCases
qcc -I../src-local -O2 -Wall -disable-dimensions coalescenceBubble.c -o coalescenceBubble -lm
./coalescenceBubble 1e-2 1e-3 1.00 12 1.5 0.05
```

2. Using the makefile (can be interactively run using bview browser):

```bash
cd simulationCases
CFLAGS=-DDISPLAY=-1 make coalescenceBubble.tst
```
Check the localhost on coalescenceBubble/display.html. something like: [https://basilisk.fr/three.js/editor/index.html?ws://localhost:7100](https://basilisk.fr/three.js/editor/index.html?ws://localhost:7100) and run interactively.

### To run using openMP, please use the flag -fopenmp

```bash
cd simulationCases
qcc -I../src-local -O2 -Wall -disable-dimensions coalescenceBubble.c -o coalescenceBubble -lm -fopenmp
export OMP_NUM_THREADS=8
./coalescenceBubble 1e-2 1e-3 1.00 12 1.5 0.05
```

**Note:** The code will not directly work with openmpi (with -D_MPI flag and mpirun). To do that, please follow the procedure we use: 

1. Run the following for a few timesteps (stop using tmax=1e-2 or so)
```bash
cd simulationCases
qcc -I../src-local -O2 -Wall -disable-dimensions coalescenceBubble.c -o coalescenceBubble -lm -fopenmp
export OMP_NUM_THREADS=8
./coalescenceBubble 1e-2 1e-3 1.00 12 1e-2 0.05
```

This will generate a "restart" file

2. Do not delete the restart file. Now you can use mpirun, like:

```bash
cd simulationCases
CC99='mpicc -std=c99' qcc -I../src-local -Wall -O2 -D_MPI=1 -disable-dimensions coalescenceBubble.c -o coalescenceBubble -lm
mpirun -np 8 ./coalescenceBubble 1e-2 1e-3 1.00 12 1.5 0.05
```
