# electronFLASH Simulator

Use this manual to set up a research run, inspect its geometry, recover interrupted work and interpret saved outputs. The historical studies describe their own software versions, datasets and assumptions.

## First run

1. Install with `bash scripts/install.sh` (see [installation](installation.md)), then start the app with `efsim`.
2. Start with **Physics → Box dose**. Check the source, applicator, material, box dimensions and dose spacing. Use a fresh output folder.
3. Keep **Jobs** at **auto** and **Simultaneous jobs** at **1**. The initial 10,000 histories run in one job. Choose **Jobs** = **2** to try recovery on this small example.
4. Choose **Run simulation**. The compact monitor shows progress. Restore the main window for the complete log.
5. In **Results**, open the completed run folder. Choose **Dose / isodoses / DVH** to inspect the merged dose. Confirm the units, normalization and selected structures before comparing runs.

## Find a procedure

| Task | Where to start |
| --- | --- |
| Choose inputs, adjust geometry or inspect saved dose | [Desktop guide](electronflash-guide.md) |
| Install on Linux or macOS, or update an installation | [Installation](installation.md) |
| Set a job count, retry a merge or resume after Stop | [Native jobs and recovery](native-jobs.md) |
| Plan here and run on a Slurm cluster or shared machine | [Clusters and shared machines](cluster.md) |
| Change weights or restart a field plan | [Multiple fields](multiple-fields.md) |
| Generate reusable phase space | [Beamline and scoring planes](full-electronflash.md) |
| Check CT placement and mask alignment | [Patient CT](patient-ct.md) or [mouse CT](mouse-ct.md) |
| Understand dose grids, coverage and DVH sampling | [Native anatomy and coarse dose](coarse-dose-native-anatomy.md) |
| Compare water and film | [Water box](water-box.md) and [film preparation](film-preparation.md) |
| Check assumptions before using results | [Transport validation](transport-validation.md) and [analytical dose](analytical-dose.md) |
| Run scripts or notebooks | [Workflow map](workflows.md) |
| Design an applicator or internal insert in OpenGATE | [Geometry prototypes](geometry-prototypes.md) |
| Review desktop timings and water checks | [Stabilization checks](stabilization-validation.md) |
| Compile or share the manual | [Build the manual](documentation.md) |

## Scope

These are research simulations. Scanner calibration remains provisional. A successful run confirms that computation finished. A model change still needs independent validation for the intended comparison. Keep the saved settings, run report, source metadata and environment details with each analysis.
