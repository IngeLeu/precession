# Phase-precession-like dynamics during beta tACS: analysis code

MATLAB scripts accompanying the manuscript:

**Outcome-dependent shifts in inhibitory phase preference consistent with phase-precession-like dynamics during beta tACS**

Zhou Fang, Sanne ten Oever, Alexander Sack and Inge Leunissen (Maastricht University).

## Contents

- `phase_precession.m`: analysis script for loading behavioral and force data, sliding-window phase analysis, and permutation-based analysis.
- `inhibition_data_phase_precession.m`: computes phase-binned stop-trial behavioral and force metrics in sliding windows.
- `behave_phase_precession.m`: additional phase-binned behavioral analysis function.

## Usage and limitations

The three MATLAB scripts are archived unchanged as supplied by the research team. They are provided as research source code, not as a tested, standalone reproduction package. Study data, input files, and additional analysis functions are not included. Running the code requires the corresponding study inputs, adapting the local file paths, and resolving any missing dependencies (including `cirlincorr`, `permTestResult` and, for the optional stop-only branch, `inhibition_data_phase_precession_stoponly`). Some scripts also contain unresolved variable references.

The settings in the archived script (including the default window size and number of permutations) are those in the supplied source and need not match all final analyses reported in the manuscript. Consult the manuscript for the reported analysis settings.

No participant data are distributed with this repository. Requests for additional resources may be directed to the manuscript's lead contact, Inge Leunissen.

## Citation

Please cite this software archive and the accompanying manuscript. Citation metadata are provided in `CITATION.cff`.

No software license was supplied with the original code.
