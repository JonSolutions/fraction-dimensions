# continued-fraction-dimensions

This revision replaces the earlier fixed-four-number task with a hidden-input graph-directed pressure engine. The public task is in `instruction.md`. The starter implementation in `environment/` is a coherent legacy approximation: it truncates countable alphabets and estimates edge mass from a right eigenvector only. The reference implementation in `solution/` uses controlled countable-family tails and the left/right Perron pairing.

The sealed verifier first uses fast finite-alphabet gate cases, then hidden graph-directed solve cases and pressure queries. `authoring/` contains non-executed calibration evidence and a higher-resolution oracle used while setting tolerances.
