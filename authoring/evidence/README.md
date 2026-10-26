# Calibration evidence

`operator_snapshots.json` contains dense block-operator snapshots at the accepted dimension for two four-state hidden systems. They are authoring evidence only, not grader truth. They were retained to make the block assembly and Perron normalization auditable after the task was redesigned from the original fixed-four-number version.

The sealed verifier uses `tests/corpus.json` and `tests/pressure_calibration.json`. The 36 solve cases were cross-checked against the higher-resolution implementation in `authoring/oracle.py`; the observed maxima used to choose tolerances are recorded in `task.toml`.
