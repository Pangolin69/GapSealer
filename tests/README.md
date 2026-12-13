# GapSealer Test Cases

Two samples simulated from the tobacco plastome (GenBank Z00044), each with reads, a sample sheet, a configuration sized for a laptop, the simulated truth (`truth/`), and the expected outcome (`expected/`). Run both with `gapsealer test` (about one minute on two cores), one with `gapsealer test case1`, and regenerate the reads first with `gapsealer test --simulate`. Each case runs in `tests/work/<case>/`, which is rebuilt at every test.

| Folder | Simulates |
|---|---|
| `case1_herbarium_skim` | a degraded herbarium specimen, with short damaged fragments, duplicates, nuclear and mitochondrial reads, and three stretches that yielded no reads |
| `case2_rearranged` | a plastome with a 22 kb LSC inversion and an IR 2.5 kb longer than the reference |

`simulate/simulate_case.py` makes the reads, `evaluate.py` aligns a GapSealer plastome to its truth, and `check_expected.py` compares the evaluation with `expected/expected.json`. The design and the results are described in Section 9 of the [manual](../docs/MANUAL.md#9-test-cases).
