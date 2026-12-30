# Historical material

[Current bounds](../BOUNDS.md) · [Research catalog](../research/CATALOG.md) · [Verification](../REPRODUCIBILITY.md)

## Reading a dated result

The [timeline](../HISTORY.md) records each comparison in its original setting. For the strongest value in the reviewed sources, use the histories linked from the current table. The archived paths below remain available to cited releases and scripts.

| Question | Where to look |
|:--|:--|
| Which benchmark was used at the time? | [Comparison history](../HISTORICAL_COMPARISONS.md), [sources](../COMPARISONS.md), [numerical estimates](../NUMERICAL_BENCHMARKS49_96.md) |
| What did an earlier release establish? | [General results](../RESULTS.md), [lattice results](../LATTICE_RESULTS.md), [November release](../RELEASE_NOTES_20261117.md), [release checks](../RELEASE_CHECKS_20261117.md) |
| Which steps changed in November? | [14 November](../CHANGES_20261114.md), [15 November](../CHANGES_20261115.md), [17 November](../CHANGES_20261117.md), [18 November](../CHANGES_20261118.md) |
| What did early replays print? | [Initial log](logs/replay.log), [4D](logs/replay4.log), [4D refinement](logs/replay4_refinement.log), [combined log](logs/replay_with4.log) |

## Two references in the 4D snapshot

The [upstream manifest](../verifications/dim4/refinement_energy20261115/vendor/D4/verify/stage1_v7/MANIFEST.json) fixes the bytes of the [affine latitude note](../verifications/dim4/refinement_energy20261115/vendor/D4/verify/stage1_v7/proofs/current/base/new_work/conditional/AFFINE_LATITUDE_THEOREM.md). Its two relative paths refer to a different layout. The [generator](../verifications/dim4/refinement_energy20261115/vendor/D4/verify/stage1_v7/record/current/base/new_work/conditional/affine_latitude_counts.py) resides under `record/`. The cited JSON was not distributed. These commands produce a new conditional geometry check in a temporary directory.

```sh
stage=verifications/dim4/refinement_energy20261115/vendor/D4/verify/stage1_v7
work=$(mktemp -d)
cp "$stage/record/current/base/new_work/conditional/affine_latitude_counts.py" "$work/"
python -B "$work/affine_latitude_counts.py" --skip-spherical-replay
cat "$work/affine_latitude_certificates.json"
```

This checks both latitude domains conditional on the separate spherical bound A(4, 203/400) ≤ 24. The optional module `mobius_counts` is absent from this snapshot. The conditional calculation alone gives no global density bound. For the 4D optimum see [the exact-value notes](../records/METHODS.md#exact-values).
