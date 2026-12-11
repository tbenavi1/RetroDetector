`provenance/run-logs/B.comparison.txt`, what the five `cmp` commands gave: **[ran]**

```
readings/probe50.junctions.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.junctions.tsv, byte for byte
readings/probe50.cross.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.cross.tsv, byte for byte
readings/probe50.opposed.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.opposed.tsv, byte for byte
readings/probe50.for_review.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.for_review.tsv, byte for byte
readings/probe50.summary.json is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.summary.json, byte for byte
```

`readings/check.json`, whole: **[ran]**

```
{
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 119331,
      "opposed": 9773,
      "other": 5145
    },
    "capped": {
      "same": 43222,
      "opposed": 1536,
      "other": 642
    }
  },
  "by_kind_of_both_groups": {
    "same": 162553,
    "opposed": 11309,
    "other": 5787
  },
  "checks": {
    "a_read_once_for_a_junction": true,
    "the_number_of_readings": true,
    "the_readings_by_kind": true,
    "the_opposed_readings_are_the_published_ones": true
  },
  "same": true
}
```

4 of 4 checks hold, and `same` is `true`. **[ran]**
