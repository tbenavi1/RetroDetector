What step A wrote in the job of part S and in the job of part L (`provenance/run-logs/A.41720591.txt` and `A.41720592.txt`): **[ran]**

```
before: c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
after: 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
step A passed
before: c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
after: 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
step A passed
```

The commit after is `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e`. The step passed in both jobs: the checkout before is at `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, no tracked file of either checkout differs from its commit, the code before has no `LEAST_REACH` and is read from the checkout before, and the code after has it and is read from the checkout after. **[ran]**

Each job wrote `RETRODETECTOR_REVISION in the environment of the job: not set` as its first line (`provenance/slurm/`). **[ran]**
