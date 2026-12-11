# ANL geometry and native frequencies (2026-12-11)

The additional ANL Cartesian force-difference Hessian and its descent loop
were removed. The geometry worker now finishes when the requested optimizer
converges. Electronic single points and the native frequency job depend on
that geometry and can be submitted in the same dispatcher pass on separate
nodes. Native frequencies gate scientific assembly, not electronic submission.
The native parser retains its existing imaginary-mode and provenance checks.

Legacy `anl_minimum_recovery` / `optimizer.minimum_recovery` fields remain
readable for archived inputs. They enable no calculations. New task graphs
omit the optimizer field. Existing native Gaussian imaginary-mode recovery
uses the already calculated Hessian and is unchanged.

## Already running pre-removal workers

Python workers retain functions loaded before an update. The explicit one-time
upgrade utility is `examples/anl/tools/retire_anl_curvature.py`; it is outside
installed production code. It is not an automatic recovery or future feature.

The utility binds the current task hash and job ID, waits for the legacy
`minimum_candidate_0` snapshot written after optimizer convergence, and checks
its atom order, coordinates, energy, forces, force threshold, and optimizer
trajectory/log agreement. Only then can it stop that allocation's redundant
curvature phase. It waits for terminal scheduler state, verifies the snapshot
again, and records the same geometry without any new QC evaluation. A legacy
worker can begin its first redundant probe before the polling owner sees the
snapshot; that probe is stopped. The optimization is not restarted.

All existing native files remain in place, including incomplete probe output.
An existing failed execution receipt is archived before the geometry handoff;
the handoff receipt and task/artifact hashes identify exactly what was reused.
No incomplete probe is promoted to a thermochemical component. Other native
jobs and their IDs are retained. Repeated invocation is generation checked.
The matching native Hessian is mandatory before assembly even if an old graph
labels its harmonic contribution optional.

After updating the code, publish the request with:

```bash
.venv/bin/python -B examples/anl/tools/retire_anl_curvature.py GRAPH GEOMETRY_TASK
```

For a standalone campaign, retire only the verified login-node dispatcher
owner, leaving its Slurm jobs running, and launch this one-time owner:

```bash
.venv/bin/python -u -B examples/anl/tools/retire_anl_curvature.py GRAPH GEOMETRY_TASK --drive
```

The utility owns the existing `drive.lock`, services the graph while waiting,
and returns to the ordinary dispatcher after the handoff. Do not run a second
owner alongside it. An owner/queue receipt must verify deployment; local
simulated scheduler tests alone do not establish a native completed handoff.

## Validation

Regression tests verify no extra force calls even with legacy controls,
geometry/frequency/energy dependencies, same-pass parallel submission,
incomplete snapshot and scheduler races, immutable native-file retention,
unchanged live sibling jobs, generation replacement rejection, repeated
invocation, and rejection of missing/imaginary/mismatched native frequencies.
Protocol changes retain compatible old optimization results despite obsolete
curvature settings. Electronic theory, state, optimization tolerance, and
native harmonic acceptance criteria are unchanged.
