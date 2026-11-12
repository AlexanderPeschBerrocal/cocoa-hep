# HepMC conversion regressions

From the repository root, with COCOA's dependencies available:

```bash
source setup_cvmfs.sh
cmake -S COCOA -B /tmp/cocoa-hepmc-tests \
  -DWITH_GEANT4_UIVIS=OFF -DCOCOA_BUILD_HEPMC_TESTS=ON
cmake --build /tmp/cocoa-hepmc-tests \
  --target test_hepmc_conversion test_hepmc_pythia --parallel 4
ctest --test-dir /tmp/cocoa-hepmc-tests -R '^hepmc_' --output-on-failure
```

These tests invoke the production HepMC-to-Geant4 converter with generated
HepMC events and a small world, without transporting showers. Checks cover
equivalent MeV/GeV and mm/cm inputs, momentum cuts, position/time conversion,
ROOT truth-graph units, displaced ancestor placement, event-wide ancestor
deduplication, world checks and primary/truth ordering after vertex grouping.
Ancestor-search regressions also cover the inclusive radius boundary, a dead
end in the first parent branch, and incoming particles without production
vertices. Missing origins are rejected rather than interpreted as zero.

Additional cases cover vertex-order-independent angular cuts, overlapping
ancestor/descendant selections, dynamical generator masses in MeV/GeV, and
ASCII input failures, event offsets and exhaustion.
Nonfinite x/y/z/ct values are checked for both source and ancestor vertices.
Pythia-specific cases exercise invalid settings, failed initialization,
failed pp generation and exhausted single-particle retries.

## Conversion policies

- When `dR_cut > 0`, the reference is the finite, highest-pT particle with
  HepMC status 21--29. Equal-pT ties use the lower particle barcode. Reference
  discovery precedes selection and includes vertices with final-state children.
  An enabled cut without a suitable reference fails explicitly. This replaces
  the previous traversal-dependent reference choice.
- If both an ancestor and a descendant are selected, only the ancestor is
  emitted; Geant4 transports/decays that branch. Independent particles remain.
- The generated mass and three-momentum define the primary's dynamical state.
  Input energy must agree with `hypot(|p|, mass)` within `1e-9 * max(1 MeV, E)`.
  Nonfinite, negative-mass/energy or inconsistent states fail rather than being
  silently replaced with the nominal PDG mass. Generator masses are already
  converted to MeV with the rest of the event.
- Every HepMC vertex must have finite spatial coordinates and ct before cuts,
  ancestry selection or primary construction. Invalid values fail explicitly.
- Failed Pythia settings, initialization, generation or HepMC conversion stop
  the job with a diagnostic. A failed pp generation is never passed to the
  HepMC adapter. Single-particle generation retains its five-attempt limit;
  success on attempt five is accepted and exhaustion fails explicitly.
- ASCII input must provide every requested event, including any `first_event`
  offset. Missing/unreadable files, malformed events and premature exhaustion
  raise explicit errors. EOF does not write a successful empty event. Choose
  `--nevents`/`beamOn` to fit the available input; partial-input success is not
  supported. Skipped events are deleted after reading.

## Full-executable input checks

After building the main executable, run:

```bash
python COCOA/tests/test_hepmc_cli.py COCOA/build/COCOA
```

This runs a small valid ASCII sample and checks nonzero job exits with clear
diagnostics for missing, empty, malformed and prematurely exhausted input.
It uses reduced calorimeter segmentation, at most two simultaneous jobs and
120-second per-job timeouts. Logs and results are retained in a printed `/tmp`
directory. These checks are separate from the fast CTest converter suite and
require the full simulation runtime/physics data. The committed fixture has
one 10 GeV photon and one below-threshold photon at an explicit nonzero vertex.
The same script also runs a two-event minimum-bias smoke test and checks that
invalid Pythia settings, invalid initialization and generation without
initialization produce diagnosed failures rather than segmentation faults.
