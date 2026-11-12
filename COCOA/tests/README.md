# HepMC conversion regressions

From the repository root, with COCOA's dependencies available:

```bash
source setup_cvmfs.sh
cmake -S COCOA -B /tmp/cocoa-hepmc-tests \
  -DWITH_GEANT4_UIVIS=OFF -DCOCOA_BUILD_HEPMC_TESTS=ON
cmake --build /tmp/cocoa-hepmc-tests --target test_hepmc_conversion --parallel 4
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
