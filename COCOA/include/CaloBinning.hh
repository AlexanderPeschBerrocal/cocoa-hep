#ifndef CALOBINNING_HH
#define CALOBINNING_HH

#include <algorithm>
#include <cmath>
#include <utility>

// Readout (eta, phi) bin of a point in a calorimeter cell volume
// (SteppingAction::CellIndex). Bins are [k*d, (k+1)*d) from eta = -max_eta
// and phi = 0; a point on an internal edge goes to the upper bin.
//
// The point lies in a cell volume, i.e. inside the acceptance (issue #103):
// - |eta| up to max_eta + eta_tolerance belongs to the acceptance: acos
//   rounding put pre-step points on the outer edge of the endcap at
//   |eta| = 3 + 3e-15.
// - eta = +max_eta and phi = 2 pi give the index one past the last bin and
//   belong to the last bin. phi = 2 pi arises only from a tiny negative atan2
//   angle plus 2 pi, i.e. from a point just below the phi = 0 seam, which lies
//   in the last bin.
// Returns {-1, -1} outside the acceptance.
// max_eta and the bin widths are long double, as in the configuration: the
// arithmetic in long double keeps the assignment of points on cell boundaries
// unchanged.
inline std::pair<int, int> CaloEtaPhiBin(double eta, double phi, int n_bins, long double d_eta, long double d_phi,
                                         long double max_eta, double eta_tolerance = 1e-9)
{
    if (!(std::abs(eta) <= max_eta + eta_tolerance) || !(phi >= 0) || n_bins < 1)
        return {-1, -1};
    const int eta_bin = std::clamp((int)std::floor((max_eta + eta) / d_eta), 0, n_bins - 1);
    const int phi_bin = std::clamp((int)std::floor(phi / d_phi), 0, n_bins - 1);
    return {eta_bin, phi_bin};
}

#endif
