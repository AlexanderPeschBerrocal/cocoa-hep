// Direct tests of the calorimeter readout binning (CaloBinning.hh, issue #103).
// Usage: test_calo_binning   (exit 0 on success)
#include "CaloBinning.hh"

#include <cmath>
#include <cstdio>
#include <utility>

namespace {

int failures = 0;

void expect(const char* what, std::pair<int, int> got, std::pair<int, int> want)
{
    if (got != want) {
        std::printf("FAIL %s: got (%d, %d), want (%d, %d)\n", what, got.first, got.second, want.first, want.second);
        ++failures;
    }
}

// eta of a point as SteppingAction::CellIndex computes it
double eta_of(double x, double y, double z)
{
    const double r_sqr = x * x + y * y;
    return -1 * std::log(std::tan(0.5 * std::acos(z / std::pow(r_sqr + z * z, 0.5))));
}

}  // namespace

int main()
{
    const double max_eta = 3.0;
    const double two_pi = 2 * M_PI;
    for (int n : {1, 8, 64, 256}) {
        const double d_eta = 2 * max_eta / n;
        const double d_phi = two_pi / n;
        auto bin = [&](double eta, double phi) { return CaloEtaPhiBin(eta, phi, n, d_eta, d_phi, max_eta); };
        char what[128];

        // Outer edges of the acceptance belong to the first and last bins.
        std::snprintf(what, sizeof what, "n=%d eta=-3", n);
        expect(what, bin(-max_eta, 1.0), {0, (int)std::floor(1.0 / d_phi)});
        std::snprintf(what, sizeof what, "n=%d eta=+3", n);
        expect(what, bin(max_eta, 1.0), {n - 1, (int)std::floor(1.0 / d_phi)});
        std::snprintf(what, sizeof what, "n=%d eta=+3+3e-15 (acos rounding)", n);
        expect(what, bin(max_eta + 3e-15, 0.0), {n - 1, 0});
        std::snprintf(what, sizeof what, "n=%d eta=-3-3e-15 (acos rounding)", n);
        expect(what, bin(-max_eta - 3e-15, 0.0), {0, 0});

        // phi = 0 and the seam: phi = 2 pi comes from a point just below 0.
        std::snprintf(what, sizeof what, "n=%d phi=0", n);
        expect(what, bin(0.1, 0.0), {(int)std::floor((max_eta + 0.1) / d_eta), 0});
        std::snprintf(what, sizeof what, "n=%d phi=-0", n);
        expect(what, bin(0.1, -0.0), {(int)std::floor((max_eta + 0.1) / d_eta), 0});
        std::snprintf(what, sizeof what, "n=%d phi=2pi", n);
        expect(what, bin(0.1, two_pi), {(int)std::floor((max_eta + 0.1) / d_eta), n - 1});
        const double just_below_zero = std::atan2(-1e-17, 1.0) + two_pi;  // as CellIndex computes it
        std::snprintf(what, sizeof what, "n=%d phi=atan2(-1e-17,1)+2pi", n);
        expect(what, bin(0.1, just_below_zero), {(int)std::floor((max_eta + 0.1) / d_eta), n - 1});

        // Internal edges: points 1e-9 on either side go to the neighbouring bins.
        for (int k = 1; k < n; ++k) {
            const double eta_edge = -max_eta + k * d_eta;
            const double phi_edge = k * d_phi;
            std::snprintf(what, sizeof what, "n=%d below internal edge %d", n, k);
            expect(what, bin(eta_edge - 1e-9, phi_edge - 1e-9), {k - 1, k - 1});
            std::snprintf(what, sizeof what, "n=%d above internal edge %d", n, k);
            expect(what, bin(eta_edge + 1e-9, phi_edge + 1e-9), {k, k});
        }

        // Genuinely outside the acceptance, and invalid input.
        std::snprintf(what, sizeof what, "n=%d eta=3+1e-6 outside", n);
        expect(what, bin(max_eta + 1e-6, 0.5), {-1, -1});
        std::snprintf(what, sizeof what, "n=%d eta=-3.5 outside", n);
        expect(what, bin(-3.5, 0.5), {-1, -1});
        std::snprintf(what, sizeof what, "n=%d eta=NaN", n);
        expect(what, bin(std::nan(""), 0.5), {-1, -1});
        std::snprintf(what, sizeof what, "n=%d phi=NaN", n);
        expect(what, bin(0.5, std::nan("")), {-1, -1});
    }

    // A point on the outer edge of the endcap (theta = 2 atan(exp(-3))) through
    // the CellIndex eta formula lands in the last bin, in both endcaps.
    const double theta = 2 * std::atan(std::exp(-max_eta));
    for (double r : {150.0, 330.0, 1234.5}) {
        const double z = r / std::tan(theta);
        expect("outer endcap edge, +z", CaloEtaPhiBin(eta_of(r, 0, z), 0.0, 64, 6.0 / 64, two_pi / 64, max_eta),
               {63, 0});
        expect("outer endcap edge, -z", CaloEtaPhiBin(eta_of(r, 0, -z), 0.0, 64, 6.0 / 64, two_pi / 64, max_eta),
               {0, 0});
    }

    if (failures) {
        std::printf("%d failures\n", failures);
        return 1;
    }
    std::printf("PASS: calorimeter binning\n");
    return 0;
}
