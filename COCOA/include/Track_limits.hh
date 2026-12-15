#ifndef TRACK_LIMITS_HH
#define TRACK_LIMITS_HH

// Run-level counts of tracks that COCOA kills to bound transport time
// (issue #90). Written to RunInfo; reset at the start of each run.
struct Track_limits
{
    long field_length_kills = 0;      // charged tracks over Max_charged_track_length_in_field_mm
    double field_length_kill_ekin = 0; // their summed kinetic energy at the kill (MeV)
    long step_limit_kills = 0;        // tracks over kMaxSteps steps
    double step_limit_kill_ekin = 0;  // their summed kinetic energy at the kill (MeV)
    // Calorimeter transport cuts (outside the tracker region).
    long neutron_ekin_kills = 0;       // neutrons below Calorimeter_neutron_ekin_cut_mev
    double neutron_ekin_kill_ekin = 0;
    long time_kills = 0;               // tracks after Calorimeter_time_cut_ns
    double time_kill_ekin = 0;
    long calorimeter_entry_kills = 0;  // Kill_particles_entering_calorimeter
    double calorimeter_entry_kill_ekin = 0;

    static constexpr long kMaxSteps = 100000;

    static Track_limits &Get()
    {
        static Track_limits limits;
        return limits;
    }
    void Reset() { *this = Track_limits(); }
};

#endif
