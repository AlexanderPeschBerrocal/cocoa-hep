#ifndef TRACK_PROFILER_HH
#define TRACK_PROFILER_HH

// Opt-in transport profiling (issue #90). Enabled by the environment variable
// COCOA_PROFILE_TRACKS=<seconds>: every track that takes longer than <seconds>
// of wall time (default 0.5), takes more than 20000 steps or (if charged)
// travels more than 5 m inside the field volume, every track killed by a
// transport limit, and every event, is printed as a "COCOA_PROFILE" key=value
// line. No effect on the output file.

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <string>

#include "G4EventManager.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4ParticleDefinition.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"
#include "G4ios.hh"

namespace TrackProfiler
{
using Clock = std::chrono::steady_clock;

inline double Seconds(Clock::time_point since) {
    return std::chrono::duration<double>(Clock::now() - since).count();
}

inline double Threshold() {
    static const double threshold = [] {
        const char *value = std::getenv("COCOA_PROFILE_TRACKS");
        if (value == nullptr) return -1.0;
        char *end = nullptr;
        const double parsed = std::strtod(value, &end);
        return (end != value && parsed > 0) ? parsed : 0.5;
    }();
    return threshold;
}

inline bool Enabled() { return Threshold() > 0; }

struct TrackState {
    Clock::time_point start;
    double stepping_s = 0;   // wall time inside COCOA's UserSteppingAction
    long steps = 0;
    long field_steps = 0;    // steps starting in a volume with a field manager
    double field_length = 0; // mm
    double ekin0 = 0, p0 = 0, pt0 = 0;
};

struct EventState {
    Clock::time_point start;
    double stepping_s = 0;
    long steps = 0, tracks = 0, slow_tracks = 0;
    double slowest_s = 0;
    int slowest_pdg = 0;
};

inline TrackState &Track() { static TrackState state; return state; }
inline EventState &Event() { static EventState state; return state; }

inline int EventID() {
    const G4Event *event = G4EventManager::GetEventManager()->GetConstCurrentEvent();
    return event ? event->GetEventID() : -1;
}

inline void BeginEvent() {
    if (!Enabled()) return;
    Event() = EventState();
    Event().start = Clock::now();
}

// Called at the start of EndOfEventAction: transport is finished.
inline void EndTransport() {
    if (!Enabled()) return;
    const EventState &e = Event();
    G4cout << "COCOA_PROFILE event event=" << EventID()
           << " transport_s=" << Seconds(e.start)
           << " stepping_action_s=" << e.stepping_s
           << " steps=" << e.steps << " tracks=" << e.tracks
           << " slow_tracks=" << e.slow_tracks
           << " slowest_track_s=" << e.slowest_s
           << " slowest_pdg=" << e.slowest_pdg << G4endl;
}

inline void BeginTrack(const G4Track *track) {
    if (!Enabled()) return;
    TrackState &t = Track();
    t = TrackState();
    t.start = Clock::now();
    const G4ThreeVector p = track->GetMomentum();
    t.ekin0 = track->GetKineticEnergy();
    t.p0 = p.mag();
    t.pt0 = p.perp();
}

inline void Step(const G4Step *step) {
    if (!Enabled()) return;
    TrackState &t = Track();
    ++t.steps;
    const G4VPhysicalVolume *volume = step->GetPreStepPoint()->GetPhysicalVolume();
    if (volume && volume->GetLogicalVolume()->GetFieldManager()) {
        ++t.field_steps;
        t.field_length += step->GetStepLength();
    }
}

inline void EndTrack(const G4Track *track) {
    if (!Enabled()) return;
    const TrackState &t = Track();
    const double elapsed = Seconds(t.start);
    EventState &e = Event();
    ++e.tracks;
    e.steps += t.steps;
    e.stepping_s += t.stepping_s;
    const int pdg = track->GetDefinition()->GetPDGEncoding();
    if (elapsed > e.slowest_s) {
        e.slowest_s = elapsed;
        e.slowest_pdg = pdg;
    }
    const bool long_charged = track->GetDefinition()->GetPDGCharge() != 0 && t.field_length > 5 * m;
    if (elapsed < Threshold() && t.steps <= 20000 && !long_charged) return;
    ++e.slow_tracks;
    const G4VProcess *creator = track->GetCreatorProcess();
    const G4StepPoint *last = track->GetStep() ? track->GetStep()->GetPostStepPoint() : nullptr;
    const G4VProcess *killer = last ? last->GetProcessDefinedStep() : nullptr;
    const G4VPhysicalVolume *volume = track->GetVolume();
    const G4ThreeVector v = track->GetVertexPosition(), x = track->GetPosition();
    G4cout << "COCOA_PROFILE track event=" << EventID()
           << " track_id=" << track->GetTrackID() << " parent_id=" << track->GetParentID()
           << " pdg=" << pdg
           << " creator=" << (creator ? creator->GetProcessName() : G4String("primary"))
           << " ekin0_mev=" << t.ekin0 / MeV << " p0_mev=" << t.p0 / MeV
           << " pt0_mev=" << t.pt0 / MeV
           << " vtx_r_mm=" << v.perp() / mm << " vtx_z_mm=" << v.z() / mm
           << " end_r_mm=" << x.perp() / mm << " end_z_mm=" << x.z() / mm
           << " end_ekin_mev=" << track->GetKineticEnergy() / MeV
           << " end_process=" << (killer ? killer->GetProcessName() : G4String("none"))
           << " end_volume=" << (volume ? volume->GetName() : G4String("none"))
           << " steps=" << t.steps << " field_steps=" << t.field_steps
           << " length_mm=" << track->GetTrackLength() / mm
           << " field_length_mm=" << t.field_length / mm
           << " time_s=" << elapsed << " stepping_action_s=" << t.stepping_s << G4endl;
}

// One line per track killed by a transport limit (reason: field_length,
// step_limit or a calorimeter cut). field_length_mm is the profiler's own path
// in the field volume up to and including this step (Step() runs first), the
// same value as in the track line: SteppingAction sums its own path only while
// the length cutoff is enabled, so with it disabled the line said 0 (issue #192).
inline void Kill(const G4Track *track, const char *reason) {
    if (!Enabled()) return;
    const double field_length = Track().field_length;
    const G4VProcess *creator = track->GetCreatorProcess();
    const G4ThreeVector v = track->GetVertexPosition(), x = track->GetPosition();
    G4cout << "COCOA_PROFILE kill event=" << EventID() << " reason=" << reason
           << " track_id=" << track->GetTrackID() << " parent_id=" << track->GetParentID()
           << " pdg=" << track->GetDefinition()->GetPDGEncoding()
           << " creator=" << (creator ? creator->GetProcessName() : G4String("primary"))
           << " ekin0_mev=" << track->GetVertexKineticEnergy() / MeV
           << " ekin_mev=" << track->GetKineticEnergy() / MeV
           << " pt_mev=" << track->GetMomentum().perp() / MeV
           << " pz_mev=" << track->GetMomentum().z() / MeV
           << " vtx_r_mm=" << v.perp() / mm << " vtx_z_mm=" << v.z() / mm
           << " r_mm=" << x.perp() / mm << " z_mm=" << x.z() / mm
           << " steps=" << track->GetCurrentStepNumber()
           << " field_length_mm=" << field_length / mm
           << " volume=" << (track->GetVolume() ? track->GetVolume()->GetName() : G4String("none")) << G4endl;
}

// Adds the lifetime of the object to the current track's stepping-action time.
struct SteppingTimer {
    Clock::time_point start;
    bool on;
    SteppingTimer() : on(Enabled()) { if (on) start = Clock::now(); }
    ~SteppingTimer() { if (on) Track().stepping_s += Seconds(start); }
};
} // namespace TrackProfiler

#endif
