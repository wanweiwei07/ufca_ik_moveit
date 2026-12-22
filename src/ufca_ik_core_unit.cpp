// The solver core and the plugin helpers, compiled as one translation unit.
//
// third_party/ufca_ik/ufca_ik.cpp is included here UNMODIFIED.  The addition below writes the counts of the core,
// which are in a type of an unnamed namespace and are therefore visible only in the same translation unit.  This is
// why the core is included instead of being compiled on its own.
#include "../third_party/ufca_ik/ufca_ik.cpp"

// A rejected model must not enter the plugin's independent refinement for degenerate targets.
API int ufcaik_is_valid(const void* robot) {
    return static_cast<const Robot*>(robot)->valid;
}

// Preparation of the solver for a manipulator that is a variation of one that was prepared before.  The plugin uses
// it for a seven-axis arm: the same arm with another angle of the held joint.
//
// Since version 0.2.0 the core tests nothing when a manipulator is prepared.  It counts for each of the six sets of
// retained joints how often the 16 x 16 problem of the set passed its rank test and how often it failed, and a solve
// tries the first set, in a fixed order, that seldom failed.  A new manipulator has no counts.  This function
// prepares the manipulator like ufcaik_init and then gives it the counts of the manipulator `like`, so that its
// first solves try the set that suits `like`.
//
// The counts are not a restriction.  ufcaik_solve tests the set on every target and goes on to the 24 x 24 fallback
// when the test fails.  Counts that do not suit the new manipulator therefore cost time and no solutions.
//
// `robot` may be the same buffer as `like`.  The joint limits of `like` are not copied (the plugin sets none).
API void ufcaik_init_like(const double* B, const double* Fs, const void* like, void* robot) {
    int counts[12];                                                        // passes [0..5] and failures [6..11] of the six sets
    ufcaik_counts(like, counts);                                           // read first: robot may be like
    ufcaik_init(B, Fs, robot);
    Robot& rb = *(Robot*)robot;
    for (int k = 0; k < 6; k++) {
        rb.np[k].store(counts[k], std::memory_order_relaxed);
        rb.nf[k].store(counts[6 + k], std::memory_order_relaxed);
    }
}
