// The solver core and one addition to it, compiled as one translation unit.
//
// third_party/ufca_ik/ufca_ik.cpp is included here UNMODIFIED.  The addition below needs the internal types and
// functions of the core.  They are in an unnamed namespace and are therefore visible only in the same translation
// unit, which is why the core is included instead of being compiled on its own.
#include "../third_party/ufca_ik/ufca_ik.cpp"

// Preparation of the solver for a manipulator that is a variation of one that ufcaik_init has prepared before.
// The plugin uses it for a seven-axis arm: the same arm with another angle of the held joint.
//
// ufcaik_init spends most of its time on the choice of the sets of retained joints.  It solves three random targets
// with each of the six sets and lists the sets whose 16 x 16 problem is regular.  This function takes the list of
// the manipulator `like` and computes only the parts that depend on B and F.
//
// The list is the order in which ufcaik_solve tries the sets.  It is not a restriction.  ufcaik_solve tests the set
// on every target, goes on to the sets that are not listed, and then to the fallback.  A list that does not suit the
// new manipulator therefore costs time and no solutions.
API void ufcaik_init_like(const double* B, const double* Fs, const void* like, void* robot) {
    Robot& rb = *(Robot*)robot;
    if (robot != like) std::memcpy(&rb, like, sizeof(Robot));              // list of the sets, generic matrices, constants
    std::memcpy(rb.B, B, sizeof rb.B); inv_rigid(B, rb.Bi);
    for (int i = 0; i < 6; i++) { std::memcpy(rb.F[i], Fs + 16 * i, sizeof rb.F[i]); inv_rigid(rb.F[i], rb.Fi[i]); }
    Chain ch; double I4[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    for (int k = 0; k < 6; k++) {                                          // left sides that do not depend on the target,
        make_chain(rb, k, I4, ch);                                         // exactly as in ufcaik_init
        if (constA(k)) left_A(rb, ch.G, rb.Lk[k][0]);
        if (constB(k)) left_B(rb, ch.Gi, rb.Lk[k][1]);
    }
}
