#ifndef PDE0
#define PDE0

#include "AMReX_Array4.H"
#include "AMReX_Vector.H"
#include "constants.H"

typedef amrex::SmallMatrix<amrex::Real, 4, 1> VecLoc;
typedef amrex::SmallMatrix<amrex::Real, 4, 4> MatLoc;

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
VecLoc
wet_dry_fix (VecLoc Q)
{
    VecLoc q{};
    amrex::Real h  = (Q(0) > 0.) ? Q(0) : 0.;
    amrex::Real r = (h > eps_low) ? 1. : ( (h > eps) ? (h-eps)/(eps_low-eps) : 0.);

    q(0) = h;
    q(1) = r * Q(1);
    q(2) = r * Q(2);
    q(3) = Q(3);
    return q;
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
MatLoc
A_x (VecLoc Q)
{
    MatLoc A{};
    Q = wet_dry_fix(Q);
    amrex::Real h  = Q(0);
    amrex::Real hinv  = sqrt(2)*h/(sqrt(h*h*h*h+std::max(h*h*h*h, eps)));
    amrex::Real u = Q(1)*hinv;
    amrex::Real v = Q(2)*hinv;
    amrex::Real b = Q(3);


    A(0,1) = 1.0;
    A(1,0) = -u * u + grav * h;
    A(1,1) = 2.0 * u;
    A(1,3) = grav * h;
    A(2,0) = -u * v;
    A(2,1) = v;
    A(2,2) = u;

    return A;
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
MatLoc
A_y (VecLoc Q)
{
    MatLoc A{};
    Q = wet_dry_fix(Q);
    amrex::Real h  = Q(0);
    amrex::Real hinv  = sqrt(2)*h/(sqrt(h*h*h*h+std::max(h*h*h*h, eps)));
    amrex::Real u = Q(1)*hinv;
    amrex::Real v = Q(2)*hinv;
    amrex::Real b = Q(3);

    A(0,2) = 1.0;
    A(1,1) = v ;
    A(1,2) = u;
    A(2,0) = -v * v + grav * h;
    A(2,2) = 2*v;
    A(2,2) = grav * h;

    return A;
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
VecLoc
eigenvalues_x (VecLoc Q)
{
    VecLoc ev{};
    Q = wet_dry_fix(Q);
    amrex::Real h  = Q(0);
    amrex::Real hinv  = sqrt(2)*h/(sqrt(h*h*h*h+std::max(h*h*h*h, eps)));
    amrex::Real u = Q(1)*hinv;
    amrex::Real v = Q(2)*hinv;
    amrex::Real b = Q(3);

    ev(0) = u + sqrt(grav * h);
    ev(1) = u - sqrt(grav * h);
    ev(2) = u;

    return ev;
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
VecLoc
eigenvalues_y (VecLoc Q)
{
    VecLoc ev{};
    Q = wet_dry_fix(Q);
    amrex::Real h  = Q(0);
    amrex::Real hinv  = sqrt(2)*h/(sqrt(h*h*h*h+std::max(h*h*h*h, eps)));
    amrex::Real u = Q(1)*hinv;
    amrex::Real v = Q(2)*hinv;
    amrex::Real b = Q(3);

    ev(0) = v + sqrt(grav * h);
    ev(1) = v - sqrt(grav * h);
    ev(2) = v;

    return ev;
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
VecLoc
source (VecLoc Q)
{
    VecLoc S{};
    Q = wet_dry_fix(Q);
    amrex::Real h  = Q(0);
    amrex::Real hinv  = sqrt(2)*h/(sqrt(h*h*h*h+std::max(h*h*h*h, eps)));
    amrex::Real u = Q(1)*hinv;
    amrex::Real v = Q(2)*hinv;
    amrex::Real b = Q(3);

    amrex::Real ub = u;
    amrex::Real vb = v;
    S(1) = - C * ub;
    S(2) = - C * vb;

    return S;
}

#endif
