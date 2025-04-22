#ifndef MAKE_RHS
#define MAKE_RHS

#include "AMReX_Array4.H"
#include "riemann.H"
#include "pde.H"

/**
 * Define rhs on a cell by cell basis
 */

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
VecLoc
make_rhs (int i, int j, amrex::Array4<amrex::Real const> const& sol_array, amrex::Real dx, amrex::Real dy)
{
    VecLoc Qij, Qx_lo, Qx_hi, Qy_lo, Qy_hi;
    for (int k=0;k<n_dof; ++k) {
        Qij(k,0)   = sol_array(i,j,0,k);
        Qx_lo(k,0) = sol_array(i-1,j,0,k);
        Qx_hi(k,0) = sol_array(i+1,j,0,k);
        Qy_lo(k,0) = sol_array(i,j-1,0,k);
        Qy_hi(k,0) = sol_array(i,j+1,0,k);
    }
    //VecLoc fx_lo = price_c(Qij, Qx_lo, dx*dy, dx*dy, dy, A_x);
    //VecLoc fx_hi = price_c(Qij, Qx_hi, dx*dy, dx*dy, dy, A_x);
    //VecLoc fy_lo = price_c(Qij, Qy_lo, dx*dy, dx*dy, dx, A_y);
    //VecLoc fy_hi = price_c(Qij, Qy_hi, dx*dy, dx*dy, dx, A_y);

    //VecLoc fx_lo = uprice(Qij, Qx_lo, dx*dy, dy, A_x, eigenvalues_x);
    //VecLoc fx_hi = uprice(Qij, Qx_hi, dx*dy, dy, A_x, eigenvalues_x);
    //VecLoc fy_lo = uprice(Qij, Qy_lo, dx*dy, dx, A_y, eigenvalues_y);
    //VecLoc fy_hi = uprice(Qij, Qy_hi, dx*dy, dx, A_y, eigenvalues_y);

    VecLoc fx_lo = rusanov(Qij, Qx_lo, +1., dx*dy, dy, A_x, eigenvalues_x);
    VecLoc fx_hi = rusanov(Qij, Qx_hi, -1., dx*dy, dy, A_x, eigenvalues_x);
    VecLoc fy_lo = rusanov(Qij, Qy_lo, +1., dx*dy, dx, A_y, eigenvalues_y);
    VecLoc fy_hi = rusanov(Qij, Qy_hi, -1., dx*dy, dx, A_y, eigenvalues_y);

    VecLoc rhs = -(fx_hi + fx_lo) - (fy_hi + fy_lo) + source(Qij);

    return rhs;
}
#endif
