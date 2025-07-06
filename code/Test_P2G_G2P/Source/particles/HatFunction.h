#pragma once
#include <AMReX_MultiFabUtil.H>
#include <functional>


auto linear_hat_function_3D = [](const amrex::Real& x, const amrex::Real& y, const amrex::Real& z) -> amrex::Real {
    return x*y*z;
};
