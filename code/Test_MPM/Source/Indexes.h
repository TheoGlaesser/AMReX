#pragma once
#include <AMReX_PlotFileUtil.H>

struct NId // Node Centered Indexes
{
  enum {
    m = 0,
    Px, Py, Pz,
    Hx, Hy, Hz,
    vx, vy, vz,
    vx_star, vy_star, vz_star,
    dpdx_corr, dpdy_corr, dpdz_corr,
    fx, fy, fz,
    nattribs
  };
  static const amrex::Vector<std::string> labels;
};


struct CId // Cell Centered Indexes
{
  enum {
    p_corr = 0,
    nattribs
  };
  static const amrex::Vector<std::string> labels;
};

struct PIdx
{
    enum { // Particle Attributes stored in amrex::ParticleContainer's struct-of-arrays
        m = 0,
        Px, Py, Pz,
        vx, vy, vz,
        fx, fy, fz,
        nattribs
    };
    static const amrex::Vector<std::string> labels;
};