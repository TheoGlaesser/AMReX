#pragma once
#include <AMReX_PlotFileUtil.H>

struct NId // Node Centered Indexes
{
  enum {
    comp1, comp2,
    nattribs
  };
  static const amrex::Vector<std::string> labels;
};


struct CId // Cell Centered Indexes
{
  enum {
    comp1,
    nattribs
  };
  static const amrex::Vector<std::string> labels;
};

struct PIdx
{
    enum { // Particle Attributes stored in amrex::ParticleContainer's struct-of-arrays
        comp1,
        nattribs
    };
    static const amrex::Vector<std::string> labels;
};