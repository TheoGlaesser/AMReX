#include "Indexes.h"

amrex::Vector<std::string> const NId::labels =
{ 
  "m",
  "Px", "Py", "Pz",
  "Hx", "Hy", "Hz",
  "vx", "vy", "vz",
  "vx_star", "vy_star", "vz_star",
  "dpdx_corr", "dpdy_corr", "dpdz_corr",
  "fx", "fy", "fz"
};

amrex::Vector<std::string> const CId::labels =
{ 
  "p_corr"
};

amrex::Vector<std::string> const PIdx::labels =
{ 
  "m",
  "Px", "Py", "Pz",
  "vx", "vy", "vz",
  "fx", "fy", "fz",
};