#include <vector>
#include <AMReX.H>
#include <AMReX_MultiFab.H>

std::vector<std::array<amrex::Real, 3>> ParticleListGrid(amrex::RealBox const & domain, amrex::IntVect const & number)
{
    std::vector<std::array<amrex::Real, 3>> out(number[0] * number[1] * number[2]);
    int part_iter = 0;
    for(int i = 0; i < number[0]; i++) {
        for(int j = 0; j < number[1]; j++) {
            for(int k = 0; k < number[2]; k++) {
                out[part_iter][0] = (static_cast<amrex::Real>(i) / static_cast<amrex::Real>(number[0] - 1)) * domain.length(0) + domain.lo(0);
                out[part_iter][1] = (static_cast<amrex::Real>(j) / static_cast<amrex::Real>(number[1] - 1)) * domain.length(1) + domain.lo(1);
                out[part_iter][2] = (static_cast<amrex::Real>(k) / static_cast<amrex::Real>(number[2] - 1)) * domain.length(2) + domain.lo(2);
                part_iter++;
            }
        }
    }
    return out;
}