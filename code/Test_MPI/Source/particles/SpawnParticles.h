#include <vector>
#include <AMReX.H>
#include <AMReX_MultiFab.H>

std::vector<std::array<amrex::Real, 3>> ParticleListGrid(amrex::RealBox const & domain, amrex::IntVect const & number)
{
    std::vector<std::array<amrex::Real, 3>> out(number[0] * number[1] * number[2]);
    int part_iter = 0;
    const amrex::Real eps = std::numeric_limits<amrex::Real>::epsilon() * 5;
    for(int i = 1; i <= number[0]; i++) {
        for(int j = 1; j <= number[1]; j++) {
            for(int k = 1; k <= number[2]; k++) {
                out[part_iter][0] = (static_cast<amrex::Real>(i-1) / static_cast<amrex::Real>(number[0])) * (domain.length(0)-(2*eps)) + domain.lo(0) + eps;
                out[part_iter][1] = (static_cast<amrex::Real>(j-1) / static_cast<amrex::Real>(number[1])) * (domain.length(1)-(2*eps)) + domain.lo(1) + eps;
                out[part_iter][2] = (static_cast<amrex::Real>(k-1) / static_cast<amrex::Real>(number[2])) * (domain.length(2)-(2*eps)) + domain.lo(2) + eps;
                part_iter++;
            }
        }
    }
    return out;
}