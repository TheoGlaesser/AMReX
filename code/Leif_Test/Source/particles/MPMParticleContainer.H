#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParticleContainer.H>
#include <vector>

#include "Indexes.h"



class MPMParIter
    : public amrex::ParIter<0, 0, PIdx::nattribs>
{
public:
    using amrex::ParIter<0, 0, PIdx::nattribs>::ParIter;
    using RealVector = amrex::ParIter<0, 0, PIdx::nattribs>::ContainerType::RealVector;

    const std::array<RealVector, PIdx::nattribs>& GetAttribs () const {
        return GetStructOfArrays().GetRealData();
    }

    std::array<RealVector, PIdx::nattribs>& GetAttribs () {
        return GetStructOfArrays().GetRealData();
    }

    const RealVector& GetAttribs (int comp) const {
        return GetStructOfArrays().GetRealData(comp);
    }

    RealVector& GetAttribs (int comp) {
        return GetStructOfArrays().GetRealData(comp);
    }
};

class MPMParticleContainer
    : public amrex::ParticleContainer<0, 0, PIdx::nattribs>
{
public:
    MPMParticleContainer (const amrex::Geometry                      & geom,
                                    const amrex::DistributionMapping & dmap,
                                    const amrex::BoxArray            & ba)
        : amrex::ParticleContainer<0, 0, PIdx::nattribs> (geom, dmap, ba)
        { }

    void SpawnParticlesCustom (const std::vector<std::array<amrex::Real,3>>& custom_positions);
    void GridToParticle (amrex::MultiFab &mf_node, amrex::MultiFab &mf_cell);
    void ParticleToGrid(amrex::MultiFab &mf_node, amrex::MultiFab &mf_cell);
    void writeParticles(const int n);
    void updateParticles(amrex::Real dt, amrex::Geometry& gm, const amrex::Array<int,3>& bc_hi, const amrex::Array<int,3>& bc_lo);
    void CalculateOnParticles();

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    bool apply_bc(int bc, amrex::Real vel_out[AMREX_SPACEDIM], amrex::Real consts_bounce);
};
