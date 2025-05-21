#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParticleContainer.H>
#include <vector>

struct PIdx
{
    enum { // Particle Attributes stored in amrex::ParticleContainer's struct-of-arrays
        m = 0,
        Px, Py, Pz,
        vx, vy, vz,
        fx, fy, fz,
        nattribs
    };
};

struct GIdx
{
  enum { // Particle Attributes stored in amrex::ParticleContainer's struct-of-arrays
    m = 0,
    Px, Py, Pz,
    vx, vy, vz,
    fx, fy, fz,
    nattribs
  };
};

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
    void SpawnParticlesRandom (int number_of_particles);
    void GridToParticle (amrex::MultiFab &mf);
    void ParticleToGrid(amrex::MultiFab &mf);
    void writeParticles(const int n);
    void updateParticles(amrex::Real dt, amrex::Geometry& gm);
    void CalculateOnParticles();
};
