#include "particles/MPMParticleContainer.H"

#include <iomanip>

using namespace amrex;

template <typename P>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void interpolate_cic (P const& p, amrex::Real& particle_data,
                      amrex::Array4<amrex::Real const> const& mf_array,
                      amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> const& domain_coords_low,
                      amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> const& cell_sizes)
{
    amrex::Real lx = (p.pos(0) - domain_coords_low[0]) * cell_sizes[0];
    amrex::Real ly = (p.pos(1) - domain_coords_low[1]) * cell_sizes[1];
    amrex::Real lz = (p.pos(2) - domain_coords_low[2]) * cell_sizes[2];

    int i = static_cast<int>(amrex::Math::floor(lx));
    int j = static_cast<int>(amrex::Math::floor(ly));
    int k = static_cast<int>(amrex::Math::floor(lz));

    amrex::Real wx_hi = lx - i;
    amrex::Real wy_hi = ly - j;

    amrex::Real wx_lo = amrex::Real(1.0) - wx_hi;
    amrex::Real wy_lo = amrex::Real(1.0) - wy_hi;

    particle_data = wx_lo*wy_lo*mf_array(i,   j  ,k,0) +
                    wx_lo*wy_hi*mf_array(i,   j+1,k,0) +
                    wx_hi*wy_lo*mf_array(i+1, j  ,k,0) +
                    wx_hi*wy_hi*mf_array(i+1, j+1,k,0);
}

void MPMParticleContainer::InitParticles () {

    if ( ParallelDescriptor::MyProc() == ParallelDescriptor::IOProcessorNumber() ) {

        for(int i = 0; i < 1000; i++) {
            ParticleType p;

            p.id()   = ParticleType::NextID();
            p.cpu()  = ParallelDescriptor::MyProc();

            p.pos(0) = Random() * 2.0 - 1.0;
            p.pos(1) =  Random() * 2.0 - 1.0;
            p.pos(2) = Random() * 2.0 - 1.0;

            std::array<ParticleReal,PIdx::nattribs> attribs;
            attribs[PIdx::m]  = RandomNormal(0.5, 0.15);
            attribs[PIdx::vx] = RandomNormal(0.0, 0.25);
            attribs[PIdx::vy] = RandomNormal(0.0, 0.25);
            attribs[PIdx::vz] = RandomNormal(0.0, 0.25);

            // Add to level 0, grid 0, and tile 0
            // Redistribute() will move it to the proper place.
            std::pair<int,int> key {0,0};
            auto& particle_tile = GetParticles(0)[key];

            particle_tile.push_back(p);
            particle_tile.push_back_real(attribs);
        }
    }

    Redistribute();
}

void
MPMParticleContainer::
GridToParticle (const amrex::MultiFab &mf) {
    const auto& gm = m_gdb->Geom(0); // Get Geometry
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> domain_coords_low = gm.ProbLoArray();
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> cell_sizes = gm.InvCellSizeArray();

    for (MPMParIter pti(*this, 0); pti.isValid(); ++pti) {
        auto& particles = pti.GetArrayOfStructs();
        auto p_ptr = particles().data();
        const Long np  = pti.numParticles();

        auto& attribs = pti.GetAttribs();
        auto particle_data_array = attribs[PIdx::m].data();

        const auto& mf_array = mf[pti].array();

        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
                                    interpolate_cic(p_ptr[i], particle_data_array[i],
                                        mf_array, domain_coords_low, cell_sizes);
                                });
    }
}

void MPMParticleContainer::writeParticles(const int n)                                                                                         
{                                                                                                                                             
    BL_PROFILE("MPMParticleContainer::writeParticles");
    const std::string& pltfile = amrex::Concatenate("plt", n, 5);                                                                             
    this->WritePlotFile(pltfile, "particles");                                                                                                
}