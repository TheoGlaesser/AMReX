#include <AMReX.H>
#include <AMReX_Particles.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Print.H>
#include <AMReX_PlotFileUtil.H>


int main(int argc, char* argv[])
{
    amrex::Initialize(argc, argv); //initializes amrex runtime
    {
        int n_cell = 64; //number of grid-cells per dimension or direction
        int max_grid_size = 16;
        int ncomp = 2; // number of components per grid cell
        int ngrow = 0; //number of ghost cells on/ at the boundary

        // 1. Geometrie
        amrex::Box domain(amrex::IntVect(0,0,0), amrex::IntVect(n_cell-1,n_cell-1,n_cell-1)); //defines the cells/cellnumbers e.g. from (0,0) to (n_cell-1,n_cell-1) in 2D 
        float x_min=0.0;
        float x_max=1.0;
        float x_dist = x_max - x_min;
        float y_min=0.0;
        float y_max=1.0;
        float y_dist = y_max - y_min;
        float z_min=0.0;
        float z_max=1.0;
        float z_dist = z_max - z_min;
        
        amrex::RealBox real_box({x_min, y_min,z_min}, {x_max,y_max,z_max}); //physical space describes/ dicretized by the grid e.g. from (0.0,0.0) to (1.0,1.0) 
        amrex::Array<int,3> is_periodic{0, 0, 0};
        amrex::Geometry geom(domain, &real_box, amrex::CoordSys::cartesian, is_periodic.data()); //connects gridcells to physical space and defines coordinate system and  boundary conditions //&real_box //.data()

        // 2. Gitter-Boxen und Verteilung
        amrex::BoxArray ba(domain); //creates boxes and distributes the grid into boxes
        ba.maxSize(max_grid_size); //defines the max box size which should be created
        amrex::DistributionMapping dm(ba); //tells amrex how to distribute the boxes onto processors or threads for parallelisation

        // 3. Gitter-Daten (MultiFab)
        amrex::MultiFab grid_data(ba, dm, ncomp, ngrow); //creates a MultiFab Grid with ncomp variables per grid cell using the boxes and domains from before
        grid_data.setVal(0.0); //sets all initial values to 0.0

        // 4. Partikel-Typ und Container
        constexpr int NReal = 1; // real attributes like mass of a cell
        constexpr int NInt = 0; //int attributes of a cell
        amrex::ParticleContainer<NReal, NInt> particles(geom,dm,ba); //creates a container for particles with NReal real and NInt int attributes




	
        amrex::GpuArray<amrex::Real, 3> cell_sizes = geom.CellSizeArray();

        for(amrex::MFIter mfi(grid_data); mfi.isValid(); ++mfi)
        {
          const amrex::Box& box = mfi.validbox();
          const amrex::Array4<amrex::Real>& mf_array = grid_data.array(mfi);

          amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            amrex::Real x = i * cell_sizes[0] - 1.0;
            amrex::Real y = j * cell_sizes[1] - 1.0;
            amrex::Real sqrdst = x*x+y*y;

            mf_array(i, j, k, 0) = 1.0 + std::exp(-sqrdst); //distance from middle
            mf_array(i, j, k, 1) = x; //x value
          });
        }

        // Save Multifab to disk
        amrex::WriteSingleLevelPlotfile("plt001", grid_data, {"comp0", "comp1"}, geom, 0., 0);
      



        auto& particle_tile = particles.GetParticles(0)[std::pair<int,int>(0,0)];


        // 5. Partikel erzeugen
        for (amrex::MFIter mfi(grid_data); mfi.isValid(); ++mfi) //Amrex specific interator: iterates over every box in the grid
        {
            const amrex::Box& bx = mfi.validbox(); // ???
            //amrex::IntVect lower = amrex::lbound(bx);
            //amrex::IntVect upper = amrex::ubound(bx);
            amrex::Dim3 lo = amrex::lbound(bx);
            amrex::IntVect lower(AMREX_D_DECL(lo.x, lo.y, lo.z));
            amrex::Dim3 hi = amrex::ubound(bx);
            amrex::IntVect upper(AMREX_D_DECL(hi.x, hi.y, hi.z));

            
            for (int i = lower[0]; i <= upper[0]; ++i) {
                for (int j = lower[1]; j <= upper[1]; ++j) {
                    for (int k = lower[2]; k <= upper[2]; ++k) {
                        //const int num_data=1; //number of data stored per particle //redundant
                        amrex::Particle<NReal, NInt> p; //creates particle
                        amrex::ParticleBase<amrex::Particle<NReal, NInt>,NInt,NReal> pb; //###
                        
                        p.id() = amrex::ParticleContainer<NReal, NInt>::ParticleType::NextID();
                        //p.id() = amrex::ParticleBase<amrex::Particle<NReal, NInt>,NInt,NReal>::NextID(); //defines unique id for every particle 
                        p.cpu() = amrex::ParallelDescriptor::MyProc(); //defines the mpi rank of a particle 
                        
                        // Position (Mitte der Zelle)
                        p.pos(0) = ((i + 0.5)*x_dist) / static_cast<double>(n_cell); //position in x direction //mit x_dist multiplizieren
                        p.pos(1) = ((j + 0.5)*y_dist) / static_cast<double>(n_cell); //position in y direction //mit y_dist multiplizieren
                        p.pos(2) = ((k + 0.5)*z_dist) / static_cast<double>(n_cell); //position in z direction //mit z_dist multiplizieren

                        // Attribut: Masse
                        p.rdata(0) = (1.0)*i; //defines first attribute of the particlei (real data)
                        //particles.addParticles(p);
                        //particles.InsertParticle(p); //inserts particle into the particles container
                        //amrex::ParticleContainer<NReal, NInt>
                        //particles.AddParticlesAtLevel(p,0);
                        particle_tile.push_back(p);
                    }
                }
            }
            
        }
        

        // 6. Partikel verteilen (MPI-kompatibel)
        particles.Redistribute(); //distributes the particles (containers) onto the different processes/ threads


        particles.WriteAsciiFile("particles00000");

        //welche Interpolation? // ???
        // 7. P2G – Partikelmasse auf Grid projizieren   
        for (amrex::ParIter<1, 0> pti(particles, 0); pti.isValid(); ++pti)
        //for (amrex::ParIter<0, 1, 0, 0> pti(particles, 0); pti.isValid(); ++pti) //iterates over all particles in a box //nur eine box ???
        {
            const amrex::Particle<1,0>* part_array = pti.GetArrayOfStructs().data();
            int num_particles = pti.numParticles();

            amrex::FArrayBox& fab = grid_data[pti]; //accesses the grid data of this box 
            amrex::Array4<amrex::Real> fab_array = fab.array(); //referenz &???

            const amrex::Geometry& g = geom;

            for (int i = 0; i < num_particles; ++i)
            {
                const amrex::Particle<1,0>& p = part_array[i];

                amrex::Real x = p.pos(0);
                amrex::Real y = p.pos(1);
                amrex::Real z = p.pos(2);



                // Umrechnen in Zellen-Index
                int ix = static_cast<int>((x - g.ProbLo(0)) / g.CellSize(0));
                int iy = static_cast<int>((y - g.ProbLo(1)) / g.CellSize(1));
                int iz = static_cast<int>((z - g.ProbLo(2)) / g.CellSize(2));


                amrex::IntVect cell(ix, iy,iz);
                if (fab.box().contains(cell)) {
                    fab_array(ix, iy, iz, 0) += p.rdata(0); //adds the particles attribute (e.g. mass) to the attribute of the grid cell (here: mass of/ in a grid cell)
                }
            }
        }
         amrex::WriteSingleLevelPlotfile("plt002", grid_data, {"comp0", "comp1"}, geom, 0., 0);

        
/*
        // 8. Ergebnisse anzeigen
        for (amrex::MFIter mfi(grid_data); mfi.isValid(); ++mfi) //iterates over every box in the grid
        {
            const amrex::Box& box = mfi.validbox();
            amrex::Array4<const amrex::Real> arr = grid_data.array(mfi);

            for (int i = box.smallEnd(0); i <= box.bigEnd(0); ++i) {
                for (int j = box.smallEnd(1); j <= box.bigEnd(1); ++j) {
                    if (arr(i, j, 0) > 0.0) { //returns the attribute (here: mass) for every gridcell (if the attribute is greater than 0)
                        amrex::Print() << "Grid[" << i << "," << j << "] = "
                                       << arr(i, j, 0) << "\n";
                    }
                }
            }
        }
    */
    }
    amrex::Finalize(); //finalizes amrex runtime
    return 0;
}
