
#include "AMReX_MultiFab.H"

using namespace amrex;

void init_solution (MultiFab& solution, Geometry const& geom, int test_case)
{
    GpuArray<Real,AMREX_SPACEDIM> dx = geom.CellSizeArray();

    int ncomp = solution.nComp();
    int order = (ncomp-2)/2 - 1; // The "2" is because of u,v
    int offset = order+1; // jump from u_ to v_ 

    // Loop over boxes
    for (MFIter mfi(solution); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();

        const Array4<Real>& sol_array = solution.array(mfi);

        // Set phi = 1 + e^(-(r-0.5)^2)
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k)
        {

            // well-balancing
            if (test_case == 1){
                Real x = (i+0.5) * dx[0];
                Real y = (j+0.5) * dx[1];
                Real b = (x < 0.5) ? 1. : 2. ;
                sol_array(i,j,k,0) = 3. - b;
                sol_array(i,j,k, 1+2*offset) = b;
            }
            // wet-dry (no topography)
            else if (test_case == 2){
                Real x = (i+0.5) * dx[0];
                Real y = (j+0.5) * dx[1];
                Real h0 = (x < 0.5) ? 1. : 0. ;
                sol_array(i,j,k,0) = h0;
                sol_array(i,j,k, 1+2*offset) = 0.;
            }
            // wet_dry (topography) -- radial basin (still)
            else if (test_case == 3){
                Real x = (i+0.5) * dx[0] * 2. - 1.;
                Real y = (j+0.5) * dx[1] * 2. - 1.;
                Real b = x*x+y*y;
                sol_array(i,j,k, 1+2*offset) = b;
                sol_array(i,j,k,0) = (0.5 -b < 0.) ? 0. : 0.5-b;
            }
            // wet_dry (topography) -- radial basin (dam-break)
            else if (test_case == 4){
                Real x = (i+0.5) * dx[0] * 2. - 1.;
                Real y = (j+0.5) * dx[1] * 2. - 1.;
                Real b = x*x+y*y;
                sol_array(i,j,k, 1+2*offset) = b;
                sol_array(i,j,k,0) = (0.5-b < 0.) ? 0. : 0.5-b;
                sol_array(i,j,k,0) += (x > -0.2 && x < 0.2 && y > -0.2 && y < 0.2) ? 0.4 : 0.;
            }
            // rundown simulation
            else if (test_case == 5){
                Real x = (i+0.5) * dx[0];
                Real y = (j+0.5) * dx[1];
                Real b = (x < 50.) ? - 10. * (x-50.)/50. : ( (x < 75.) ? 2.*((x-50.)/25) : 2.*((x-50.)/25.)*((x-50.)/25.) );
                sol_array(i,j,k, 1+2*offset) = b;
                Real r_x = 85.;
                Real r_y = 50.;
                Real R = 6.;
                Real h0 = ((x-r_x)*(x-r_x) + (y-r_y)*(y-r_y) < R*R) ? 1.0 : 0.;
                sol_array(i,j,k,0) = h0;
            }
            // radial dam break
            else {
                Real x = (i+0.5) * dx[0];
                Real y = (j+0.5) * dx[1];
                Real rsquared = ((x-0.5)*(x-0.5)+(y-0.5)*(y-0.5))/0.01;
                sol_array(i,j,k,0) = 1. + std::exp(-rsquared);
                sol_array(i,j,k, 1+2*offset) = 0.;
            }

            
             
            for (int n = 0; n <= order; n++) {

                if (n == 0) {
                    // Set the mean of x-velocity (u) to 2. (arbitrary)
                    sol_array(i,j,k,1+n) = 0.0;

                    // Set the mean of y-velocity (v) to 1. (arbitrary)
                    sol_array(i,j,k,1+offset+n) = 0.0;

                }
                else if (n == 1)
                {
                    // Set the slope for u to 0.1 (arbitrary)
                    sol_array(i,j,k,1+n) = 0.0;

                    // Set the slope for v to 0.1 (arbitrary)
                    sol_array(i,j,k,1+offset+n) = 0.0;
                }
                else
                {
                    // Set the higher moments for u to 0.0 (arbitrary)
                    sol_array(i,j,k,1+n) = 0.0;

                    // Set the higher moments for v to 0.0 (arbitrary)
                    sol_array(i,j,k,1+offset+n) = 0.0;
                }

            } // n
        });
    } // mfi
}
