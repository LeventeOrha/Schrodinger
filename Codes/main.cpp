// Compile with: g++ main.cpp src/schrodinger.cpp src/CK.cpp -I include -o main.exe -larmadillo

#include<iostream>
#include<armadillo>
#include"./include/schrodinger.hpp"
#include"./include/CK.hpp"

int main()
{
    double  h = 0.005,
            dt = 2.5e-5,
            T = 0.002,
            v0 = 1e10;
    int M = 1.0/h + 1;
    std::vector<double> starting_parameters = {0.25, 0.05, 200.0, 0.5, 0.2, 0.0}; // x_c, sigma_x, p_x, y_c, sigma_y, p_y

    arma::cx_mat U = starting_grid_double(M, h, starting_parameters),
                 V = potential_double(v0, h, M-2);
    
    arma::sp_cx_mat A, B;
    fill_A_and_B(V, A, B, dt, h);

    arma::cx_vec u = vectorize_U(U),
                 b = arma::cx_vec(u.n_rows).fill(0.0);
    
    FILE * output = fopen("V_1e10_d_broad.txt", "wt");

    save_vector(output, u); // Saving starting point, t=0

    for(double t = dt; t < T+dt; t += dt) // Here, t = 0 + dt
    {
        b = B * u;
        arma::spsolve(u, A, b);
        save_vector(output, u);
        printf("%lg\n", t);
    }

    fclose(output);

    return 0;
}