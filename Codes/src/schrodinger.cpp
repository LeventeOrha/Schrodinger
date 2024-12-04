#include<iostream>
#include<armadillo>
#include"../include/schrodinger.hpp"

std::complex<double> points_in_U(double x, double y, std::vector<double> parameters)
{
    double  xc = parameters[0],
            sx = parameters[1],
            px = parameters[2],
            yc = parameters[3],
            sy = parameters[4],
            py = parameters[5];
    std::complex<double> img(0.0, 1.0);
    std::complex<double> result = exp(-((pow(x-xc, 2))/(2*sx*sx))-((pow(y-yc, 2))/(2*sy*sy))+(img*px*x)+(img*py*y));

    return result;
}

arma::cx_mat starting_grid_double(int M, double h, std::vector<double> parameters)
{
    arma::cx_mat U = arma::cx_mat(M, M);
    for(int i = 0; i < U.n_rows; i++)
    {
        for(int j = 0; j < U.n_cols; j++)
        {
            double  x = i*h,
                    y = j*h;
            U(i,j) = points_in_U(x, y, parameters);
            if(i==0 || j == 0 || i == M-1 || j == M-1) // Boundary conditions
            {
                U(i,j) = 0.0;
            }
            if((x > 0.48) && (x < 0.52)) // I want it to be zero in the potential walls
            {
                if((y < 0.425) || (y > 0.475 && y < 0.525) || (y > 0.575))
                {
                    U(i, j) = 0.0;
                }
            }
        }
    }
    // Normalize it
    double norm = arma::accu(arma::square(arma::abs(U))) * h * h;
    U /= std::sqrt(norm);

    // Just for check
    printf("U.shape = (%d,%d)\n", U.n_rows, U.n_cols);
    return U;
}

arma::cx_vec vectorize_U(arma::cx_mat U)
{
    arma::cx_vec u = arma::cx_vec((U.n_rows-2) * (U.n_cols-2));
    int k = 0;
    for(int i = 1; i < U.n_rows-1; i++)
    {
        for(int j = 1; j < U.n_cols-1; j++)
        {
            u(k) = U(i, j);
            k++;
        }
    }
    printf("u.shape = (%d,%d)\n", u.n_rows, u.n_cols);
    // Print both for small size
    if(U.n_rows < 5)
    {
        U.print("U matrix:\n");
        u.print("u vector:\n");
    }
    return u;
}

void save_vector(FILE* output, arma::cx_vec u)
{
    for(int i = 0; i < u.n_rows; i++)
    {
        fprintf(output, "(%8le,%8le)", u[i].real(), u[i].imag());
        if(i != u.n_rows-1)
        {
            fprintf(output, ";");
        }
    }
    fprintf(output, "\n");
}

arma::cx_mat potential_double(double v0, double h, int M)
{
    arma::cx_mat V = arma::cx_mat(M, M).fill(0.0);
    for(int i = 0; i < M; i++)
    {
        for(int j = 0; j < M; j++)
        {
            double x = (i+1)*h,
                    y = (j+1)*h;
            if((x > 0.48) && (x < 0.52)) // Pre-speficied numbers!! (magic numbers)
            {
                if((y < 0.425) || (y > 0.475 && y < 0.525) || (y > 0.575))
                {
                    V(i, j) = v0;
                }
            }
        }
    }
    return V;
}

arma::cx_mat potential_single(double v0, double h, int M)
{
    arma::cx_mat V = arma::cx_mat(M, M).fill(0.0);
    for(int i = 0; i < M; i++)
    {
        for(int j = 0; j < M; j++)
        {
            double x = (i+1)*h,
                    y = (j+1)*h;
            if((x > 0.48) && (x < 0.52)) // Pre-speficied numbers!! (magic numbers)
            {
                if((y > 0.525) || (y < 0.475))
                {
                    V(i, j) = v0;
                }
            }
        }
    }
    return V;
}

arma::cx_mat starting_grid_single(int M, double h, std::vector<double> parameters)
{
    arma::cx_mat U = arma::cx_mat(M, M);
    for(int i = 0; i < U.n_rows; i++)
    {
        for(int j = 0; j < U.n_cols; j++)
        {
            double  x = i*h,
                    y = j*h;
            U(i,j) = points_in_U(x, y, parameters);
            if(i==0 || j == 0 || i == M-1 || j == M-1) // Boundary conditions
            {
                U(i,j) = 0.0;
            }
            if((x > 0.48) && (x < 0.52)) // Pre-speficied numbers!! (magic numbers)
            {
                if((y > 0.525) || (y < 0.475))
                {
                    U(i, j) = 0.0;
                }
            }
        }
    }
    // Normalize it
    double norm = arma::accu(arma::square(arma::abs(U))) * h * h;
    U /= std::sqrt(norm);

    // Just for check
    printf("U.shape = (%d,%d)\n", U.n_rows, U.n_cols);
    return U;
}

arma::cx_mat potential_triple(double v0, double h, int M)
{
    arma::cx_mat V = arma::cx_mat(M, M).fill(0.0);
    for(int i = 0; i < M; i++)
    {
        for(int j = 0; j < M; j++)
        {
            double x = (i+1)*h,
                    y = (j+1)*h;
            if((x > 0.48) && (x < 0.52)) // Pre-speficied numbers!! (magic numbers)
            {
                if((y < 0.375) || ((y > 0.425) && (y < 0.475)) || ((y > 0.525) && (y < 0.575)) || (y > 0.625))
                {
                    V(i, j) = v0;
                }
            }
        }
    }
    return V;
}

arma::cx_mat starting_grid_triple(int M, double h, std::vector<double> parameters)
{
    arma::cx_mat U = arma::cx_mat(M, M);
    for(int i = 0; i < U.n_rows; i++)
    {
        for(int j = 0; j < U.n_cols; j++)
        {
            double  x = i*h,
                    y = j*h;
            U(i,j) = points_in_U(x, y, parameters);
            if(i==0 || j == 0 || i == M-1 || j == M-1) // Boundary conditions
            {
                U(i,j) = 0.0;
            }
            if((x > 0.48) && (x < 0.52)) // Pre-speficied numbers!! (magic numbers)
            {
                if((y < 0.375) || ((y > 0.425) && (y < 0.475)) || ((y > 0.525) && (y < 0.575)) || (y > 0.625))
                {
                    U(i, j) = 0.0;
                }
            }
        }
    }
    // Normalize it
    double norm = arma::accu(arma::square(arma::abs(U))) * h * h;
    U /= std::sqrt(norm);

    // Just for check
    printf("U.shape = (%d,%d)\n", U.n_rows, U.n_cols);
    return U;
}