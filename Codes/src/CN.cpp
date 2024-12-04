#include<iostream>
#include<armadillo>
#include"../include/CN.hpp"
#include"../include/schrodinger.hpp"

arma::sp_cx_mat fill_matrix(arma::cx_vec a, std::complex<double> r)
{
    int M = std::sqrt(a.n_rows);
    arma::sp_cx_mat A = arma::sp_cx_mat(a.n_rows, a.n_rows);
    for(int i = 0; i < A.n_rows; i++)
    {
        A(i, i) = a(i); // Diagonal
        if(i+M < A.n_rows)
        {
            A(i+M, i) = r;
            A(i, i+M) = r;
        }
        // Filling super and subdiagonal, with some exceptions, when (i+1) % M == 0, these values should remain zero - every Mth point
        if((i+1 < A.n_rows) && (((i+1) % M) != 0))
        {
            A(i+1, i) = r;
            A(i, i+1) = r;
        }
    }
    printf("A.shape = (%d,%d)\n", A.n_rows, A.n_cols);
    return A;
}

void fill_A_and_B(arma::cx_mat V, arma::sp_cx_mat & A, arma::sp_cx_mat & B, double dt, double h)
{
    arma::cx_vec a = arma::cx_vec(V.n_rows*V.n_cols),
                 b = arma::cx_vec(V.n_rows*V.n_cols);
    std::complex<double> img(0.0, 1.0);
    std::complex<double> r = (img*dt)/(2*h*h);
    int k = 0;
    for(int i = 0; i < V.n_rows; i++)
    {
        for(int j = 0; j < V.n_cols; j++)
        {
            a(k) = 1.0 + 4.0 * r + (img*dt)/2.0*V(i, j);
            b(k) = 1.0 - 4.0 * r - (img*dt)/2.0*V(i, j);
            k++;
        }
    }
    A = fill_matrix(a, -r);
    B = fill_matrix(b, r);
}