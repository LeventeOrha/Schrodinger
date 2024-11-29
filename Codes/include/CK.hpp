#ifndef CRANK_N
#define CRANK_N

#include<iostream>
#include<armadillo>

// Fill one matrix, the super/sub diagonal, the diagonal and another diagonals (+M)
arma::sp_cx_mat fill_matrix(arma::cx_vec a, std::complex<double> r);

// Fill both A and B matrices, calculate a, and b - no return, modifies A and B
void fill_A_and_B(arma::cx_mat V, arma::sp_cx_mat & A, arma::sp_cx_mat & B, double dt, double h);

#endif