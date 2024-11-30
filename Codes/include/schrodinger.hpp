#ifndef SCHRODINGER
#define SCHRODINGER

#include<iostream>
#include<armadillo>

// Create a vector of the matrix U (size and method undependent)
arma::cx_vec vectorize_U(arma::cx_mat U);

// Returning a simple complex number as the probability at a specific point
std::complex<double> points_in_U(double x, double y, std::vector<double> parameters);

// Creating the starting grid for a double slit
arma::cx_mat starting_grid_double(int M, double h, std::vector<double> parameters);

// Save a vector in a line of a file
void save_vector(FILE* output, arma::cx_vec u);

// Creating the potential matrix, for a double slit
arma::cx_mat potential_double(double v0, double h, int M);

// Creating the potential matrix, for a single slit
arma::cx_mat potential_single(double v0, double h, int M);

// Creating the starting grid for a single slit
arma::cx_mat starting_grid_single(int M, double h, std::vector<double> parameters);

// Creating the potential matrix, for a triple slit
arma::cx_mat potential_triple(double v0, double h, int M);

// Creating the starting grid for a triple slit
arma::cx_mat starting_grid_triple(int M, double h, std::vector<double> parameters);

#endif