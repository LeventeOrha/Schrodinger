# Solving the Schrödinger equation with the Crank-Nicolson scheme, in C++.

## Codes
### include
The two header files, `schrodinger.hpp` for the different potential and starting grid setup, and `CN.hpp` for the Crank-Nikolson method. 

## src
Corresponding source files for the two header files.

### Other
The `main.cpp` runs the whole simulation, compile with `g++ main.cpp src/scrodinger.cpp src/CK.cpp -I include -o main.exe -larmadillo`. Set input data as stepsize in both time and space, starting position and momentum of wave, final time directly in code.

`plot.py` plots different probabilites and deviations from 1, at the start of the code, set the same starting coditions and filename.

## Plots
Each file is named with "Potential_value_slit-number(d-double, s-single, t-triple)_type.pdf/gif". Gif-s are probability distributions, plotted and stacked at each timestep. 