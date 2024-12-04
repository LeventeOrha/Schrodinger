# Solving the Schrödinger equation with the Crank-Nicolson scheme, in C++.

## Codes
### include
The two header files, `schrodinger.hpp` for the different potential and starting grid setup, and `CN.hpp` for the Crank-Nikolson method. 

## src
Corresponding source files for the two header files.

### Other
The `main.cpp` runs the whole simulation, compile with `g++ main.cpp src/scrodinger.cpp src/CN.cpp -I include -o main.exe -larmadillo`. Set input data as stepsize in both time and space, starting position and momentum of wave, final time directly in code.

`plot.py` plots different probabilites and deviations from 1, at the start of the code, set the same starting coditions and filename.

## Plots
The main settings for the models are: $h=0.005$, $\Delta t = 2.5 \cdot 10^{-5}$, $T=0.008$, $x_c = 0.25$, $\sigma_x=0.05$, $p_x=200$, $y_c=0.5$, $\sigma_y=0.05$, $p_y=0$ and $v_0=10^{10}$.

The different figures for different setups:
- P1:
    - $v_0 = 0$, $\sigma_y=0.05$
    - Probability deviation from 1 in time
- P2:
    - $\sigma_y = 0.1$
    - Probability deviation from 1 in time
- P3:
    - $\sigma_y=0.2$
    - Probability distributions at 3 time steps
    - Real and imaginary part separately at the same time steps
    - Probability distribution along $x=0.8$ at $t=0.002$
- P4:
    - $\sigma_y=0.2$, single slit
    - Probability distribution along $x=0.8$ at $t=0.002$
- P5:
    - $\sigma_y=0.2$, triple slit
    - Probability distribution along $x=0.8$ at $t=0.002$

Gif-s are probability distributions, plotted and stacked at each timestep. 