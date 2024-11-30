import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# Modifiable input data
file_base = "V_1e10_s_broad" # Base of filename (both input and output!)
dt = 2.5e-5            # Timestep
T = 0.002              # Final time
h = 0.005              # Stepsize

def read_in_complex(file: str): # Read in the whole file, each line itself is a matrix, (real,img) format
    matrix = []
    i = 0
    with open(file) as inp:
        for line in inp:
            if i < 0:
                i += 1
                print(line[:57])
            line = line[:-1] # Cutting down ending '\n'
            parts = line.split(';')
            line_data = []
            for part in parts:
                part = part[1:-1] # Cutting down the first '(' and last ')'
                number = part.split(',')
                z = complex(float(number[0]), float(number[1]))
                line_data.append(z)
            matrix.append(line_data)
    data = np.array(matrix)
    num_states = data.shape[0]
    matrix_size = int(np.sqrt(data.shape[1]))
    #print(f"({num_states}, {matrix_size}x{matrix_size})")
    states = [(data[i, :].reshape((matrix_size, matrix_size))).T for i in range(num_states)]

    return np.array(states)

def one_state(state, file_base):        # Plot one state
    fig, ax = plt.subplots()
    ax.imshow(np.abs(state), cmap='inferno')
    fig.tight_layout()
    fig.savefig(file_base + "_last.pdf")
    print("Last point plotted!")

def deviation(states, T, dt, file_base):    # Deviation from one in time
    t_range = np.arange(0, T+dt, dt)        # Time range
    deviation = []
    for state in states:
        total_probability = h**2 * np.sum(np.abs(state)**2)
        deviation.append(np.abs(total_probability - 1.0))

    fig, ax = plt.subplots()
    ax.plot(t_range, deviation)
    ax.set_yscale("log")
    ax.set_xlabel("Time")
    ax.set_ylabel(r"Deviation from $1$")
    fig.tight_layout()
    fig.savefig(file_base + "_deviation.pdf")

def specific_times_p_real_imag(states, time_points: list, T, dt, file_base):  # Plot specific timepoints, the probability distribution and the real and imaginary part separately
    t_range = np.arange(0, T+dt, dt)
    if np.all(np.isin(time_points, t_range)):
        fig_p, ax_p = plt.subplots(len(time_points), 1, figsize=(4, 15))
        fig_simple, ax_simple = plt.subplots(len(time_points), 2, figsize=(10, 15))
        for i in range(len(time_points)):
            state = states[np.where(t_range == time_points[i])[0][0]]
            prob = np.abs(state)**2
            ax_p[i].imshow(prob, cmap="inferno")
            ax_simple[i, 0].imshow(state.real, cmap="viridis")
            ax_simple[i, 1].imshow(state.imag, cmap="viridis")
        ax_simple[0,0].set_title("Re(u)")
        ax_simple[0,1].set_title("Img(u)")
        fig_p.tight_layout()
        fig_simple.tight_layout()
        fig_p.savefig(file_base + "_prob_at_times.pdf")
        fig_simple.savefig(file_base + "_Re_Im.pdf")

def animate_all_states(states, file_base):  # Animate all states
    fig, ax = plt.subplots()
    im_norm = ax.imshow(np.abs(states[0]), cmap="inferno")

    def update(frame):
        state = states[frame]
        im_norm.set_array(np.abs(state))
        return im_norm,

    anim = FuncAnimation(fig, update, frames=states.shape[0], blit=True)

    plt.tight_layout()
    anim.save(file_base + ".gif", writer='pillow', fps=states.shape[0]/4) # Adaptive framerate

def plot_along_line(states, x, file_base, T, dt, time):
    t_range = np.arange(0, T+dt, dt)
    j = int(x//h)
    state = states[np.where(t_range == time)[0][0]]
    prob = h**2 * np.abs(state[:,j])**2
    y = np.linspace(0,1,len(prob))
    fig, ax = plt.subplots()
    ax.plot(y, prob, color="green")
    fig.tight_layout()
    fig.savefig(file_base + "_one_line_time.pdf")

# Reading in the file
states = read_in_complex(file_base + '.txt')
print("States generated")

plot_along_line(states, 0.8, file_base, T, dt, 0.002)

animate_all_states(states, file_base)