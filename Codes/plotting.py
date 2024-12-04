import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import os

plt.rcParams.update({'font.size': 15})

# Modifiable input data
file_base = "P345" # Base of filename (both input and output!) - for the triple lines, use 'P345'
dt = 2.5e-5            # Timestep
T = 0.008              # Final time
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
    ax.set_xticks([0, 100, 199], ['0', '0.5', '1'])
    ax.set_yticks([0, 100, 199], ['0', '0.5', '1'])
    fig.tight_layout()
    fig.savefig(file_base + "_last.pdf")
    print("Last point plotted!")

def deviation(states, T, dt, file_base):    # Deviation from one in time
    t_range = np.arange(0, T+2*dt, dt)        # Time range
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
        fig_p, ax_p = plt.subplots(len(time_points), 1, figsize=(4, 12))
        fig_simple, ax_simple = plt.subplots(len(time_points), 2, figsize=(10, 15))
        for i in range(len(time_points)):
            state = states[np.where(t_range == time_points[i])[0][0]]
            prob = np.abs(state)**2
            ax_p[i].imshow(prob, cmap="inferno")
            ax_p[i].set_title(f"t={time_points[i]}")
            ax_p[i].set_xticks([0, 100, 199], ['0', '0.5', '1'])
            ax_p[i].set_yticks([0, 100, 199], ['0', '0.5', '1'])
            ax_simple[i, 0].imshow(state.real, cmap="hot", vmin=0)
            ax_simple[i, 0].set_title(f"t={time_points[i]}")
            ax_simple[i, 0].set_xticks([0, 100, 199], ['0', '0.5', '1'])
            ax_simple[i, 0].set_yticks([0, 100, 199], ['0', '0.5', '1'])
            ax_simple[i, 1].imshow(state.imag, cmap="hot", vmin=0)
            ax_simple[i, 1].set_title(f"t={time_points[i]}")
            ax_simple[i, 1].set_xticks([0, 100, 199], ['0', '0.5', '1'])
            ax_simple[i, 1].set_yticks([0, 100, 199], ['0', '0.5', '1'])
        #ax_simple[0,0].set_title("Re(u)")
        #ax_simple[0,1].set_title("Img(u)")
        fig_p.tight_layout()
        fig_simple.tight_layout()
        fig_p.savefig(file_base + "_prob_at_times.pdf")
        fig_simple.savefig(file_base + "_Re_Im.pdf")

def animate_all_states(states, file_base):  # Animate all states
    fig, ax = plt.subplots()
    im_norm = ax.imshow(np.abs(states[0]), cmap="inferno")    
    ax.set_xticks([0, 100, 199], ['0', '0.5', '1'])
    ax.set_yticks([0, 100, 199], ['0', '0.5', '1'])

    def update(frame):
        state = states[frame]
        im_norm.set_array(np.abs(state))
        return im_norm,

    anim = FuncAnimation(fig, update, frames=states.shape[0], blit=True)

    plt.tight_layout()
    anim.save(file_base + ".gif", writer='pillow', fps=states.shape[0]/4) # Adaptive framerate

def plot_along_line(states, x, file_base, T, dt, time): # Plotting the probability at a given timestep, at a given x coordinate
    t_range = np.arange(0, T+dt, dt)
    j = int(x//h)
    state = states[np.where(t_range == time)[0][0]]
    prob = h**2 * np.abs(state[:,j])**2
    y = np.linspace(0,1,len(prob))
    fig, ax = plt.subplots()
    ax.plot(y, prob, color="green")
    fig.tight_layout()
    fig.savefig(file_base + "_one_line_time.pdf")


def plot_along_lines_3(filenames: list, x: float, time: float, labels: list, T: float, dt: float): # Plotting the probability at a given timestep, at a given x coordinate for three models, on the same plot
    t_range = np.arange(0, T+dt, dt)
    j = int(x//h)
    fig, ax = plt.subplots()
    colors = ["blue", "red", "green"]
    types = ["-", "-", "-"]
    for i in range(len(filenames)):
        states = read_in_complex(filenames[i] + '.txt')
        state = states[np.where(t_range == time)[0][0]]
        prob = h**2 * np.abs(state[:,j])**2
        y = np.linspace(0,1,len(prob))
        ax.plot(y, prob, label=labels[i], color=colors[i], ls=types[i])
    ax.legend()
    fig.tight_layout()
    fig.savefig("Along_one_line_3.pdf")



# Reading in the file
if os.path.isfile(file_base + ".txt"):
    states = read_in_complex(file_base + '.txt')
    print("States generated")

if file_base=="P1" or file_base=="P2":
    deviation(states, T, dt, file_base)

if file_base=="P3":
    specific_times_p_real_imag(states, [0.0, 0.001, 0.002], T, dt, file_base)

if file_base == "P345":
    plot_along_lines_3(["P4", "P3", "P5"], 0.8, 0.002, ['Single slit', 'Double slit', 'Triple slit'], T, dt)

if os.path.isfile(file_base + ".txt"):
    animate_all_states(states, file_base)