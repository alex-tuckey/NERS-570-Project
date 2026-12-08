import os 
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

cwd = os.getcwd()


def gaussian(x, A, mu, sigma):
    return A * np.exp(-(x - mu)**2 / (2 * sigma**2))


marker_dict = {
    'rk4' : '^',
    'sdc' : 'o',
    'bdf2' : 's'
}

color_dict = {
    'rk4' : 'r',
    'sdc' : 'b',
    'bdf2' : 'g'
}

label_dict = {
    'rk4' : 'RK4',
    'sdc' : 'SDC',
    'bdf2' : 'BDF2'
}



for integrator in ["rk4", "sdc", "bdf2"]:

    for threads in [1, 2, 4, 8, 12, 16, 24, 32]:

        Nf_samples = np.loadtxt(f"B2_threads={threads}.{integrator}")

        #  fit a Gaussian to the histogram of Nf_samples
        hist, bin_edges = np.histogram(Nf_samples, bins=50, range=(0,100000))
        bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

        # initial guess for the parameters: A, mu, sigma
        p0 = [np.max(hist), np.mean(Nf_samples), np.std(Nf_samples)]

        popt, _ = curve_fit(gaussian, bin_centers, hist, p0=p0)
        A, mu, sigma = popt

        plt.hist(Nf_samples, bins=50, range=(0,100000), edgecolor='black')
        plt.plot(bin_centers, gaussian(bin_centers, *popt), color='red', label=rf'Gaussian fit: $\mu$ = {mu:.0f}, $\sigma$ = {sigma:.0f}')
        plt.xlabel(r'$N_f$')
        plt.ylabel('Counts')
        plt.title(f'$N_f$ samples for {label_dict[integrator]} ({threads} thread(s))')
        plt.legend()
        plt.savefig(f'B2_threads={threads}_{integrator}.png', bbox_inches='tight', dpi=300)
        plt.close()




fig0, ax0 = plt.subplots()
fig1, ax1 = plt.subplots()

for integrator in ["rk4", "sdc", "bdf2"]:

    strong = np.loadtxt(f"../benchmarks/B2_strong_scaling.{integrator}", skiprows=1)

    threads = strong[:,0]
    time = strong[:,1]

    T1 = time[0]

    speedup = T1 / time

    efficiency = T1 / (threads * time)

    ax0.plot(threads, 
             speedup, 
             marker = marker_dict[integrator], 
             markerfacecolor='none',
             color = color_dict[integrator],
             label = label_dict[integrator])

    ax1.plot(threads,
             efficiency * 100,
             marker = marker_dict[integrator], 
             markerfacecolor='none',
             color = color_dict[integrator],
             label = label_dict[integrator])


ax0.grid()
ax0.set_xlabel('# OpenMP Threads')
ax0.set_ylabel('Speedup')
ax0.legend()
fig0.savefig('B2_speedup.png', bbox_inches='tight', dpi=300)
plt.close(fig0)

ax1.grid()
ax1.set_xlabel('# OpenMP Threads')
ax1.set_ylabel(r'$E_{\rm strong}$ (%)')
ax1.legend()
fig1.savefig('B2_strong_scaling.png', bbox_inches='tight', dpi=300)
plt.close(fig1)



fig2, ax2 = plt.subplots()

for integrator in ["rk4", "sdc", "bdf2"]:

    weak = np.loadtxt(f"../benchmarks/B2_weak_scaling.{integrator}", skiprows=1)

    threads = weak[:,0]
    samples = weak[:,1]
    time = weak[:,2]

    T1 = time[0]

    efficiency = T1 / time

    ax2.plot(threads, 
             efficiency * 100, 
             marker = marker_dict[integrator], 
             markerfacecolor='none',
             color = color_dict[integrator],
             label = label_dict[integrator])


ax2.grid()
ax2.set_xlabel('# OpenMP Threads')
ax2.set_ylabel(r'$E_{\rm weak}$ (%)')
ax2.legend()
fig2.savefig('B2_weak_scaling.png', bbox_inches='tight', dpi=300)
plt.close(fig2)


