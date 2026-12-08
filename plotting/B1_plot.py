import os 
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

cwd = os.getcwd()


def gaussian(x, A, mu, sigma):
    return A * np.exp(-(x - mu)**2 / (2 * sigma**2))


label_dict = {
    'rk4' : 'RK4',
    'sdc' : 'SDC',
    'bdf2' : 'BDF2'
}


for integrator in ["rk4", "sdc", "bdf2"]:

    Nf_samples = np.loadtxt(f"B1.{integrator}")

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
    plt.title(f'$N_f$ samples for {label_dict[integrator]} (serial)')
    plt.legend()
    plt.savefig(f'B1_{integrator}.png', bbox_inches='tight', dpi=300)
    plt.close()