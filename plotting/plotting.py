import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def gaussian(x, A, mu, sigma):
    return A * np.exp(-(x - mu)**2 / (2 * sigma**2))


for integrator in ["RK4", "SDC", "BDF2"]:

    Nf_samples = np.loadtxt(f"Nf_samples_{integrator}.txt")

    #  fit a Gaussian to the histogram of Nf_samples
    hist, bin_edges = np.histogram(Nf_samples, bins=50, range=(0,100000))
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

    # initial guess for the parameters: A, mu, sigma
    p0 = [np.max(hist), np.mean(Nf_samples), np.std(Nf_samples)]

    popt, _ = curve_fit(gaussian, bin_centers, hist, p0=p0)
    A, mu, sigma = popt

    plt.hist(Nf_samples, bins=50, range=(0,100000), edgecolor='black')
    plt.plot(bin_centers, gaussian(bin_centers, *popt), color='red', label=f'Gaussian fit: $\mu$ = {mu:.0f}, $\sigma$ = {sigma:.0f}')
    plt.xlabel(r'$N_f$')
    plt.ylabel('Counts')
    plt.title(f'Histogram of $N_f$ samples for {integrator}')
    plt.legend()
    plt.savefig(f'Nf_samples_{integrator}.png', bbox_inches='tight', dpi=300)
    plt.close()
