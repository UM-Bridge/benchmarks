import numpy as np
from scipy.stats import multivariate_normal
from scipy.spatial.distance import cdist
# from scipy.signal import hilbert

import tinyDA as tda
import umbridge

import likelihoods as like

# Set domain size and simulation time: this info is shared between the forward and parameter models 
Lx = 20
Lz = 1 
TEnd = 15
H = 1.5

# Each element of the list "captors" is a tuple of (x,z) coordinates. 
# Coordinates are given in the (scaled) domain: x \in [0, grid_size_x], z \in [0, grid_size_y]
sensors = [(4,0.8), (13.5, 0.6)]

# Create sorted sensor list to pass to the forward model: do not change this part 
sensors_sort = np.array(sensors, dtype=[('x',float),('y',float)])
sensors_sort = np.sort(sensors_sort, order=['x','y'])
sensors = sensors_sort.tolist()
n_sensors = len(sensors)
print("Number of pressure sensors:", n_sensors)

# connect to the UM-Bridge model.
umbridge_model = umbridge.HTTPModel('http://localhost:4242', "forward")

# wrap the UM-Bridge model in the tinyDA UM-Bridge interface.
# config={"captors":sensors}
# my_model = tda.UmBridgeModel(umbridge_model, umbridge_config=config)
config={"captors":sensors, "end_time":TEnd}
my_model = tda.UmBridgeModel(umbridge_model, umbridge_config=config)

# For now the DG file does not use the arg config 
nx = umbridge_model.get_input_sizes(config)[0] #the input is the value of f(x) at each grid point
ny = umbridge_model.get_output_sizes(config)[0] #the outout is a time series of the pressure

print(f"input:{nx}, output:{ny}")

# Generate synthetic data
exact = np.zeros(nx)
# True source in the middle of the domain 
idx_middle = int(nx/2)
source_width = 4 # in length unit 
idx_width = int(0.5 * source_width / Lx * nx )
exact[idx_middle - idx_width : idx_middle + idx_width]=1
d_true = my_model(exact)

# add some noise to the model output
sigma_noise = 0.01
d = d_true + np.random.normal(loc=0, scale=sigma_noise, size=ny)

# GRF parameters
length_scale = 1
decay_rate = 10

# Level-set parameter
eps = 1e-6

def rbf_covariance(grid, length_scale, variance=1.0):
    dists = cdist(grid, grid, 'euclidean')
    return variance * np.exp(-0.5 * (dists / length_scale) ** 2)

# Use this covariance structure moving forward to match theory
def matern32_covariance(grid, length_scale, variance=1.0):
    dists = cdist(grid, grid, 'euclidean')
    sqrt3 = np.sqrt(3.0)
    scaled_dists = sqrt3 * dists / length_scale
    return variance * (1.0 + scaled_dists) * np.exp(-scaled_dists)

def restriction(sampin):
    field_cut = sampin
    return (field_cut > eps).astype(int)

dx = Lx/nx
x = np.linspace(0, Lx, nx).reshape(-1, 1)
cov = matern32_covariance(x, length_scale)
cov += eps * np.eye(nx)
mean = np.zeros(nx)
my_prior = multivariate_normal(mean=mean, cov=cov)


# hilbert envelop scaling 
my_loglike_envelope = like.MultiSensorLoglike(likelihoods=[
    like.WassersteinLoglike(d_true[0::n_sensors], like.sigma_envelope_exp, lam=1, b=10, n_quantiles=len(d_true[0::n_sensors])),   
    like.WassersteinLoglike(d_true[1::n_sensors], like.sigma_envelope_exp, lam=1, b=5.2, n_quantiles=len(d_true[1::n_sensors])),    
], n_sensors=n_sensors)


def levelset_model(parameters):
    levelset_params = restriction(parameters)
    return my_model(levelset_params)

my_posterior = tda.Posterior(my_prior, my_loglike_envelope, levelset_model)

# Custom Crank-Nicolson with cutoff and levelset
class CrankNicolson(tda.CrankNicolson):
    def __init__(self, scaling, adaptive):
        super().__init__(scaling=scaling, adaptive=adaptive)

    def make_proposal(self, link):
        # make a pCN proposal.
        self.scaling = min(self.scaling, 1.0 - 1e-3)
        return np.sqrt(
            1 - self.scaling**2
        ) * link.parameters + self.scaling * np.random.multivariate_normal(
            self._mean, self.C
        )

# preconditioned Crank-Nicolson
pcn_scaling = 0.15
pcn_adaptive = True
my_proposal = CrankNicolson(scaling=pcn_scaling, adaptive=pcn_adaptive)


# For testing purposes, iteration number is small for the given problem; Choose a larger number for real applications.
iter = 2
my_chains = tda.sample(my_posterior, my_proposal, iterations=iter, n_chains=2, force_sequential=True)

import arviz as az

burnin = 0 
idata = tda.to_inference_data(my_chains, burnin=burnin)
az.to_netcdf(idata, f"wasserstein_myloglike_{iter}.nc") # to store







