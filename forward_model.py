#  forward_model.py
#  script to predict EFI data from an assumed resistor ladder network

import matplotlib.pyplot as plt
import numpy as np
import create_ladder_network_simple as cln

n_elec = 16
ladder_network = np.zeros(31)
transv = 11000
longitv = 250
ladder_network[0:n_elec] = transv
ladder_network[n_elec:] = longitv

# put some varied values in
ladder_network[2] = 12000
ladder_network[7] = 9000
ladder_network[20] = 275

# Set up the A matrix
a0 = -1*np.ones(15)
a1 = np.diag(a0, -1)
a2 = np.eye(16) + a1
a3 = np.concatenate((np.eye(16), a2), 1)
# A = [np.eye(16), np.eye(16)+np.diag(-1*np.ones((1,15)),-1)]
A = a3[:,0:31]

results = cln.create_ladder_network_simple(ladder_network, A)
np.fill_diagonal(results, np.nan)

np.savez('test_fwd_output.npz', results=results, ladder_network=ladder_network)
