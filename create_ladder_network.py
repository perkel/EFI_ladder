# % CREATEEFIMATRIX_LADDERNETWORK.py
# % function Zout = CreateEFIMatrix_LadderNetwork(rvec,A,WV)
# %	Forward model to generate a complete EFI series using transversal
# % and longitudinal resistor values of a ladder impedance network. Called by
# % MODELFITEFI_LADDERNETWORK.
# %

import numpy as np

def create_ladder_network_simple(rvec ,A, wv):

    # DJP 27June 2025 removing weights here, testing the hypothesis that they should be applied
    # to the difference between data and model

    nNode= np.size(A,0)

    rtvec = rvec[:nNode]  # transverse
    rlvec = rvec[nNode:] #  longitudinal
    rtemp = np.concatenate((rtvec,rlvec),axis=0)
    Y = np.diag(1/rtemp)

    # This is the meat of the operation
    Zout_temp = np.matmul(A, Y)
    Zout = np.matmul(Zout_temp, np.transpose(A))
    Zout_inv = np.linalg.inv(Zout)

    # These 2 lines commented out 27 June 2025
    #Zout_inv_weighted = np.multiply(Zout_inv, wv)
    #Zout_final = Zout_inv_weighted[:]
    return(Zout_inv[:])

