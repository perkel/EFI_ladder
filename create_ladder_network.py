# % CREATEEFIMATRIX_LADDERNETWORK.py
# % function Zout = CreateEFIMatrix_LadderNetwork(rvec,A,WV)
# %	Forward model to generate a complete EFI series using transversal
# % and longitudinal resistor values of a ladder impedance network. Called by
# % MODELFITEFI_LADDERNETWORK.
# %

import numpy as np

def create_ladder_network(rvec ,A, wv, order=1):

    nNode= np.size(A,0)

    match order:
        case 1:
            rtvec = rvec[:nNode]  # transverse
            rlvec = rvec[nNode:] #  longitudinal
            rtemp = np.concatenate((rtvec,rlvec),axis=0)
            Y = np.diag(1/rtemp)
        case 2:
            print('create ladder network: order == 2')
            exit(-1)
            # rtvec = rvec(1:nNode);
            # rlvec = rvec(nNode+1:nNode+15);
            # rkvec = rvec(nNode+16:end);
            # Y = diag([rtvec rlvec rkvec]);
        case _:
            print('Orders over 2 are not supported by this function.')
            exit(-1)


    # This is the meat of the operation
    Zout_temp = np.matmul(A, Y)
    Zout = np.matmul(Zout_temp, np.transpose(A))
    Zout_inv = np.linalg.inv(Zout)

    Zout_inv_weighted = np.multiply(Zout_inv, wv)
    Zout_final = Zout_inv_weighted[:]
    return(Zout_final[:])

