import numpy as np

# Assume resistances R1, R2, R3
R1 = 100  # ohms
R2 = 200  # ohms
R3 = 100  # ohms

# Define the number of non-ground nodes
num_nodes = 2  # Assuming 3 nodes, with one as ground

# Create the conductance matrix G and current vector I
G = np.zeros((num_nodes, num_nodes))
I = np.zeros(num_nodes)

# Fill in the G matrix based on the ladder network structure
# Node 1 (connected to R1 and R2)
G[0, 0] = 1/R1 + 1/R2
G[0, 1] = -1/R2

# Node 2 (connected to R2 and R3)
G[1, 0] = -1/R2
G[1, 1] = 1/R2 + 1/R3

# Example with a voltage source V_in applied at Node 1 (using equivalent current source)
V_in = 5  # Volts
I[0] = V_in / R1  # Current entering Node 1 from the source

# Solve for the node voltages V
V = np.linalg.solve(G, I)

# Print the node voltages
print("Node Voltages:", V)
