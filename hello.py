from mpi4py import MPI

comm = MPI.COMM_WORLD
print(f"Hello from process {comm.Get_rank()} of {comm.Get_size()}")