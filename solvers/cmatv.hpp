// y = A x
extern "C" void cmatv(double **x_, double **y_, double **a_, int **irn_, int **jcn_, int *n_, int *nl_, MPI_Fint *commg_);