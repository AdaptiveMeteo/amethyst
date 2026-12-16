from numpy           import diag, identity, array, allclose, dot, abs,sum, in1d
import numpy as np
from netCDF4         import Dataset
from numpy.linalg    import cholesky, LinAlgError
from amethyst_config import processor_vars


# Channel lists hold 1-based channel numbers (as SounderFOV reads them); the error matrices are indexed from 0.
def create_obs_err(data_filename, indx_file = None):
    if indx_file is None:
        return ObservationError(data_filename)
    else:
        from numpy import loadtxt
        return ObservationError(data_filename, indx = loadtxt(indx_file,dtype=int) - 1)

def create_obs_err_tr(data_filename, indx_file, indx_tr_file, obs_err_type='cris'):
    from numpy import loadtxt
    return ObservationErrorTR(data_filename, loadtxt(indx_file,dtype=int) - 1, loadtxt(indx_tr_file,dtype=int) - 1)


def _extra_error(indx, n):
    """S_extra = G G' on the channels indx (0-based, full instrument numbering) from the npz file named by
    processor_vars["trace_gas_error_file"] (chan: channels of G's rows, G: (nchan, k) radiance sensitivities
    already scaled by the prior sd, e.g. sigma_CH4 * dR/dln s_CH4). None if not configured."""
    try:
        import amethyst_config
        f = amethyst_config.processor_vars.get("trace_gas_error_file")
    except Exception:
        f = None
    if not f:
        return None
    z = np.load(f)
    pos = {int(c): k for k, c in enumerate(z["chan"])}
    ch = np.arange(n) if indx is None else np.asarray(indx)
    if not all(int(c) in pos for c in ch):
        raise ValueError(f"{f}: G does not cover all the selected channels")
    G = z["G"][[pos[int(c)] for c in ch]]
    return G @ G.T


def _sub_error(df, indx):
    """obs_err restricted to the channels indx, with its inverse and eigen-decomposition computed from that
    sub-matrix (a sub-block of the stored full inverse is the inverse of the sub-matrix only for diagonal errors);
    plus the trace-gas (CH4, N2O) error covariance if configured (2026-12-16)"""
    S = array(df.variables['obs_err'][:])
    if indx is not None:
        S = S[indx[:, None], indx]
    X = _extra_error(indx, S.shape[0])
    if X is not None:
        S = S + X
    if np.count_nonzero(S - np.diag(np.diag(S))) == 0:
        d = np.diag(S).astype(np.float64)
        return S, np.diag(1.0 / d), np.identity(d.size), d
    S = (S + S.T) / 2
    D, U = np.linalg.eigh(S)
    inv = (U / D) @ U.T
    return S, inv, U, D

class SVD:
    def __init__(self, U, D, V):
        self.U = U
        self.D = D
        self.V = V

    def U_dot(self, M):
        return dot(self.U, M)

    def dot_U(self, M):
        return dot(M, self.U)

    def V_dot(self, M):
        return dot(self.V, M)

    def dot_V(self, M):
        return dot(M, self.V)

    def D_dot(self, M):
        return dot(self.D, M)

    def dot_D(self, M):
        return dot(M, self.D)

class ObservationError(object):
    """
    This class is a wrapper around a netCDF data file
    """
    def __init__(self, data_filename, indx = None):
        """
        Initialize the ObservationError object
        """
        with Dataset(data_filename, mode='r') as df:
            self.__obs_err, self.__inv_obs_err, U, D = _sub_error(df, indx)
            V = U.T
            self.__svd = SVD(U,D,V)
        
        # Check for some kind of properties of the obs_err matrix
        self.symmetric = False
        if allclose(self.__obs_err.T, self.__obs_err):
            self.symmetric = True

        self.sparse = False
        not_zeros = sum(abs(self.__obs_err)>1e-15)
        if not_zeros < self.__obs_err.shape[0] * self.__obs_err.shape[1]/100:
            self.sparse = True
        
        self.positive_definite = True
        try:
            cholesky(self.__obs_err)
        except LinAlgError:
            self.positive_definite = False
        
        # Now prepare the decomposition of the matrix accordlingly to the properties
        # if self.positive_definite and self.sparse and self.symmetric:
        #     self.__sparse_cholesky = sparse_cholesky(csc_matrix(self.__obs_err))
        

    @ property
    def obs_err(self):
        """
        Get one of the observation error matrix
        """
        return self.__obs_err

    @property
    def inv_obs_err(self):
        return self.__inv_obs_err
    
    def inv_obs_err_dot(self, M):
        # if self.positive_definite and self.sparse and self.symmetric:
        if False:
            return self.__sparse_cholesky.solve_A(M)
        else:
            return dot(self.inv_obs_err, M)
    
    def dot_inv_obs_err(self, M):
        # if self.positive_definite and self.sparse and self.symmetric:
        if False:
            return self.__sparse_cholesky.solve_A(M.T).T
        else:
            return dot(M, self.inv_obs_err)

    @property
    def svd(self):
        return self.__svd
    
    def get_svd(self):
        return (self.__svd.U, self.__svd.D, self.__svd.V)

class ObservationErrorTR(object):
    """
    This class is a wrapper around a netCDF data file
    """
    def __init__(self, data_filename, obserr_indx, obserr_indx_tr):
        """
        Initialize the ObservationError object
        """
        if in1d(obserr_indx_tr, obserr_indx).size != obserr_indx_tr.size:
            raise IndexError('TR indices are not a sub selection of the instrument channel list !')

        
        with Dataset(data_filename, mode='r') as df:
            self.__obs_err, self.__inv_obs_err, U, D = _sub_error(df, array(obserr_indx_tr))
            self.__oe_sub_indices = array([  i for i,x in enumerate(obserr_indx)  if x in obserr_indx_tr ])

            V = U.T
            self.__svd = SVD(U,D,V)

        # Check for some kind of properties of the obs_err matrix
        self.symmetric = False
        if allclose(self.__obs_err.T, self.__obs_err):
            self.symmetric = True

        self.sparse = False
        not_zeros = sum(abs(self.__obs_err)>1e-15)
        if not_zeros < self.__obs_err.shape[0] * self.__obs_err.shape[1]/100:
            self.sparse = True

        self.positive_definite = True
        try:
            cholesky(self.__obs_err)
        except LinAlgError:
            self.positive_definite = False

        # Now prepare the decomposition of the matrix accordlingly to the properties
        # if self.positive_definite and self.sparse and self.symmetric:
        #     self.__sparse_cholesky = sparse_cholesky(csc_matrix(self.__obs_err))



    @ property
    def obs_err(self):
        """
        Get one of the observation error matrix
        """
        return self.__obs_err

    @property
    def inv_obs_err(self):
        return self.__inv_obs_err

    @property
    def oe_sub_indices(self):
        """
        Get the subselction indices relative to the obs_err channels 
        """
        return self.__oe_sub_indices-1

    def inv_obs_err_dot(self, M):
        # if self.positive_definite and self.sparse and self.symmetric:
        if False:
            return self.__sparse_cholesky.solve_A(M)
        else:
            return dot(self.inv_obs_err, M)

    def dot_inv_obs_err(self, M):
        # if self.positive_definite and self.sparse and self.symmetric:
        if False:
            return self.__sparse_cholesky.solve_A(M.T).T
        else:
            return dot(M, self.inv_obs_err)

    @property
    def svd(self):
        return self.__svd

    def get_svd(self):
        return (self.__svd.U, self.__svd.D, self.__svd.V)
