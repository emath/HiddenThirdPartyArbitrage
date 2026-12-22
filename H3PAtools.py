import numpy as np
import pandas as pd

def GetParameters( ParamDict ):
    CurrentKeys = ParamDict.keys()
    SimParams = dict()
    SimKeys = ['mu_v', 'mu_u', 'sigma_u', 'p_b', 'p_c', 'p_n', 'tau', 'sigma_a', 'd_a', 'c_h', 'n_hidden', 'r', 'k', 'f_h', 'a_n', 'periods']
    OptionalKeys = ['p_n','p_c','n_hidden']
    for ky in SimKeys:
        if( ky in CurrentKeys and ( ky in OptionalKeys or np.any(ParamDict[ky] != 0 )) ):
            SimParams[ky] = ParamDict[ky]
        elif( ky == 'd_a' ):
            SimParams[ky] = ParamDict['a_tau']/ParamDict['tau']
        elif( ky == 'tau'):
            try:
                if( 'gamma_m' in CurrentKeys): 
                    gamma_m = ParamDict['gamma_m']
                else:
                    gamma_m = (1+ParamDict['gamma'])**ParamDict['m']
            except:
                try:
                    gamma_m = ParamDict['a_tau']/ParamDict['a_0']
                except:
                    raise Exception(f"Key {ky} not present and cannot be estimated from dictionary provided")
            try: 
                SimParams[ky] = ParamDict['tau_0']*gamma_m
            except:
                raise Exception(f"Key 'tau_0' not present dictionary provided, but required to estimate 'tau'")
        else:
            raise Exception(f"Key {ky} not present and cannot be estimated from dictionary provided")
    return SimParams

def SimParamsToNDarray( ParamDict):
    periods = ParamDict['periods']
    PDict = ParamDict.copy()
    for ky in ParamDict.keys():
        if( ky == 'periods'): continue
        if( np.isscalar(ParamDict[ky])):
            PDict[ky] = np.full(periods, ParamDict[ky])
    return PDict

def simulate_v(v_0, d_a, tau, sigma_a, size=None, rng=None):
    """
    Simulates the realized service cost v(tau) = v_0 + d_a * tau + sigma_a * W(tau).
    
    Parameters
    ----------
    d_a : float or np.ndarray
        Deterministic administrative and carrying cost rate ($ per unit time).
    v_0 : float or np.ndarray
        Baseline clinical cost of the medical service.
    sigma_a : float or np.ndarray
        Volatility of the authorization lag cost ($ per square root of time).
    tau : float or np.ndarray
        Authorization time lag ( >= 0 ).
    size : int or tuple of ints, optional
        Number of independent realizations to draw. Defaults to None (returns a scalar).
    rng : np.random.Generator, optional
        NumPy random generator instance for reproducibility.
        
    Returns
    -------
    float or np.ndarray
        Simulated service cost(s) v(tau).
    """
    if rng is None:
        rng = np.random.default_rng()
    if( size is not None):
        size = max( len(v_0), len(d_a), len(tau), len(sigma_a) )
    
    w_tau = np.sqrt(tau) * rng.standard_normal(size=size)
    return v_0 + d_a * tau + sigma_a * w_tau