import numpy as np
import pandas as pd
from H3PAtools import *
import matplotlib

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

import argparse

def H3PAio_simulate(SimParamsDict, v = None, f = 0, tol = 1e-3, initial_debt = 0, min_debt_zero = False, 
                    revenue_carryover = True, seed = None, LoggingInterval = 0, Report = False ):
    """Simulates the in-network, out-of-network fee-for-service model defined by SimParamsDict.

    Parameters
    ----------
    SimParamsDict : dict
        Dictionary containing the parameters defining the simulation model.
    v : array_like, optional
        1D array of costs, with one cost per period (default is None).
    f : float or array-like, default=0
        Direct payment to the provider per period from a government agency.
    tol : float, default = 1e-3
        If f != 0, then y[i] - k[i] is required to be larger than tol 
        in order for a direct payment to be applied
    initial_debt : float or int, default=0
        Provider outstanding debt entering the simulation.
    min_deb_zero : bool, default=False
        If True, the next period's debt is forced to be non-negative.
    revenue_carryover : bool, default=True
        If True, revenue in excess of current debt can offset previous debt.
    seed : int, optional
        Random number generator seed (default is None).
    LoggingInterval : int, default=0
        Print internal variables during each period that is 0 modulo
        `LoggingInterval`. A value of 0 suppresses printing.
    Report : bool, default=False
        If True, print averages of parameters and variables upon returning
        the results DataFrame.
    
    Returns
    -------
    pandas.DataFrame
        DataFrame containing the simulation results across periods.
    """

    par = SimParamsToNDarray(SimParamsDict)

    if seed is not None:
        np.random.seed( seed)

    p_b, k, mu_u, periods = ( par[ky] for ky in ['p_b', 'k', 'mu_u', 'periods'] )
    f = np.broadcast_to(np.asarray(f, dtype=float), (periods,))
    po_f_adj = np.zeros(periods)

    ## Calculate time lag and resulting variance
    w_tau = np.sqrt(par['tau']) * np.random.normal(0,1,periods)
    mu_v = par['mu_v'] + par['d_a'] * par['tau'] + par['sigma_a'] * w_tau
    sigma_v = par['sigma_a'] * np.sqrt(par['tau']) 

    ## cost v and MCO volume u across periods ( if v not provided)
    if( np.any(v==None)):  ## Generate 
        v = np.random.normal( mu_v, sigma_v, periods )
        v = np.maximum( v, par['mu_v'] )
    else:
        mu_v, sigma_v = v.mean(), v.std()
        mu_v = np.array([mu_v]*periods)
        sigma_v = np.array([sigma_v]*periods)

    u = np.random.normal( par['mu_u'], par['sigma_u'], periods )

    ## Calculate the hidden third party size
    if( np.allclose(par['n_hidden'],0)): ## Estimate h if not given
        h = np.random.normal( par['c_h']*par['mu_u'], par['c_h']*par['sigma_u'], periods)
    else: ## use the given value of h
        h = par['n_hidden']

    if( np.allclose(par['r'],0) ):  # Estimate r and use for negotiated and naive
        r = np.maximum(0,np.minimum(1,(par['p_n'] - par['p_b'])/v  * u/h )) # u/h approx c_h 
        r_est = r ## r estimated for both r_est and r itself
    else:  # use the given value of r
        r = par['r']
        r_est = np.maximum(0,np.minimum(1,(par['p_n'] - par['p_b'])/v  * u/h )) # u/h approx c_h 
    s = 1-r
    
    u_to_h_warning = """A recovery rate close to or larger than 1 implies the entirety of the non-premium paying hiddens' services
    are covered by premium paying in-network. Everyone would enter the hiddens party, which is not modeled
    in this simulation.""" ## WARNING
    assert( not np.any( np.isclose(r,1) ) ), u_to_h_warning 
    #assert( not np.any( np.isclose(r_est,1) ) ), u_to_h_warning 
        
    ## Get p_c or calculate it if necessary
    if( np.allclose( par['p_c'], 0) ):
        p_c = (1+s)*mu_v
    else:
        p_c = par['p_c']

    ## Calculate Kyle lambda and beta
    beta    = par['sigma_u'] / sigma_v/np.sqrt(1-s**2)
    lambda_ = sigma_v * np.sqrt(1-s**2) / (2 * par['sigma_u'])

    ## Initialize Model calculations 
    x = np.zeros(periods)
    y = np.zeros(periods)
    HiddensDebt = dₜ = np.zeros( periods + 1 )
    HiddensDebt[0] = initial_debt
    p_i = np.zeros(periods)
    p_o = np.zeros(periods)


    # Loop through "periods" numbers of games 
    for i in range(periods):   
        x_ = beta[i]*(p_c[i] - r[i]*v[i]) + ( k[i] - mu_u[i])/2
        x[i] = min(h[i], max(0, x_ )) #  0 <= x <= h
        y[i] = x[i] + u[i]

         ## prices
        if( revenue_carryover):
            p_i[i] = p_b[i] + r[i]*( HiddensDebt[i] +v[i]*max(0,(h[i] - (y[i] - k[i]))))/u[i]
        else:
            p_i[i] = p_b[i] + r[i]*(max(0,HiddensDebt[i])+v[i]*max(0,(h[i] - (y[i] - k[i]))))/u[i]

        p_o[i] = max( mu_v[i], p_c[i] - lambda_[i]*(y[i] - k[i]) )
        if( y[i] - k[i] > tol ):  ##Direct Payments only on out-of-network volume of 1 or more
            po_f_adj[i] =   f[i]/(y[i] - k[i])
            p_o[i] +=   po_f_adj[i]
             

        # Update debt for NEXT period 
        NetRevenue = p_i[i]*u[i] + p_o[i]*x[i] - v[i]*(u[i] + x[i])
        NewHiddenDebt = v[i]*(u[i] + h[i]) - (p_i[i]*u[i] + p_o[i]*x[i])  ## negative reduces old debt
        if( min_debt_zero):
            HiddensDebt[i+1] = max(0,HiddensDebt[i] + NewHiddenDebt)    
        else:
            HiddensDebt[i+1] = HiddensDebt[i] + NewHiddenDebt

        # Print every LoggingInterval period.
        if( LoggingInterval and i % LoggingInterval == 0): 
            print( f"period = {i:2d},  σᵥ = {sigma_v[i]:5.3f},  λ = {lambda_[i]:5.2f}, x = {x[i]:5.2f},", end = '') 
            print( f"β = {beta[i]:5.5f}, u = {u[i]:4.2f}, y = {y[i]:4.2f}, pᵢ = {p_i[i]:7.2f}" )
            print( f"              v  = {v[i]:5.2f}, h - (y-k) = {h[i] - (y[i] - k[i]):5.1f}, HdnCost = {(h[i]*v[i]):,.2f},", end = '')
            print( f" NetRev = {NetRevenue:,.2f}, NewHdebt = {NewHiddenDebt:,.2f} ")

    # Create Dataframe and use period as index:
    df = pd.DataFrame({
        'Period': np.arange(1, periods + 1),
        'Cost_v': v,
        'MCO_Volume_u': u,
        'Hidden_Party_x': x,  #y = x+u
        'Total_Volume_y': y,
        'Total_Hidden_h': h, 
        'pᵢ': p_i,
        'pₒ': p_o - po_f_adj,
        'p$_c$': p_c,
        'r':r,
        'r_est':r_est,
        'Beta': beta,
        'Lambda': lambda_,
        'HiddenDebt': HiddensDebt[:-1]
    })
    df = df.set_index('Period', drop = True)

    # Report Averages of parameters and variables 
    if( Report ):
        print( "")
        print( "="*100)
        print( f"REPORT: Averages over {periods} periods of Parameters/Variables used in Simulation")
        report  = f"μᵥ = {mu_v.mean():5.2f},  μᵤ = {par['mu_u'].mean():5.2f},  σᵥ = {sigma_v.mean():5.2f}, σᵤ = {par['sigma_u'].mean():5.2f},  "
        report += f"p_b = {par['p_b'].mean():5.2f}, p_n = {par['p_n'].mean():5.2f},   p_c = {np.mean(p_c):5.2f}, τ = {par['tau'].mean():5.2f},  σₐ = {par['sigma_a'].mean():5.2f},  \n"
        report += f"dₐ = {par['d_a'].mean():5.2},  r = {r.mean():5.2f},  hidden = {h.mean():5.1f},  k = {par['k'].mean():5.1f},  "
        report += f"admin_cost = {max(0,(v - par['mu_v']).mean()):5.2f}"
        print(report)

    return df

if __name__ == "__main__":
   
    parser = argparse.ArgumentParser()
    
    # Define keyword arguments (flags)
    parser.add_argument("--params", type=str, default="H3PA_parameters.xlsx", help="Either 'FileName.xlsx' or 'FileName.csv' = File with the parameter values.")
    parser.add_argument("--LoggingInterval", type=int, default = 0, help="Frequency of internal variable printouts")
    parser.add_argument("--Report", type = bool, default = True, help = "True if report of simulation parameter averages should be produced")
    parser.add_argument("--seed", type = int, default = 42, help = "random seed for initial simulation")
    
    args = parser.parse_args()
    FN = args.params
    LogInt = args.LoggingInterval
    DoReport = args.Report
    seed = args.seed

    if( FN[-4:] == 'xlsx'):
        df_param = pd.read_excel(FN)
    else:
        df_param = pd.read_csv(FN)

    H3PAParams = dict(zip(df_param['key'], df_param['value']))
    H3PAParams['periods'] = int(H3PAParams['periods'])
    periods = H3PAParams['periods']
    
    print("Base Parameters")
    print(H3PAParams)

    print("\nParams used in this simulation")
    SimParams = GetParameters(H3PAParams)
    print(SimParams)

    df = H3PAio_simulate( SimParams, seed = seed)
    print("\n============================")
    print("Simulation Summary")
    print(df.describe())
    fig, ax = plt.subplots( figsize = (10,4))
    ax = df.plot(y=['r','r_est'], ylabel = 'Dollars', figsize = (10,4), ax=ax, 
                 title = f'Recovery rates (given and estimated) for seed {seed}');
    ax.set_ylim(0,1);
    plt.show()

    fig_prices, ax = plt.subplots( figsize = (10,4))
    ax = df.plot(y=['pᵢ','pₒ','p$_c$'], ylabel = 'Dollars', figsize = (10,4), ax=ax, 
                 title = f'Prices per period for seed {seed}');
    ax.yaxis.set_major_formatter(ticker.StrMethodFormatter('${x:,.2f}'))
    ax.plot(df.index, [SimParams['p_b']]*periods, 'k--', alpha = 0.5)
    ax.set_ylim(bottom = 0);
    ax.legend([r'$p_i$', r'$p_o$', r'$p_c$', r'$p_b$' ]);
    plt.show()

    print("""Notice that the in-network price actually drops below the baseline price p_b. That is because we are allowing revenue carryover -- excess revenue from the previous period is being used to reduce the in-network price. Mathematically, revenue carryover and downward moving in-network prices is what allows the debt to approach an equilibrium.""")


    fig, ax = plt.subplots( figsize = (10,4))
    ax = df.plot(y=['HiddenDebt'], ylabel = 'Dollars', figsize = (10,4), ax=ax, 
                 title = f'Outstanding Debt per Period ( = Hidden Debt per period) for seed {seed}');
    ax.plot(df.index, np.maximum( df.HiddenDebt.values,0), color = 'green')
    ax.yaxis.set_major_formatter(ticker.StrMethodFormatter('${x:,.2f}'))
    ax.legend(['$d_t$ (math)','Actual debt']);
    plt.show()