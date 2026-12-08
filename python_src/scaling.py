import numpy as np
from odrpack import odr_fit
from scipy.optimize import curve_fit

def try_fit(func,boundaries,val,val_error):
    try:
        par,cov = curve_fit(func,boundaries,val,sigma=val_error,absolute_sigma=True,maxfev=10000)
    except ValueError as e:
        print(f"Fit failed for {func.to_str()}: {e}")
        return None
    return par,cov

def width_scaling(L,nu,a):
    return L**(-1/nu)*(a)

def scaling_fit(boundaries,nu,nu_err,tau_crit,tau_crit_err,beta0,bounds):
    x=np.array(boundaries)**(-1/nu)
    x_err=1/nu**2*np.array(boundaries)**(-1/nu)*np.log(np.array(boundaries))*nu_err
    def linfit(x,beta):
        b1,b2=beta
        return b1*x+b2 
    fit=odr_fit(linfit,x,tau_crit,beta0,bounds=bounds,weight_x=1/x_err**2,weight_y=1/np.array(tau_crit_err)**2)
    # print(fit.stopreason,fit.beta,fit.sd_beta, fit.beta[1]-fit.sd_beta[1],fit.beta[1]+fit.sd_beta[1]) 
    return fit.beta,fit.sd_beta


