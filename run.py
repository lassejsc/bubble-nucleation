import argparse
import os
import subprocess
import sys
import time

import glob
import matplotlib.pyplot as plt
import numpy as np
import scipy.stats as st
from scipy import integrate
from scipy.optimize import curve_fit
from scipy.special import erf

#----------------------------------------------------------------
#   Input parameters
#
#
#----------------------------------------------------------------


parser= argparse.ArgumentParser(add_help=False)
parser.add_argument("--input",help="folder to data to plot instead of running simulation",type=str,default="")
parser.add_argument("--old_interval_find",help="Whether to use the old interval find method, ignore if you dont know what this does",type=bool,default=False)
parser.add_argument("-t","--transition",help="The type of transition to use, current options: fast,slow,equal_size",required=True)
args,_ = parser.parse_known_args()

read_data=args.input
ttype=args.transition.lower()
#ttype=args.transition.lower()
if not read_data:

    if ttype=="fast":
        parser.add_argument("-G_f",help="value of percolation rate Gamma(t_f)=Gamma_f (default=1) should not make difference if changed if properly scaled",required=False,default=1,type=float)
        parser.add_argument("--tau_init",help="Interval where to start searching from, if you use non-default -G_f this should be changed",nargs="+",required=False,type=float,default=[-1.04,-1])
    elif ttype=="slow":
        parser.add_argument("-G_0",help="value of constant percolation rate Gamma_0 for vacuum (default=1)",required=False,type=float)
        parser.add_argument("-h0","--hubble",help="value of the hubble constant at start of transition( dev purposes only )",default=1)
        parser.add_argument("--tau_init",help="Interval where to start searching from, if you use non-default -G_0 this should be changed",nargs="+",required=False,type=float,default=[-0.369,-0.363])
    elif ttype=="equal_size":
        parser.add_argument("-r","--radius",help="bubble radii",required=True)
    else:
        raise ValueError(f"Unknown transition type: {args.transition}\n Available types are (fast,slow,equal_size)")
    parser.add_argument("-d","--div",help="Number of points to sample from single system size for step function fit, default=8",type=int,required=False,default=8)
    parser.add_argument("-j","--threads",help="number of threads to use, total trials is threads*n_repeat",required=True,type=int)
    parser.add_argument("-n","--n_repeat",help="number of trials each thread does",required=True,type=int)
    parser.add_argument("-b","--boundaries", help="list of boundary sizes to simulate",nargs='+',required=True,type=int)
    parser.add_argument("--step",help="list of boundary sizes to simulate with step",nargs=1,required=False,type=int)
if read_data or "--help" in sys.argv or "-h" in sys.argv:
    parser.add_argument("--plot",help="Whether to plot or not, requires --input",action="store_true")
    parser.add_argument("-s",help="Whether to save plots, requires --input",action="store_true")
    parser.add_argument("--plot_stability",help="Plot data with increasing cutoff at lower boundary size, requires --input",action="store_true")


parser.add_argument(
"-h", "--help",
action="help",
default=argparse.SUPPRESS,
help="show this help message and exit"
)
args=parser.parse_args()

if read_data:
    do_plot=args.plot
    do_plot_stability=args.plot_stability
    save_plot=args.s
#Main repeats

if not read_data:
    hubble=""
    repeats=args.n_repeat
    threads=args.threads
    tau_div=args.div
    step=args.step
    use_old_interval_find=args.old_interval_find 

    if ttype!="equal_size":
        tau_upper=args.tau_init[1]
        tau_lower=args.tau_init[0]
    if ttype=="slow":
        p_f=args.G_0
        simulation_name="slow_transition_sim.o"
        hubble=1
    elif ttype=="fast":
        p_f=args.G_f
        simulation_name="fast_transition_sim.o"

    elif ttype=="equal_size":
        p_f=args.radius
        simulation_name="equal_sized_spheres.o"    

    boundaries=args.boundaries
    if step:
        boundaries=np.arange(boundaries[0],boundaries[1],step[0])
#----------------------------------------------------------------
#   Definitions
#
#
#----------------------------------------------------------------

def step_function(tau,tau_critical,nabla):
    return 1/2*(1+erf((tau-tau_critical)/nabla))
def wilson(c, p_hat,n):
    z_score = st.norm.ppf(1 - ((1 - c) / 2))
    high=(1+z_score**2/n)**(-1)*(p_hat+z_score**2/(2*n)+z_score/(2*n)*np.sqrt(4*n*p_hat*(1-p_hat)+z_score**2))
    low=   (1+z_score**2/n)**(-1)*(p_hat+z_score**2/(2*n)-z_score/(2*n)*np.sqrt(4*n*p_hat*(1-p_hat)+z_score**2)) 
    return p_hat-low,high-p_hat
def N_integrand(eta):
    return eta**(-4)*np.exp(-4*np.pi/3*p_f*(1/3*(-eta)**3-3/2*(eta)**2-3*eta-np.log(-eta)-11/6))

#----------------------------------------------------------------
#   File manipulation, the data gets saved to /tmp/data.dat momentarily
#   if this folder already exists throws exception
#----------------------------------------------------------------
if not read_data:
    try:
        os.mkdir("tmp")
    except FileExistsError:
        print("Found ./tmp/ already") 
#----------------------------------------------------------------
#   Main loop
#
#
#----------------------------------------------------------------

#For initial value forking
    repeat_step=1
    repeat_fork=1

    if ttype=="equal_size":
        #tau_div=14
        tau_upper=0.294
        tau_lower=0.287
        adjust_size=0.001
    elif ttype=="fast":
        #tau_div=10
        adjust_size=0.05
    else:
        #tau_div=10
        adjust_size=0.001
#Aim for 0.35-0.65 for symmetric error at 1000 repeats

    pid=os.getpid()
    start=time.time()
    result="" 
    #Try to adjust the initial interval such that we start from roughly correct area
    #Done for threads number of repeats, #TODO: maybe add adjustable 
    if use_old_interval_find:
        print(tau_lower,tau_upper)
        for _ in range(repeat_fork):
            taus = np.linspace(tau_lower,tau_upper,tau_div)
            for tau in taus:
                if ttype=="slow":
                    result = integrate.quad(lambda x:N_integrand(x),-1,tau )[0]*boundaries[0]**3

                os.system(f"./{simulation_name} {tau} {p_f} {boundaries[0]} {repeat_step} {threads} {hubble} {result} >> ./tmp/data_test_{pid}.dat")
            taus, successes = np.loadtxt(f"./tmp/data_test_{pid}.dat",unpack=True)
            for i,(tau,success) in enumerate(zip(taus,successes)):
                if success>successes[i-1]:
                    prob=success/(repeat_step*threads)
                    # print("debug",prob,tau,tau_lower,tau_upper)
                    if ( prob<0.3 and tau>tau_lower):
                        tau_lower=tau
                    elif ( prob>0.6 and tau<tau_upper):
                        tau_upper=tau

            #probabilities = successes/(threads*repeats)
            print(tau_lower,tau_upper)
            os.system(f"rm ./tmp/data_test_{pid}.dat")
        print(f"Refinement {time.time()-start}s")
        taus = np.linspace((tau_lower+tau_upper)/2,1,tau_div)
        tau=tau_lower-(tau_upper-tau_lower)/3
    
    tau_crit=[]
    tau_crit_err=[]
    last_midpoint=None
    for i,boundary in enumerate(boundaries):
        os.system(f"touch ./tmp/data_{pid}.dat")
        start=time.time()
        if use_old_interval_find:

            print("boundary,tau:",boundary,tau)
            for _ in range(tau_div):
                if ttype=="slow":
                    result = integrate.quad(lambda x:N_integrand(x),-1,tau )[0]*boundary**3

                os.system(f"./{simulation_name} {tau} {p_f} {boundary} {repeats} {threads} {hubble} {result} >> ./tmp/data_{pid}.dat")
                taus, successes = np.loadtxt(f"./tmp/data_{pid}.dat",unpack=True)
                try:
                    probability = successes[-1]/(repeats*threads) 
                except IndexError:
                    probability=successes/(repeats*threads)
                if (probability<0.35): 
                    tau=tau+adjust_size #0.03 initially
                elif (probability >= 0.65):
                    tau=tau-adjust_size*np.random.random()
                elif (probability >=0.35 ):
                    tau=tau+adjust_size/3

        else:
            for tau in np.linspace(tau_lower,tau_upper,tau_div):
                if ttype=="slow":
                    result = integrate.quad(lambda x:N_integrand(x),-1,tau )[0]*boundary**3

                print(f"./{simulation_name} {tau} {p_f} {boundary} {repeats} {threads} {hubble} {result} >> ./tmp/data.dat")
                os.system(f"./{simulation_name} {tau} {p_f} {boundary} {repeats} {threads} {hubble} {result} >> ./tmp/data_{pid}.dat")
            

        print(f"Step took: {(time.time()-start)/60} min")

        #----------------------------------------------------------------
        #   Fitting the step function and saving results
        #   Adjusting interval if not old interval find
        #
        #----------------------------------------------------------------

        error_both=[]
        error_max=[]
        taus,successes = np.loadtxt(f"./tmp/data_{pid}.dat",unpack=True)
        probabilities = successes/(threads*repeats)
        for tau_l,probability in zip(taus,probabilities):
            error = wilson(0.69,probability,threads*repeats)
            error_max.append(max(error))
            error_both.append(error)
            if probability>=0.35 and tau_l<tau and use_old_interval_find:
                tau=tau_l
        data=np.array([taus,probabilities])
        data=data[:,np.argsort(data[0])]
        mask=np.logical_and(data[1]>=0.35,data[1]<=0.65) #Mask out data not in correct range
        taus=data[0][mask]

        rejections_low=np.count_nonzero(data[1]<0.35)
        rejections_high=np.count_nonzero(data[1]>0.65)

        probabilities=data[1][mask]
        error_max=np.array(error_max)[mask]
        error_both=np.array(error_both)[mask]

        #Do the fit and get the fit variables etc
        try:
            par,cov=curve_fit(step_function,taus,probabilities,p0=[(taus[-1]-taus[0])/2,1],sigma=error_max,absolute_sigma=True)
        except ValueError as e:
            print("Fitting failed: ", e)
            continue

        fit_error = np.sqrt(np.diag(cov))
        error_both=np.array(error_both)

        tau_crit_err.append(fit_error[0])
        tau_crit.append(par[0])

        # tau_upper=taus[-1]
        # tau_lower=taus[0]
        tau_lower,tau_upper=np.interp([0.3,0.6],probabilities,taus)
        
        current_width=np.abs(tau_upper-tau_lower)
        #Adjust the interval we are looking at based on finite scaling expectetations.
        if not use_old_interval_find:
            # mid_point=(tau_upper-tau_lower)/2+tau_lower
            mid_point=np.interp(0.5,probabilities,taus)
            #Mid point for larger volumes should always tend towards smaller values
            if last_midpoint and mid_point>last_midpoint: 
                mid_point=last_midpoint
            last_midpoint=mid_point

            if i+1<=len(boundaries)-1:
                next_width_low=(boundaries[i+1]/boundary)**(-1/0.876)*current_width/1.5
                next_width_high=next_width_low/1.5
                print(rejections_low,rejections_high)
                if rejections_low>0:
                   next_width_low*=0.99 
                if rejections_high>0:
                    next_width_high*=0.99
                #we dont want the width to be too narrow nor too wide
                #we would expect it to be half but we found this to be too strict as there is some uncertainty here
                #on the otherhand 1 would capture the whole interval, hence too wide.
                #hence we use 1.5 as a nice middle ground, but this could be made adjustable
                tau_upper=mid_point+next_width_high
                tau_lower=mid_point-next_width_low


            print(tau_upper,tau_lower,mid_point,par[0],current_width,taus[0],taus[-1])
        
        #Save data
        data=np.array(np.hstack([par,fit_error]))
        data = np.vstack([data,np.vstack([taus,probabilities,error_both[:,0],error_both[:,1]]).T])

        comment = ("Data is stored in the following manner\n\
        First row:         tau_crit,nabla,tau_crit_fit_error,nabla_fit_error\n\
        Rows after this:   tau,probability, wilson_low, wilson_high")
        current_time=time.strftime('%d-%h--%H:%M',time.localtime(time.time()))
        np.savetxt(f"data_{boundary}_{current_time}_wil_{simulation_name}_{pid}.dat",data,header=f"Boundary size = {boundary},repeat={repeats},threads={threads}\n {comment}")
        os.system(f"rm ./tmp/data_{pid}.dat")

    #os.system("rm -r ./tmp/")

if read_data:
    from python_src.read_data import read_dat_files
    from python_src.scaling import scaling_fit,width_scaling,try_fit

    pars=[]
    tau_crit,tau_crit_err,nabla,nabla_err,repeats,threads,boundaries= read_dat_files(read_data,ttype)
    current_time=time.strftime('%d-%h--%H:%M',time.localtime(time.time()))
    for i in range(len(boundaries)-2):
        nu_scaling_fit=try_fit(width_scaling,boundaries[i:],nabla[i:],nabla_err[i:])
        # def func(x,a,b):
        #     return -x*1/a+b
        # nu_scaling_fit1=curve_fit(func,np.log(np.array(boundaries[i:])),np.log(np.array(nabla[i:])),sigma=np.array(nabla_err[i:])/np.array(nabla[i:]),absolute_sigma=True,maxfev=1000)
        # print(nu_scaling_fit1[0][0],np.sqrt(np.diag(nu_scaling_fit1[1]))[0])
        if nu_scaling_fit is None:
            print("Warning: width scaling fit failed. Stopping")
            break
        par,cov=nu_scaling_fit
        # nu=-1/par[0]
        # nu_err=np.sqrt(np.diag(cov))[0]*par[0]**(-2)

        # print(f"Boundary sizes: {boundaries[i]}...{boundaries[-1]}\n\tNu exponent: {nu}\t\t Error: {nu_err}")#,np.sqrt(np.diag(cov))[:])
        print(f"Boundary sizes: {boundaries[i]}...{boundaries[-1]}\n\tNu exponent: {par[0]}\t\t Error: {np.sqrt(np.diag(cov))[0]}")#,np.sqrt(np.diag(cov))[:])
        #Critical exponent nu
        nu=par[0]
        nu_err=np.sqrt(np.diag(cov))[0]
        # nu=nu_scaling_fit1[0][0]
        # nu_err=np.sqrt(np.diag(nu_scaling_fit1[1]))[0]

        #Initial guess and bounds for ODR fit
        fbeta0=[10,tau_crit[-1]]
        if tau_crit[-1]<0:
            fbounds=([0,tau_crit[-1]*(1+0.01)],[10,tau_crit[-1]*(1-0.01)])
        else:
            fbounds=([0,tau_crit[-1]*(1-0.01)],[10,tau_crit[-1]*(1+0.01)])
        finite_scaling_fit=scaling_fit(boundaries[i:],nu,nu_err,tau_crit[i:],tau_crit_err[i:],fbeta0,fbounds)
        
        if i==0:
            full_nu=nu
            full_nu_err=nu_err
            full_fit=finite_scaling_fit

        if finite_scaling_fit is not None:
            # bounds.append(boundaries[i])
            par,cov=finite_scaling_fit
            print(f"\tCritical value: {par[1]}\t Error: {cov[1]}")
            pars.append([par[1],cov[1]])
        print("-"*os.get_terminal_size().columns)

    if do_plot:

        from python_src import plot 
        #tau_crit_err_test=np.sqrt(np.array(tau_crit_err)**2)#+(boundaries**(-1/nu_err-1))**2)
        #plt.errorbar(boundaries,tau_crit,yerr=tau_crit_err,linestyle=None)
        # plt.plot(b,finitescaling(b,*par),label=f"Fit,err={par[0],np.sqrt(np.diag(cov))[0]}")

        pars=np.array(pars)

        #FSS fit
        plot.plot_linear_scaling(boundaries,tau_crit,tau_crit_err,full_nu,full_nu_err,full_fit,np.std(pars[:6,0]),y_var="\\eta")
        if save_plot:
            plt.savefig(fname="plot_linear_ffs_scaling.png")
        else:
            plt.show()

        plt.cla()

        #Width scaling fit
        nu_scaling_fit=try_fit(width_scaling,boundaries[:],nabla[:],nabla_err[:])
        plot.plot_width_scaling(boundaries,nabla,nabla_err,nu_scaling_fit)
        if save_plot:
            plt.savefig(fname="plot_nu_width_scaling.png")
        else:
            plt.show()

