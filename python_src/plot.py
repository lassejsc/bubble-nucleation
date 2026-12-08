import matplotlib.pyplot as plt
import numpy as np
import matplotlib

plt.rcParams['text.usetex'] = True
plt.rcParams.update({'font.size': 22})

#pars[:4,0]
def plot_linear_scaling(boundaries:list,tau_crit,tau_crit_err,nu,nu_err,fit,cut_off_err,y_var="\\phi"): #err are one sigma
    b=np.linspace(0,1.5*boundaries[0]**(-1/nu),500)
    x=np.array(boundaries)**(-1/nu)
    x_err=(1/nu**2*np.array(boundaries)**(-1/nu)*np.log(np.array(boundaries))*nu_err)
   
    ax=plt.gca()
    par,sigma=fit
    y_fit=par[0]*b+par[1]
    y_err=np.sqrt((sigma[0]*b)**2+sigma[1]**2)
    err_comb=np.sqrt(sigma[1]**2+cut_off_err**2)
    ax.set_title(fr"Finite-size scaling of ${y_var}_c(L)$")
    def draw(ax):
        ax.plot(b,y_fit,label=r"Scaling fit",color="r")
        
        ax.errorbar(x,tau_crit,yerr=tau_crit_err,xerr=x_err,fmt="o",
                ms=3, mfc='white', mec='#222222', mew=0.7,   # small hollow points
                ecolor='#777777', elinewidth=1,            # thin grey bars
                capsize=2, capthick=0.6,                   # small caps
                zorder=2)
        ax.fill_between(
            b,
            y_fit - y_err,
            y_fit + y_err,
            color="b",
            alpha=0.2,
            label=r"$\pm1\sigma$ fit band",
        )
    draw(ax)
    ax.set_xlabel(r"$L^{-1/\nu}$")
    ax.set_ylabel(rf"${y_var}_c(L)$")

    # ins = ax.inset_axes([0.60, 0.04, 0.37, 0.40])
    # draw(ins)
    # Nzoom=24
    #ins.set_xlim(x[-1]-x_err[-1]*2,x[-Nzoom])
    # ins.set_xlim(0,x[-Nzoom])
    # ins.set_ylim(par[1]-err_comb*20,tau_crit[-Nzoom])#par[1]*(1+0.01))
    # ins.tick_params(labelsize=7)
    ax.xaxis.set_major_locator(matplotlib.ticker.AutoLocator())
    ax.xaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator())

    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(12))
    ax.yaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator())

    # ins.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(10))
    # ins.yaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator())
    value_text=rf"${y_var}_c(\infty)={par[1]:.6f}\pm{err_comb:.6f}$" 
    ax.axvline(0, color='#999999', lw=1.5, ls=':', zorder=1)
    ax.axhline(par[1],color='#999999', lw=1.5, ls=':', zorder=1,label=value_text)
    # ins.legend()
    # ax.indicate_inset_zoom(ins, edgecolor='#999999', lw=0.7)
    ax.set_ylim(par[1]-err_comb,max(tau_crit)+1.5*np.max(tau_crit_err))
    ax.set_xlim(-x_err[-1],boundaries[0]**(-1/nu)+2*x_err[0])
    ax.legend(loc="upper left")
    
def plot_width_scaling(boundaries:list,nabla,nabla_err,fit):
    par,cov=fit
    ax=plt.gca()
    sigma=np.sqrt(np.diag(cov))

    b=np.linspace(boundaries[0],boundaries[-1],500)
    y_err=np.sqrt((b**(-1/par[0])*sigma[1])**2+(b**(-1/par[0])*np.log(b)*par[0]**(-2)*sigma[0])**2)
    y_fit=par[1]*b**(-1/par[0])

    value_text=r"$L^{{-1/\nu_f}}$ fit"
    ax.set_title(rf"$\nu_f={par[0]:.6f}\pm{sigma[0]:.6f}$")
    def draw(ax):
        ax.plot(b,par[1]*b**(-1/par[0]),color="r",label=value_text)
        ax.errorbar(boundaries,nabla,yerr=nabla_err,fmt="o",
                ms=3, mfc='white', mec='#222222', mew=0.7,   # small hollow points
                ecolor='#777777', elinewidth=1,            # thin grey bars
                capsize=2, capthick=0.6,                   # small caps
                zorder=2)
        # ax.fill_between(
        #     b,
        #     y_fit-y_err,
        #     y_fit+y_err,
        #     color="b",
        #     alpha=0.2,
        #     label=r"$\pm1\sigma$ fit band",
        # )
    draw(ax)
    ax.legend()

    ax.set_xlabel(r"$L$")
    ax.set_ylabel(r"$\Delta(L)$")
    print(value_text)
    
