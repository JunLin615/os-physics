"""Infer mixed inventory, wall storage, exchange and outlet probe lag."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares


def _history(edges, streams, h_in, table, initial_K, fixed, params):
    m,c,g,tau = np.exp(params)
    n = len(streams)
    times = [t+d for (t,_),d in zip(streams,fixed[n:])]
    grid = np.unique(np.concatenate([edges]+[t[(t>edges[0])&(t<edges[-1])] for t in times]))
    rates = np.column_stack([gain*np.interp(grid,t,y) for t,(_,y),gain in zip(times,streams,fixed)])
    source,flow = rates@h_in,rates.sum(axis=1)
    h_grid = table.enthalpy(table.t)
    cp = np.asarray(table.summary["cp_J_kgK"])
    slope = np.diff(cp)/np.diff(table.t)

    def invert(h):
        j = min(len(slope)-1,max(0,int(h_grid.searchsorted(h))-1))
        dh = h-h_grid[j]
        heat = np.sqrt(max(0,cp[j]**2+2*slope[j]*dh))
        return table.t[j]+2*dh/(cp[j]+heat),heat

    state = np.r_[table.enthalpy(initial_K),initial_K,initial_K,np.zeros(12)]
    rows = []
    for i,dt in enumerate(np.diff(grid)):
        def rhs(t,z):
            h,w,p = z[:3]
            u = t/dt
            incoming = (1-u)*source[i]+u*source[i+1]
            rate = (1-u)*flow[i]+u*flow[i+1]
            fluid,heat = invert(h)
            exchange = g*(fluid-w)
            dh,dw,dp = (incoming-rate*h-exchange)/m,exchange/c,(fluid-p)/tau
            # State sensitivities to log(m), log(C), log(G), log(tau).
            a = np.array([[(-rate-g/heat)/m,g/m,0],
                          [g/(c*heat),-g/c,0],[1/(tau*heat),0,-1/tau]])
            b = np.array([[-dh,0,-exchange/m,0],[0,-dw,dw,0],[0,0,0,-dp]])
            return np.concatenate(([dh,dw,dp],(a@z[3:].reshape(3,4)+b).ravel()))

        step = solve_ivp(rhs,(0,dt),state,method="DOP853",rtol=1e-9,atol=1e-10)
        if not step.success:
            raise ValueError("tank wall integration failed, check time scales")
        state = step.y[:,-1]
        if grid[i+1]==edges[len(rows)+1]:
            rows.append(state)
    rows = np.asarray(rows)
    if (not np.isfinite(rows).all() or np.any(rows[:,0]<h_grid[0]-1e-8)
            or np.any(rows[:,0]>h_grid[-1]+1e-8)):
        raise ValueError("wall fit leaves the fluid temperature domain")
    fluid = np.array([invert(h)[0] for h in rows[:,0]])
    sensitivities = rows[:,3:].reshape(-1,3,4)
    fluid_jac = sensitivities[:,0]/table.enthalpy.derivative()(np.clip(fluid,table.t[0],table.t[-1]))[:,None]
    return fluid,rows[:,1:3],sensitivities[:,1:],fluid_jac


def fit_wall(edges,streams,h_in,table,initial_K,fixed,bounds,sigma_K,observations,train,test,rtol,*,
             capacity_bounds_J_K,conductance_bounds_W_K,response_bounds_s,
             wall_K=None,wall_sigma_K=None,probe_intervals=None,wall_intervals=None):
    limits = np.asarray([bounds,capacity_bounds_J_K,conductance_bounds_W_K,response_bounds_s],float)
    if (limits.shape!=(4,2) or not np.isfinite(limits).all() or np.any(limits<=0)
            or np.any(limits[:,0]>=limits[:,1])):
        raise ValueError("require positive increasing tank wall parameter bounds")
    def mask(selection):
        selected = train.copy()
        if selection is not None:
            selected[:] = False
            for i in selection:
                if type(i) is not int or not 0<=i<len(train) or selected[i] or not train[i]:
                    raise ValueError("select unique training intervals for each sensor")
                selected[i] = True
        if not selected.any():
            raise ValueError("provide training observations")
        return selected

    probe = mask(probe_intervals)
    measured = np.column_stack([np.zeros(len(train)),observations])
    valid = np.column_stack([np.zeros(len(train),bool),probe])
    noise = np.array([1.,sigma_K])
    if wall_K is not None or wall_sigma_K is not None or wall_intervals is not None:
        wall = np.asarray(wall_K,float)
        if (wall.shape!=train.shape or not np.isfinite(wall).all() or min(wall)<=0
                or type(wall_sigma_K) not in (int,float) or not 0<wall_sigma_K<np.inf):
            raise ValueError("provide positive wall_K per interval end and wall_sigma_K")
        measured[:,0] = wall
        noise[0] = wall_sigma_K
        valid[:,0] = mask(wall_intervals)
    if valid.sum()<4:
        return dict(status="insufficient_observations",observations=int(valid.sum()))

    cache = {}
    def model(x):
        if not np.array_equal(cache.get("x"),x):
            fluid,y,jac,fluid_jac = _history(edges,streams,h_in,table,initial_K,fixed,x)
            cache.update(x=x.copy(),fluid=fluid,y=y,jac=jac/noise[None,:,None],fluid_jac=fluid_jac)
        return cache

    def residual(x):
        return ((model(x)["y"]-measured)/noise)[valid]

    def jacobian(x):
        return model(x)["jac"][valid]

    lo,hi = np.log(limits.T)
    sol = least_squares(residual,(lo+hi)/2,jac=jacobian,bounds=(lo,hi),max_nfev=50)
    data = model(sol.x)
    def spectrum(j):
        s = np.linalg.svd(j,compute_uv=False)
        return dict(rank=int(np.sum(s>max(1.,s[0])*rtol)),singular_values=s.tolist())

    result = dict(observations=int(valid.sum()),probe_only=spectrum(data["jac"][probe,1]),combined=spectrum(sol.jac),
                  chi_square=float(sol.fun@sol.fun))
    if not sol.success or sol.active_mask.any() or result["combined"]["rank"]<4:
        return dict(result,status="unresolved_wall_fit")
    _,s,v = np.linalg.svd(sol.jac,full_matrices=False)
    factor = v.T/s
    m,c,g,tau = np.exp(sol.x)
    result.update(status="fitted",inventory_kg=float(m),capacity_J_K=float(c),
                  conductance_W_K=float(g),response_s=float(tau),
                  fluid_test_parameter_std_K=np.linalg.norm(data["fluid_jac"][test]@factor,axis=1).tolist(),
                  log_covariance=(factor@factor.T).tolist(),fluid_K=data["fluid"].tolist())
    for k,name in enumerate(("wall","probe")):
        y = data["y"][:,k]
        result[name+"_K"] = y.tolist()
        if valid[:,k].any():
            error = y-measured[:,k]
            result[name+"_test_parameter_std_K"] = (
                np.linalg.norm(data["jac"][test,k]@factor,axis=1)*noise[k]).tolist()
            result[name+"_test_rmse_K"] = float(np.sqrt(np.mean(error[test]**2)))
    return result
