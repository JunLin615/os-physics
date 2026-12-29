"""Exact covariance of a bilinear integral for independent rate and probe errors."""
import numpy as np
from scipy.sparse import csr_matrix, hstack


def _weights(t, knots, sigma):
    left = np.clip(np.searchsorted(t,knots)-1,0,len(t)-2)
    u = (knots-t[left])/(t[left+1]-t[left])
    values = sigma*np.column_stack((1-u,u)).ravel()
    cols = np.column_stack((left,left+1)).ravel()
    result = csr_matrix((values,cols,np.arange(0,len(cols)+1,2)),shape=(len(knots),len(t)))
    result.eliminate_zeros()
    return result


def propagate(knots, index, channels, rate, rise, lags, *, source, inlet_sample_K=0,
              outlet_sample_K=0, rate_sample_W_K=0, inlet_bias_K=0, outlet_bias_K=0,
              bias_correlation=0, rate_bias_W_K=0, rate_relative_gain=0):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe the basis of the calorimetry uncertainty")
    sigmas = (inlet_sample_K,outlet_sample_K,rate_sample_W_K,inlet_bias_K,
              outlet_bias_K,rate_bias_W_K,rate_relative_gain)
    if (any(type(v) not in (float,int) or not np.isfinite(v) or v<0 for v in sigmas)
            or type(bias_correlation) not in (int,float) or not -1 <= bias_correlation <= 1):
        raise ValueError("nonnegative standard deviations and correlation in [-1,1] required")
    # A perfectly common additive temperature offset cancels.
    offset = np.sqrt((inlet_bias_K-outlet_bias_K)**2+
                     2*inlet_bias_K*outlet_bias_K*(1-bias_correlation))
    ones = np.ones((len(knots),1))
    a = _weights(channels["inlet"][0],knots,-inlet_sample_K)
    b = _weights(channels["outlet"][0],knots,outlet_sample_K)
    temp = hstack([a,b,csr_matrix(offset*ones)],format="csr")
    # Segmentwise constant corrections at both endpoints. Constant offsets
    # pass through the derivative with zero contribution.
    derivative = hstack([lags[0]*(a[1:]-a[:-1]),lags[1]*(b[1:]-b[:-1]),
                         csr_matrix((len(knots)-1,1))],format="csr")
    change = np.zeros(len(knots)-1)
    for name,tau in zip(("inlet","outlet"),(-lags[0],lags[1])):
        change += tau*np.diff(np.interp(knots,*channels[name]))
    flow = hstack([_weights(channels["rate"][0],knots,rate_sample_W_K),
                   csr_matrix(rate_bias_W_K*ones),csr_matrix(rate_relative_gain*rate[:,None])],
                  format="csr")
    # Each segment has a 2x2 linear shape mass matrix dt/6 [[2,1],[1,2]].
    dt = np.diff(knots)/6
    rows = np.repeat(np.arange(len(index)-1),np.diff(index))
    combine = csr_matrix((np.ones(len(dt)),(rows,np.arange(len(dt)))),shape=(len(index)-1,len(dt)))
    local = ((2*temp[:-1]+temp[1:]).multiply(dt[:,None])+.5*derivative).tocsr()
    other = ((temp[:-1]+2*temp[1:]).multiply(dt[:,None])+.5*derivative).tocsr()
    jt = combine@(local.multiply(rate[:-1,None])+other.multiply(rate[1:,None]))
    left = dt*(2*rise[:-1]+rise[1:])+.5*change
    right = dt*(rise[:-1]+2*rise[1:])+.5*change
    jg = combine@(flow[:-1].multiply(left[:,None])+flow[1:].multiply(right[:,None]))
    linear = (jt@jt.T+jg@jg.T).toarray()
    # Index only pairs present together, avoiding a dense sample cross product.
    ids, values, owners = [], [], []
    for row,(i,j) in enumerate(zip(index[:-1],index[1:])):
        block = (flow[i:j].T@local[i:j]+flow[i+1:j+1].T@other[i:j]).tocoo()
        ids.extend(zip(block.row,block.col))
        values.extend(block.data)
        owners.extend([row]*block.nnz)
    keys = {}
    cols = [keys.setdefault(pair,len(keys)) for pair in ids]
    pairs = csr_matrix((values,(owners,cols)),shape=(len(index)-1,len(keys)))
    product = (pairs@pairs.T).toarray()
    covariance = linear+product
    return dict(source=source,covariance_J2=covariance.tolist(),product_covariance_J2=product.tolist(),
                std_J=np.sqrt(covariance.diagonal()).tolist(),total_std_J=float(np.sqrt(max(0,covariance.sum()))))
