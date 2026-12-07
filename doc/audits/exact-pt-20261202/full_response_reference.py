"""Linearize the complete U/V/lambda fixed-point equations without RPA vertices."""

import numpy as np

from kitaev_mf.domain.constants import G_MATRICES, N_MATRICES
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian

PAIRS=[(i,j) for i in range(4) for j in range(i+1,4)]


def full_response(cell,params,state,points,field_pattern):
    nsub=cell.num_sublattices
    nu=state.U.size
    nv=6*nsub
    total=nu+nv+3*nsub
    def unpack(x):
        u=x[:nu].reshape(state.U.shape)
        v=np.zeros_like(state.V)
        for s in range(nsub):
            for k,(i,j) in enumerate(PAIRS):
                v[s,i,j]=x[nu+6*s+k]
                v[s,j,i]=-x[nu+6*s+k]
        return u,v,x[nu+nv:].reshape(state.lambdas.shape)
    def pack_v(v):
        return np.array([v[s,i,j] for s in range(nsub) for i,j in PAIRS])
    def gauge(v):
        return np.array([np.trace(G_MATRICES[a]@v[s]) for s in range(nsub) for a in (1,2,3)])
    h0=build_bloch_hamiltonian(points,cell,params,state).numpy()
    values,vectors=np.linalg.eigh(h0)
    gap=float(np.min(abs(values)))
    assert gap>1e-6
    weights=2*(values<0).astype(float)
    dw=weights[:,:,None]-weights[:,None,:]
    de=values[:,:,None]-values[:,None,:]
    divided=np.zeros_like(de)
    np.divide(dw,de,out=divided,where=dw!=0)
    def correlators(p):
        u=[]
        for bond in cell.bonds:
            phase=np.exp(-2j*np.pi*(points@np.array(bond.cell_offset)))
            block=p[:,4*bond.sublattice_i:4*bond.sublattice_i+4,
                    4*bond.sublattice_j:4*bond.sublattice_j+4]
            u.append(np.mean((phase[:,None,None]*block).imag,axis=0))
        v=np.array([np.mean(p[:,4*s:4*s+4,4*s:4*s+4].imag,axis=0) for s in range(nsub)])
        return np.array(u),v
    p0=(vectors*weights[:,None,:])@vectors.conj().transpose(0,2,1)
    u0,v0=correlators(p0)
    background=float(max(np.max(abs(u0-state.U)),np.max(abs(v0-state.V)),np.max(abs(gauge(state.V)))))
    def derivative(dh):
        middle=vectors.conj().transpose(0,2,1)@dh@vectors
        dp=vectors@(divided*middle)@vectors.conj().transpose(0,2,1)
        return correlators(dp)
    jacobian=np.zeros((total,total))
    for column in range(total):
        unit=np.zeros(total); unit[column]=1
        du,dv,dl=unpack(unit)
        perturbed=MeanFieldState(state.U+du,state.V+dv,state.lambdas+dl)
        dh=build_bloch_hamiltonian(points,cell,params,perturbed).numpy()-h0
        out_u,out_v=derivative(dh)
        jacobian[:,column]=np.concatenate([(du-out_u).ravel(),pack_v(dv-out_v),gauge(dv)])
    random=np.random.default_rng(20261202).normal(size=total)
    random/=np.linalg.norm(random)
    du,dv,dl=unpack(random)
    perturbed=MeanFieldState(state.U+du,state.V+dv,state.lambdas+dl)
    random_dh=build_bloch_hamiltonian(points,cell,params,perturbed).numpy()-h0
    epsilon=gap/(1000*float(np.max(np.linalg.norm(random_dh,ord=2,axis=(1,2)))))
    checks=[]
    predicted=jacobian@random
    for step in (epsilon,epsilon/2,epsilon/4):
        outputs=[]
        for sign in (1,-1):
            e,z=np.linalg.eigh(h0+sign*step*random_dh)
            p=(z*(2*(e<0))[:,None,:])@z.conj().transpose(0,2,1)
            outputs.append(correlators(p))
        fd_u=(outputs[0][0]-outputs[1][0])/(2*step)
        fd_v=(outputs[0][1]-outputs[1][1])/(2*step)
        measured=np.concatenate([(du-fd_u).ravel(),pack_v(dv-fd_v),gauge(dv)])
        relative=float(np.linalg.norm(measured-predicted)/np.linalg.norm(predicted))
        checks.append({'step':step,'full_residual_map_derivative_relative_error':relative})
    assert checks[-1]['full_residual_map_derivative_relative_error']<1e-6
    assert checks[-1]['full_residual_map_derivative_relative_error']<checks[0]['full_residual_map_derivative_relative_error']
    dh=np.zeros_like(h0)
    for s in range(nsub):
        for a in range(3):
            dh[:,4*s:4*s+4,4*s:4*s+4]-=.5j*field_pattern[s,a]*N_MATRICES[a+1]
    out_u,out_v=derivative(dh)
    source=np.concatenate([-out_u.ravel(),-pack_v(out_v),np.zeros(3*nsub)])
    solution,_,rank,singular=np.linalg.lstsq(jacobian,-source,rcond=1e-11)
    du,dv,dl=unpack(solution)
    magnetization=dv[:,0,1:]
    response=float(np.sum(field_pattern*magnetization)/nsub)
    residual=float(np.linalg.norm(jacobian@solution+source))
    assert background<1e-8 and residual<1e-8
    return {'variables':total,'Jacobian_rank':int(rank),'minimum_Bloch_abs_energy':gap,
            'full_residual_map_finite_difference_checks':checks,
            'Jacobian_singular_values':singular.tolist(),'background_residual':background,
            'linear_system_residual':residual,'directional_response_per_site':response,
            'magnetization_response_by_site':magnetization.tolist(),
            'bond_response_norm':float(np.linalg.norm(du)),
            'gauge_response_residual':float(np.max(abs(gauge(dv))))}
