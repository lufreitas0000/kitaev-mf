"""Full 18-variable onsite/gauge response from spectral-projector Frechet derivatives."""

import json
import numpy as np

from kitaev_mf.domain.constants import G_MATRICES
from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian
from kitaev_mf.services.auxiliary_gap_analytic import evaluate_discrete_mesh_analytic


PAIRS=[(i,j) for i in range(4) for j in range(i+1,4)]


def unpack(x):
    v=np.zeros((2,4,4))
    for s in range(2):
        for k,(i,j) in enumerate(PAIRS):
            v[s,i,j]=x[6*s+k]
            v[s,j,i]=-x[6*s+k]
    return v,x[12:].reshape(2,3)


def pack(v):
    return np.array([v[s,i,j] for s in range(2) for i,j in PAIRS])


def gauge(v):
    return np.array([np.trace(G_MATRICES[a]@v[s]) for s in range(2) for a in (1,2,3)])


def audit(nk,kabs):
    cell=make_honeycomb_2site()
    pts=cell.make_k_grid(nk,nk)
    f=1+np.exp(2j*np.pi*pts[:,0])+np.exp(2j*np.pi*pts[:,1])
    v=float(np.mean(abs(f))/3)
    state0=MeanFieldState.from_pure_kitaev(cell,u_gauge=1.,u_matter=-v)
    params=ModelParameters(K=-kabs)
    h0=build_bloch_hamiltonian(pts,cell,params,state0).numpy()
    values,vectors=np.linalg.eigh(h0)
    assert np.min(abs(values))>1e-5
    weights=2*(values<0).astype(float)
    p0=(vectors*weights[:,None,:])@vectors.conj().transpose(0,2,1)
    u0=[]
    for bond in cell.bonds:
        phase=np.exp(-2j*np.pi*(pts@np.array(bond.cell_offset)))
        u0.append(np.mean((phase[:,None,None]*p0[:,:4,4:]).imag,axis=0))
    background_error=float(np.max(abs(np.array(u0)-state0.U)))
    assert background_error<1e-12
    delta_weight=weights[:,:,None]-weights[:,None,:]
    delta_energy=values[:,:,None]-values[:,None,:]
    divided=np.zeros_like(delta_energy)
    np.divide(delta_weight,delta_energy,out=divided,where=delta_weight!=0)
    def frechet(dh):
        rotated=vectors.conj().transpose(0,2,1)@dh@vectors
        return vectors@(divided*rotated)@vectors.conj().transpose(0,2,1)
    def onsite(dp):
        return np.array([np.mean(dp[:,4*s:4*s+4,4*s:4*s+4].imag,axis=0) for s in range(2)])
    assert np.max(abs(onsite(p0)))<1e-12
    random=np.random.default_rng(20261202).normal(size=18)
    random/=np.linalg.norm(random)
    rv,rl=unpack(random)
    random_state=MeanFieldState(U=state0.U,V=rv,lambdas=rl)
    dh=build_bloch_hamiltonian(pts,cell,params,random_state).numpy()-h0
    exact_dp=frechet(dh)
    gap=float(np.min(abs(values)))
    step=gap/(1000*float(np.max(np.linalg.norm(dh,ord=2,axis=(1,2)))))
    fd=[]
    for epsilon in (step,step/2,step/4):
        projections=[]
        for sign in (1,-1):
            e,z=np.linalg.eigh(h0+sign*epsilon*dh)
            projections.append((z*(2*(e<0))[:,None,:])@z.conj().transpose(0,2,1))
        measured=(projections[0]-projections[1])/(2*epsilon)
        error=float(np.max(abs(measured-exact_dp))/max(float(np.max(abs(exact_dp))),1e-30))
        fd.append({'step':epsilon,'relative_max_projector_derivative_error':error})
    assert fd[-1]['relative_max_projector_derivative_error']<1e-6
    assert fd[-1]['relative_max_projector_derivative_error']<fd[0]['relative_max_projector_derivative_error']
    pointwise_cross=[]
    matrix=np.zeros((18,18))
    for column in range(18):
        x=np.eye(18)[column]
        vi,li=unpack(x)
        state=MeanFieldState(U=state0.U,V=vi,lambdas=li)
        dh=build_bloch_hamiltonian(pts,cell,params,state).numpy()-h0
        dp=frechet(dh)
        pointwise_cross.append(float(np.max(abs(dp[:,:4,4:]))))
        matrix[:,column]=np.concatenate([pack(vi-onsite(dp)),gauge(vi)])
    singular_values=np.linalg.svd(matrix,compute_uv=False)
    assert singular_values[-1]>1e-3
    source=np.zeros((18,3))
    for axis in range(3):
        field=np.eye(3)[axis]
        dh=build_bloch_hamiltonian(pts,cell,ModelParameters(K=-kabs,h=tuple(field)),state0).numpy()-h0
        dp=frechet(dh)
        pointwise_cross.append(float(np.max(abs(dp[:,:4,4:]))))
        source[:12,axis]=-pack(onsite(dp))
    responses=np.linalg.solve(matrix,-source)
    residual=float(np.linalg.norm(matrix@responses+source))
    chi=np.zeros((3,3))
    multiplier=np.zeros((2,3,3))
    gauge_residual=0.
    for axis in range(3):
        dv,dl=unpack(responses[:,axis])
        chi[:,axis]=np.mean(dv[:,0,1:],axis=0)
        multiplier[:,:,axis]=dl
        gauge_residual=max(gauge_residual,float(np.max(abs(gauge(dv)))))
    expected=evaluate_discrete_mesh_analytic(nk,K=-kabs)
    chi_error=float(np.max(abs(chi-expected.chi_mf_pauli_per_site*np.eye(3))))
    lam_error=float(np.max(abs(multiplier-expected.r_lambda*np.eye(3)[None,:,:])))
    assert residual<1e-12 and gauge_residual<1e-12
    assert max(chi_error,lam_error,max(pointwise_cross))<1e-10
    return {'nk':nk,'K':-kabs,'variables':18,'Jacobian_singular_values':singular_values.tolist(),
            'background_fixed_point_max_error':background_error,
            'minimum_unperturbed_Bloch_abs_energy':gap,'projector_finite_difference_checks':fd,
            'Jacobian_condition_number':float(singular_values[0]/singular_values[-1]),
            'linear_system_residual':residual,'gauge_constraint_residual':gauge_residual,
            'pointwise_onsite_to_AB_projector_derivative_max':max(pointwise_cross),
            'response_tensor':chi.tolist(),'multiplier_response':multiplier.tolist(),
            'analytic_chi_per_site':expected.chi_mf_pauli_per_site,
            'analytic_multiplier_slope':expected.r_lambda,
            'chi_tensor_max_error':chi_error,'multiplier_tensor_max_error':lam_error}


if __name__=='__main__':
    print(json.dumps({'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
                      'method':'full onsite spectral-projector Frechet Jacobian; no reduced response equations used in the solve',
                      'cases':[audit(17,1.),audit(25,1.),audit(17,.7),audit(17,1.3)],
                      'numpy_version':np.__version__},indent=2))
