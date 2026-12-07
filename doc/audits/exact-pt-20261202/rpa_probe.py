"""Compare RPA zero-momentum output with full fixed-point linear response."""

import json
import numpy as np

from full_response_reference import full_response
from kitaev_mf.domain.lattice import make_honeycomb_2site,make_honeycomb_4site_rectangular,make_honeycomb_supercell
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.phase_stability import compute_rpa_susceptibility_at_q,classify_instability_wavevector
from kitaev_mf.services.solver import solve_self_consistent_mean_field
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian


def audit(nk):
    cell=make_honeycomb_2site()
    points=cell.make_k_grid(nk,nk)
    v=float(np.mean(abs(1+np.exp(2j*np.pi*points[:,0])+np.exp(2j*np.pi*points[:,1])))/3)
    state=MeanFieldState.from_pure_kitaev(cell,1.,-v)
    params=ModelParameters(K=-1.)
    pattern=np.tile(np.array([1.,1.,1.])/np.sqrt(3),(2,1))
    reference=full_response(cell,params,state,points,pattern)
    cases=[]
    for fock in (False,True):
        result=compute_rpa_susceptibility_at_q((0.,0.),params,state,k_grid_shape=(nk,nk),include_fock=fock)
        c=result.chi_rpa_spin
        tensor=(c[:3,:3]+c[:3,3:]+c[3:,:3]+c[3:,3:])/2
        direction=pattern[0]
        value=float((direction@tensor@direction).real)
        cases.append({'include_fock':fock,'response_per_site':value,
                      'difference_from_full_reference':abs(value-reference['directional_response_per_site']),
                      'minimum_fluctuation_eigenvalue':result.fluctuation_hessian_min_eig,
                      'declared_locally_stable':result.is_locally_stable})
    assert all(r['difference_from_full_reference']<1e-9 for r in cases)
    return {'nk':nk,'full_fixed_point_reference':reference,'RPA_cases':cases}


def folded_m_audit():
    cell=make_honeycomb_4site_rectangular()
    primitive=make_honeycomb_2site()
    params=ModelParameters(K=-1.,J=.05,Gamma=.1,h=(.06,.04,.05))
    cfg=SolverConfig(k_grid_shape=(8,8),max_iterations=200,tol_correlator=1e-12,
                     tol_gauge=1e-12,method='diis')
    initial=MeanFieldState.from_pure_kitaev(cell,1.,-.52)
    state,metrics=solve_self_consistent_mean_field(cell,params,initial,cfg)
    if not metrics.converged:
        return {'status':'base_solver_rejected','final_gauge':metrics.final_gauge_residual}
    points=cell.make_k_grid(8,8)
    pattern=np.zeros((4,3)); pattern[:,2]=[1,1,-1,-1]
    reference=full_response(cell,params,state,points,pattern)
    u=np.array([np.mean([state.U[k] for k,b in enumerate(cell.bonds) if b.bond_type==pb.bond_type],axis=0)
                for pb in primitive.bonds])
    v=np.array([np.mean(state.V[[0,2]],axis=0),np.mean(state.V[[1,3]],axis=0)])
    lam=np.array([np.mean(state.lambdas[[0,2]],axis=0),np.mean(state.lambdas[[1,3]],axis=0)])
    state2=MeanFieldState(u,v,lam)
    b1,b2=primitive.reciprocal_vectors
    half=(np.linalg.solve(np.column_stack([b1,b2]),cell.fractional_to_cartesian_k(points).T).T)%1
    all_points=np.vstack([half,(half+np.array([.5,.5]))%1])
    e2,z2=np.linalg.eigh(build_bloch_hamiltonian(all_points,primitive,params,state2).numpy())
    e4=np.linalg.eigvalsh(build_bloch_hamiltonian(points,cell,params,state).numpy())
    folded=np.sort(np.concatenate([e2[:len(points)],e2[len(points):]],axis=1),axis=1)
    fold_error=float(np.max(abs(folded-e4)))
    assert fold_error<1e-9
    cases=[]
    for fock in (False,True):
        result=compute_rpa_susceptibility_at_q((.5,.5),params,state2,include_fock=fock,
                                               _cached_base=(all_points,e2,z2))
        c=result.chi_rpa_spin
        value=float((c[2,2]+c[2,5]+c[5,2]+c[5,5]).real/2)
        cases.append({'include_fock':fock,'response_per_site':value,
                      'difference_from_full_reference':abs(value-reference['directional_response_per_site']),
                      'minimum_fluctuation_eigenvalue':result.fluctuation_hessian_min_eig})
    assert cases[1]['difference_from_full_reference']<1e-9
    assert cases[0]['difference_from_full_reference']>1e-4
    assert reference['bond_response_norm']>1e-3
    return {'status':'computed','model':{'K':-1.,'J':.05,'Gamma':.1,'h':[.06,.04,.05]},
            'folded_mesh':[8,8],'primitive_q':[.5,.5],
            'folded_spectrum_max_error':fold_error,'full_fixed_point_reference':reference,'RPA_cases':cases}


if __name__=='__main__':
    label,recommendation=classify_instability_wavevector(np.array([1/3,2/3]))
    print(json.dumps({'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
                      'cases':[audit(10),audit(17)],'finite_field_folded_M':folded_m_audit(),
                      'K_cell_recommendation':{'class':label,'recommendation':recommendation,
                                                'actual_factory_sites':make_honeycomb_supercell(3,3).num_sublattices}},indent=2))
