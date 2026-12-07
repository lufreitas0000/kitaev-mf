"""Direct two-angle random-walk quadrature, independent of the elliptic-DOS code."""

import json
import numpy as np
import mpmath as mp

from kitaev_mf.services.auxiliary_gap_analytic import compute_auxiliary_kkt_continuum


def direct_rule(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    t, wt = (nodes+1)/2, weights/2
    # Rotational invariance reduces three random unit steps to 1+r exp(i theta),
    # with r=2 cos(u), u in [0,pi/2], theta in [0,pi]. The zero-length cusp is
    # u=pi/3, theta=pi. Split there and square the distances from that corner.
    rules=[]
    for sign, extent in ((-1,np.pi/3),(1,np.pi/6)):
        u=np.pi/3+sign*extent*t[:,None]**2
        r=2*np.cos(u)
        distance=np.sqrt((r-1)**2+4*r*np.sin(np.pi*t[None,:]**2/2)**2)
        jacobian=(2*extent*t[:,None])*(2*np.pi*t[None,:])
        measure=(2/np.pi**2)*wt[:,None]*wt[None,:]*jacobian
        rules.append((distance,measure))
    norm=sum(float(np.sum(m)) for _,m in rules)
    w3=sum(float(np.sum(x*m)) for x,m in rules)
    v=w3/3
    i0=sum(float(np.sum(m/(x+v))) for x,m in rules)
    bubble=sum(float(np.sum(m*(1+x/3)/(2*(x+v)))) for x,m in rules)
    denominator=1+2*(2*v-1)*bubble
    chi=2*bubble/denominator
    lam=4*v*chi
    cubic=16*bubble/(v*denominator**3)
    return {'order':order,'normalization':norm,'W3':w3,'I0':i0,
            'bubble':bubble,'chi':chi,'lambda_norm_over_h':np.sqrt(2)*lam,
            'cubic_coefficient':cubic}


def audit():
    mp.mp.dps=80
    g=mp.gamma(mp.mpf(1)/3)
    c2=mp.root(2,3)
    gamma_value=3*c2*g**6/(16*mp.pi**4)+32*mp.pi**2/(c2*g**6)
    cases=[direct_rule(order) for order in (32,64,128,256,512)]
    candidate=compute_auxiliary_kkt_continuum()
    latest=cases[-1]
    comparisons={'W3':abs(latest['W3']-float(gamma_value)),
                 'I0':abs(latest['I0']-candidate.i0_resolvent),
                 'chi':abs(latest['chi']-candidate.chi_mf_pauli_per_site),
                 'lambda_norm_over_h':abs(latest['lambda_norm_over_h']-candidate.norm_lambda_over_h_2site),
                 'cubic_coefficient':abs(latest['cubic_coefficient']-candidate.c_mf_canonical_111)}
    assert abs(latest['normalization']-1)<1e-12
    assert max(comparisons.values())<1e-10
    return {'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
            'W3_gamma_80_digit_evaluation':mp.nstr(gamma_value,75),
            'direct_two_angle_quadrature':cases,'candidate_comparison_errors':comparisons,
            'conditional_scope':'quadrature checks the stated integral kernels and algebra; it does not independently derive the mean-field linearization',
            'numpy_version':np.__version__}


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
