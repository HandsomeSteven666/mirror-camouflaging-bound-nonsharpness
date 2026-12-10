#!/usr/bin/env python3
"""Independent scalar checks for the strict-gap proof.

AI-assisted numerical/symbolic review, not a formal proof certificate.
No LP, billiard simulation, or numeric check is used to establish the theorem.
"""
import json
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.optimize import brentq


def eta_opt(theta, lam):
    if lam == 1:
        return max(0.0, np.pi / 2 - theta)
    t0 = np.pi - np.arcsin(lam)
    if theta <= 0:
        return np.pi / 2
    if theta >= t0:
        return 0.0
    lo = max(0.0, np.pi / 2 - theta)
    hi = (np.pi - theta) / 2
    return brentq(lambda e: np.sin(theta + 2 * e) - lam * np.cos(e), lo, hi, xtol=2e-14)


def kappa(theta, lam):
    if lam == 1:
        return float(np.cos(theta))
    e = eta_opt(theta, lam)
    return float(np.cos(theta + 2 * e) + 2 * lam * np.sin(e))


def run():
    lam_values = [0.01, 0.1, 0.25, 0.5, 0.8, 0.95, 0.999]
    scalar = []
    for lam in lam_values:
        max_below_grid = -np.inf
        max_grid_excess = 0.0
        for theta in np.linspace(1e-4, np.pi - 1e-4, 97):
            e = np.linspace(0.0, (np.pi - theta) / 2, 3001)
            dense_min = float(np.min(np.cos(theta + 2 * e) + 2 * lam * np.sin(e)))
            exact_candidate = kappa(theta, lam)
            max_below_grid = max(max_below_grid, exact_candidate - dense_min)
            max_grid_excess = max(max_grid_excess, dense_min - exact_candidate)
            assert exact_candidate <= dense_min + 3e-11
            assert exact_candidate <= np.cos(theta) + 3e-11
        y_grid = np.linspace(1e-3, np.pi / 2, 501)
        h = np.array([2 * kappa(y, lam) - kappa(0, lam) - kappa(2 * y, lam) for y in y_grid])
        assert float(h.min()) > 0.0
        t0 = np.pi - np.arcsin(lam)
        y_second = np.linspace(t0 / 2, np.pi / 2, 151)
        hp = np.array([2 * (np.sin(2 * y) - lam * np.cos(eta_opt(y, lam))) for y in y_second])
        assert np.all(np.diff(hp) < 2e-11)
        scalar.append({
            'Lambda': lam,
            'minimum_H_on_sample': float(h.min()),
            'H_at_pi_over_2': float(h[-1]),
            'max_candidate_minus_grid_minimum': float(max_below_grid),
            'max_grid_discretization_excess': float(max_grid_excess),
            'H_prime_decreasing_on_second_interval': True,
        })

    z, L = sp.symbols('z L', real=True)
    hsym = z - sp.asin(L * sp.sin(z)) / 2
    ratio_series = sp.series(sp.sin(hsym) / sp.sin(z), z, 0, 4).removeO().expand()
    coefficient = sp.factor(ratio_series.coeff(z, 2))
    expected = L * (4 - 2 * L - L**2) / 16
    assert sp.simplify(coefficient - expected) == 0
    assert sp.simplify(ratio_series.coeff(z, 0) - (1 - L / 2)) == 0

    x, u, v = sp.symbols('x u v', real=True)
    delta = sp.cos(2*x) + sp.cos(u+v) - sp.cos(x+v) - sp.cos(x+u)
    factored = -4*sp.cos((2*x+u+v)/2)*sp.sin((x-u)/2)*sp.sin((x-v)/2)
    factor_difference = sp.trigsimp(delta - factored, method='fu')
    assert factor_difference == 0

    ph = sp.symbols('ph', real=True)
    E2 = sp.integrate(sp.sin(ph)**2 * sp.cos(ph)**2, (ph, 0, sp.pi/2))
    E3 = sp.integrate(2*sp.sin(ph)**3 * sp.cos(ph)**2, (ph, 0, sp.pi/2))
    K2 = sp.simplify(2 / ((2/sp.pi)*E2))
    K3 = sp.simplify(2 / (sp.Rational(3,4)*E3))
    assert E2 == sp.pi/16 and E3 == sp.Rational(4,15)
    assert K2 == 16 and K3 == 10

    capacity = []
    q = np.pi/4
    eps = 1e-4
    for dim in [2,3,4,10]:
        sig = lambda angle: np.sin(angle)**(dim-1)
        high = sig(q+eps)-sig(q)
        low = sig(q)-sig(q-eps/3)
        ratio = high/low
        assert ratio > 2.9
        capacity.append({'d':dim,'epsilon':eps,'high_interval_mass_over_available_low_mass':float(ratio)})

    report = {
        'status':'passed',
        'type':'AI-assisted independent scalar verification; not a formal certificate',
        'geometric_claim_not_tested_by_simulation':True,
        'scalar_samples':scalar,
        'symbolic':{
            'ratio_constant':str(sp.simplify(ratio_series.coeff(z,0))),
            'ratio_quadratic_coefficient':str(coefficient),
            'cosine_two_cycle_factorization_difference':str(factor_difference),
            'E2':str(E2),'E3':str(E3),'K2':str(K2),'K3':str(K3),
        },
        'Lambda_1_capacity_checks':capacity,
    }
    dest = Path(__file__).with_name('verification_results.json')
    dest.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))

if __name__ == '__main__':
    run()
