import sys
import os
import numpy as np

# Make sure we can import from src
sys.path.insert(0, os.path.abspath('src'))

from cellcircuit.core.params import AdlerParams, sample_plausible_SS_parameters
from cellcircuit.lsp.pair import SSCircuit
from cellcircuit.topologies import SSEnumerator
from cellcircuit.lsp.catalog import CATALOG

def solve_nullclines(params: AdlerParams):
    """
    Solves for the analytical fixed point of the SS circuit when K1 = K2 = inf.
    """
    # SS circuit equations:
    # dx1/dt = x1 * (lam1 * c21/(1+c21) - delta1)
    # dx2/dt = mu * x2 * (lam2 * c12/(1+c12) - delta2)
    # where delta1 = delta2 = 1.0
    
    delta1 = 1.0
    delta2 = 1.0
    lam1 = params.lam1
    lam2 = params.lam2
    
    if lam1 <= delta1 or lam2 <= delta2:
        return None  # No interior fixed point possible
        
    c21_star = delta1 / (lam1 - delta1)
    c12_star = delta2 / (lam2 - delta2)
    
    # We need to find x1, x2 that produce c12_star and c21_star
    # R1 = c21_star * (1 + c21_star + alpha21 * x1) / (1 + c21_star)
    # also R1 = x2 * F_w(c12_star) + beta11 * x1
    
    # R2 = c12_star * (1 + c12_star + alpha12 * x2) / (1 + c12_star)
    # also R2 = beta12 * x1 * F_t(c21_star) + beta22 * x2
    
    from cellcircuit.core.qss import feedback_factor
    Fw = feedback_factor(c12_star, params.omega)
    Ft = feedback_factor(c21_star, params.theta)
    
    # Let's write this as a linear system A * [x1, x2]^T = B
    # Equation 1 (from R1):
    # c21_star * (1 + c21_star + alpha21 * x1) / (1 + c21_star) = x2 * Fw + beta11 * x1
    # x1 * ( c21_star * alpha21 / (1 + c21_star) - beta11 ) - x2 * Fw = - c21_star
    
    # Equation 2 (from R2):
    # c12_star * (1 + c12_star + alpha12 * x2) / (1 + c12_star) = beta12 * x1 * Ft + beta22 * x2
    # - x1 * beta12 * Ft + x2 * ( c12_star * alpha12 / (1 + c12_star) - beta22 ) = - c12_star
    
    A11 = c21_star * params.alpha21 / (1 + c21_star) - params.beta11
    A12 = -Fw
    B1 = -c21_star
    
    A21 = -params.beta12 * Ft
    A22 = c12_star * params.alpha12 / (1 + c12_star) - params.beta22
    B2 = -c12_star
    
    det = A11 * A22 - A12 * A21
    if abs(det) < 1e-12:
        return None
        
    x1 = (B1 * A22 - B2 * A12) / det
    x2 = (A11 * B2 - A21 * B1) / det
    
    return x1, x2

enumerator = SSEnumerator()
topology = "w+1_t0_a121_a210_b110_b220"
spec = enumerator.name_to_spec(topology)
print(f"Topology: {topology}")

np.random.seed(42)
for i in range(5):
    params = sample_plausible_SS_parameters(spec.params)
    fp = solve_nullclines(params)
    if fp:
        print(f"Sample {i}: x1 = {fp[0]:.3f}, x2 = {fp[1]:.3f}")
    else:
        print(f"Sample {i}: No analytical FP")

