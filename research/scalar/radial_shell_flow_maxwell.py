"""Massless spatially flowed magnetic energy, in units of the physical step ell."""

import json
import math

import numpy as np
from scipy.integrate import quad


def finite_circle(length, tau, cutoff):
    counts = np.arange(-cutoff,cutoff+1)**2
    squares, mult = np.unique((counts[:,None,None]+counts[None,:,None]+counts[None,None,:]),
                              return_counts=True)
    k = 2*np.pi*np.sqrt(squares[1:])/length
    weight = mult[1:]*k*k*np.exp(-4*tau*k*k)/(4*length**3)
    vacuum, thermal = [], []
    for t in range(length+1):
        vacuum.append(np.dot(weight,np.exp(-2*k*t)))
        prop = (np.exp(-k*t)+np.exp(-k*(length-t)))/(-np.expm1(-k*length))
        thermal.append(np.dot(weight, prop**2))
    thermal = np.array(thermal)
    diff = np.roll(thermal,1)+np.roll(thermal,-1)-2*thermal
    def cosh_mass(curve, n):
        return math.acosh((curve[n-1]+curve[n+1])/(2*curve[n]))
    moments = []
    for n in range(2,length//2+1):
        m = cosh_mass(diff,n)
        assert m >= 4*math.pi/length - 1e-10
        moments.append({"time_over_ell":n, "vacuum_fwd_mass_times_ell":math.log(vacuum[n]/vacuum[n+1]),
                        "thermal_raw_cosh_mass_times_ell":cosh_mass(thermal,n),
                        "thermal_diff_cosh_mass_times_ell":m})
    return {"length_over_ell":length, "flow_time_over_ell2":tau,
            "magnetic_threshold_times_ell":4*math.pi/length,
            "C0_over_V_times_ell5_one_color":thermal[0], "moments":moments}


def massless_large_time(t, tau):
    # The substitution z=2kt avoids near-zero quadrature bias at large t.
    def moment(power):
        return quad(lambda z: z**power*math.exp(-z-tau*(z/t)**2),0,np.inf,epsabs=1e-12)[0]
    return moment(5)/moment(4)


if __name__ == "__main__":
    circles = []
    for length in (12,16):
        for tau in (.125,.5):
            low = finite_circle(length,tau,24)
            high = finite_circle(length,tau,36)
            diffs = [abs(low["C0_over_V_times_ell5_one_color"]-high["C0_over_V_times_ell5_one_color"])]
            for a,b in zip(low["moments"],high["moments"],strict=True):
                diffs.extend(abs(a[k]-b[k]) for k in a)
            assert max(diffs) < 3e-12
            high["max_cutoff_change"] = max(diffs)
            circles.append(high)
    print(json.dumps({"circles":circles,
                      "infinite_volume_t_times_mass_at_tau_1":
                          {str(t):massless_large_time(t,1) for t in (5,20,100,1000)}},indent=2))
