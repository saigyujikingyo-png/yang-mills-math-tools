#!/usr/bin/env python3
"""Optional reproducible floating proposal; not part of interval acceptance.

The resulting JSON coefficients are exact rational trial data. The certificate
does not require these floats to approximate any particular unknown vector.
"""
from fractions import Fraction
import json, math, pathlib
from theta_numeric import Theta

folder=pathlib.Path(__file__).parent
description=('Explicit rational seed obtained by rounding coefficients of the positive '
  'three-Wilson-loop dressing; floating generation, exact rational acceptance. '
  'tau=2/sqrt(45), upsilon=(2/sqrt(21)-2/sqrt(45))/2.')
for beta,R in [(4,6),(8,8),(16,12)]:
    model=Theta(beta,R)
    v,_=model.loop_trial(2/math.sqrt(45),(2/math.sqrt(21)-2/math.sqrt(45))/2)
    denominator=1<<40
    data={'beta':beta,'R':R,'labels':model.labels.tolist(),
          'coefficients':[str(Fraction(round(float(x)*denominator),denominator)) for x in v],
          'description':description}
    name=f'trial_beta{beta}_R{R}.json'
    (folder/name).write_text(json.dumps(data,indent=2)+'\n')
    print(name)
