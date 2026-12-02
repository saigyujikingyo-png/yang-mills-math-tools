"""Exact-model tree proposal for an eight-arm Wilson star, with an independent one-cycle check."""
from itertools import combinations
import json
from math import exp, pi, sin, sinh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import ive
from scipy.stats import vonmises_fisher


EDGES = tuple((a,b) for a,b in combinations(range(8),2) if a//2!=b//2)
IDENTITY = np.array([1.,0.,0.,0.])
CONJ = np.array([1.,-1.,-1.,-1.])


def multiply(x,y):
    scalar=x[...,:1]*y[...,:1]-(x[...,1:]*y[...,1:]).sum(-1,keepdims=True)
    vector=x[...,:1]*y[...,1:]+y[...,:1]*x[...,1:]+np.cross(x[...,1:],y[...,1:])
    return np.concatenate((scalar,vector),axis=-1)


def orient(edge,a,b):
    return edge[a,b] if a<b else edge[b,a]*CONJ


def radial_mean(r):
    return float(ive(2,r)/ive(1,r)) if r else 0.


def draws(field,count,rng):
    r=np.linalg.norm(field)
    if r==0:
        x=rng.normal(size=(count,4))
        return x/np.linalg.norm(x,axis=1,keepdims=True)
    return vonmises_fisher(field/r,r).rvs(size=count,random_state=rng).reshape(count,4)


class WilsonStar:
    """Fields are oriented a<b. A positive exponent is Y_ab dot (g_a inverse(g_b))."""
    def __init__(self,fields):
        if not set(fields)<=set(EDGES):
            raise ValueError('an interaction must join two different axes')
        self.fields={e:np.asarray(fields.get(e,np.zeros(4)),dtype=float) for e in EDGES}
        if any(y.shape!=(4,) or not np.all(np.isfinite(y)) for y in self.fields.values()):
            raise ValueError('expected a finite four-vector for every field')
        ordered=sorted(EDGES,key=lambda e:-np.linalg.norm(self.fields[e]))
        component=list(range(8))
        self.neighbors=[[] for _ in range(8)]
        self.chords=[]
        for a,b in ordered:
            if component[a]==component[b]:
                if np.any(self.fields[a,b]): self.chords.append((a,b))
            else:
                old,new=component[b],component[a]
                component=[new if k==old else k for k in component]
                self.neighbors[a].append(b)
                self.neighbors[b].append(a)
        self.order=[]
        def visit(a,parent):
            for b in self.neighbors[a]:
                if b!=parent:
                    self.order.append((a,b))
                    visit(b,a)
        visit(0,-1)
        assert len(self.order)==7
        self.R=sum(float(np.linalg.norm(self.fields[e])) for e in self.chords)

    def propose(self,count,rng):
        if count<1: raise ValueError('positive proposal count required')
        arms=np.empty((count,8,4))
        arms[:,0]=draws(np.zeros(4),count,rng)
        for parent,child in self.order:
            relative=draws(orient(self.fields,child,parent),count,rng)
            arms[:,child]=multiply(relative,arms[:,parent])
        log_accept=np.zeros(count)
        for a,b in self.chords:
            y=self.fields[a,b]
            relative=multiply(arms[:,a],arms[:,b]*CONJ)
            log_accept+=relative@y-np.linalg.norm(y)
        return arms,log_accept

    def sample(self,rng):
        """Repeat locally, so no product of acceptance probabilities across different stars."""
        proposals=0
        while True:
            arms,log_accept=self.propose(1,rng)
            proposals+=1
            if -rng.exponential()<=log_accept[0]:
                return arms[0],proposals

    def residual_mean(self):
        # Compute every chord's mean under the tree. Multiplication is in path order.
        def path_mean(a,b,previous):
            if a==b: return IDENTITY
            for c in self.neighbors[a]:
                if c!=previous:
                    rest=path_mean(c,b,a)
                    if rest is not None:
                        field=orient(self.fields,a,c)
                        r=np.linalg.norm(field)
                        mean=field*(radial_mean(r)/r) if r else np.zeros(4)
                        return multiply(mean,rest)
            return None
        return float(sum(np.dot(self.fields[a,b],path_mean(a,b,-1)) for a,b in self.chords))


def cycle_integral(a,b,c,alignment):
    """Integrate two tree relatives and the remaining chord, analytically reducing to one coordinate."""
    def z(r): return 2*ive(1,r)*exp(r)/r if r else 1.
    def integrand(theta,derivative):
        t=np.cos(theta)
        perp=a*sqrt(max(0.,1-alignment**2))*sin(theta)
        polar=sinh(perp)/perp if perp else 1.
        r=sqrt(max(0.,b*b+c*c+2*b*c*t))
        scalar=radial_mean(r)*(c+b*t)/r if r else 0.
        weight=2/pi*sin(theta)**2*exp(a*alignment*t)*polar*z(r)
        return weight*(scalar if derivative else 1.)
    norm=quad(integrand,0,pi,args=(False,),epsabs=1e-13)[0]
    moment=quad(integrand,0,pi,args=(True,),epsabs=1e-13)[0]/norm
    return exp(-c)*norm/(z(a)*z(b)),moment


def check():
    seed=91843925
    rng=np.random.default_rng(seed)
    forest=WilsonStar({(0,2):2*np.array([0.,1.,0.,0.])})
    assert not forest.chords and forest.sample(rng)[1]==1
    a,b,c=2.,1.5,.75
    i,j=np.eye(4)[1:3]
    # i*j=k; projection on the chord's unit direction is -3/5.
    chord=np.array([.8,0.,0.,-.6]); align=float(multiply(i,j)@chord)
    graph=WilsonStar({(0,2):a*i,(2,4):b*j,(0,4):c*chord})
    assert graph.chords==[(0,4)] and abs(graph.residual_mean()-c*align*radial_mean(a)*radial_mean(b))<1e-14
    exact,mean=cycle_integral(a,b,c,align)
    lower=exp(graph.residual_mean()-graph.R)
    assert exp(-2*graph.R)<=lower<=exact<=1
    # Independently check the accepted distribution against the differentiated partition function.
    count=32768
    arms,log_accept=graph.propose(count,rng)
    accepted=-rng.exponential(size=count)<=log_accept
    samples=multiply(arms[accepted,0],arms[accepted,4]*CONJ)@chord
    acceptance=float(accepted.mean()); se=sqrt(exact*(1-exact)/count)
    score=float(samples.mean()); score_se=float(samples.std(ddof=1)/sqrt(len(samples)))
    assert abs(acceptance-exact)<6*se and abs(score-mean)<6*score_se
    return {'forest_acceptance_exact':1,'forest_full_conditional_fraction':1,'star_arms':8,'edges':len(EDGES),
            'triangle_alignment':align,'triangle_residual_strength':graph.R,
            'triangle_jensen_acceptance_lower':lower,'triangle_integral_acceptance':exact,
            'triangle_expected_proposals':1/exact,'triangle_integral_chord_mean':mean,
            'sample_seed':seed,'proposals':count,'empirical_acceptance':acceptance,
            'empirical_chord_mean':score,'empirical_chord_se':score_se}


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
