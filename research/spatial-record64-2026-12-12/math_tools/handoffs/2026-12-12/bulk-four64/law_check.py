"""Independent checks of small-loop variances, shifts, and prefix tests."""
import numpy as np


def currents(size=18):
    phi = (np.arange(size)+.5)*(2*np.pi/size)
    freq = np.stack(np.meshgrid(*([phi]*4), indexing="ij"), -1).reshape(-1, 4)
    unit = np.exp(1j*freq)
    d = unit-1
    k = np.abs(d)**2
    denom = np.sum(k, axis=-1)
    face = np.zeros_like(d)
    face[:, 0] = -d[:, 1].conj()
    face[:, 1] = d[:, 0].conj()
    rect = (1+unit[:, :1].conj())*face
    def cost(c):
        longitudinal = np.sum(d.conj()*c, axis=-1)
        assert np.max(abs(longitudinal)) < 2.e-14
        return np.mean(np.sum(abs(c)**2, axis=-1)/denom-abs(longitudinal/denom)**2)
    x, y = cost(face), cost(rect)
    prod = k[:, 0]*k[:, 1]
    assert abs(x-.5) < 1.e-13 and abs(y-2*np.mean(prod/denom)) < 1.e-13
    assert abs(np.mean(prod*denom)-40.) < 1.e-12
    assert y > .8 and x/4 < 2./15 < y/6
    print("single face and double rectangle", x, y, "per edge", x/4, y/6)
    return x, y


def shift():
    x, y = currents()
    tau = np.array([1., 2.])
    def transform(v, h):
        return np.exp(-tau*h/(1+2*tau*v))/(1+2*tau*v)**1.5
    roots, weights = np.polynomial.hermite.hermgauss(100)
    def integrate(v, h):
        answer = 1.
        for mean in (0., 0., np.sqrt(h)):
            r = mean+np.sqrt(2*v)*roots
            answer = answer*(np.exp(-tau[:, None]*r[None, :]**2) @ weights)/np.sqrt(np.pi)
        return answer
    gaps = []
    for v, w in ((x, 0.), (x, .25), (y, 6*x/4)):
        target = transform(v, 0.)
        needed = 1.5*(1+2*tau*w)/tau*np.log((1+2*tau*v)/(1+2*tau*w))
        assert needed[0] > needed[1] > 0
        pred = integrate(w, needed[0])
        assert np.max(abs(pred-transform(w, needed[0]))) < 1.e-13
        assert abs(pred[0]-target[0]) < 1.e-13
        gaps.append(abs(pred[1]-target[1]))
    assert min(gaps) > 1.e-6
    # Tuning the noise to match a square forces the rectangle mismatch.
    assert abs(transform(4/8., 0.)[1]-transform(x, 0.)[1]) < 1.e-13
    print("second moment defects after fitting the first", gaps)


def conditional():
    # Three hidden biases. Under the comparison product law the marginal
    # distribution agrees exactly and thus a single query never detects it.
    prior = np.array([.19, .33, .48])
    laws = np.array([[.68, .15, .17], [.08, .74, .18], [.13, .02, .85]])
    outcomes = np.array([.05, .55, .93])
    y = np.stack((outcomes, outcomes**2), axis=1)
    d = laws @ y
    marginal = prior @ laws
    z = marginal @ y
    assert np.min(np.linalg.norm(d-z, axis=1)) > .05
    p = prior[None, :]
    q = np.ones(1)
    info, squared, pos, neg, reward = 0., 0., 0., 0., 0.
    for j in range(9):
        # p stores joint masses of the past and original source.
        mass = p.sum(axis=1, keepdims=True)
        posterior = p/mass
        forecast = posterior @ laws
        center = forecast @ y
        discrepancy = d[None, :, :]-center[:, None, :]
        squared += np.sum(p*np.sum(discrepancy**2, axis=2))
        costs = (laws[None, :, :]*np.log(laws[None, :, :]/forecast[:, None, :])).sum(-1)
        info += np.sum(p*costs)
        weight = center-z
        scores = weight @ (y-z).T
        pos += np.sum(mass*forecast*scores)
        neg += np.sum(q[:, None]*marginal*scores)
        reward += np.sum(mass*weight**2)
        p = (p[:, None, :]*laws.T[None, :, :]).reshape(-1, 3)
        q = (q[:, None]*marginal).reshape(-1)
    joint_info = np.sum(p*np.log((p/p.sum(axis=1, keepdims=True))/prior))
    assert np.max(abs(p.sum(axis=0)-prior)) < 3.e-14
    assert abs(info-joint_info) < 1.e-13
    assert squared <= info and info <= -prior @ np.log(prior)
    assert abs(pos-reward) < 1.e-13 and abs(neg) < 1.e-13 and pos > .1
    print("prefix MSE, information and score under both laws", squared, info, pos, neg)


def main():
    shift()
    conditional()


if __name__ == "__main__":
    main()
