# 两张远片的匹配与第 265 阶段的净损失

2026 年 12 月 3 日，发散线。普通各向同性四维 \(SU(2)\) Wilson，\(\beta=2.299188\)，\(12^3\times6\)，相隔三步的两张空间片。沿用[平移轨道的三角形条件](../axis-orbit/PROOF.md)中的 \(G\) 与 \((\alpha,c)=(0.329,0.03158)\)。这里 \(G\) 由三轴各平移两格生成。

**结论。** 先按两张远片的相对方向配对，再算条件 Hellinger 平方，可以直接上估 \(r-\alpha q\)。只要配对核满足下面的算子不等式，原来 24 根的三角二次和精确余项都可逐根乘同一个非负数。无需拼接别处的平移得分工作事件。最有利的对称三符号权仍达不到本批的工作门槛。这个排除结论针对指定符号、指定统计读法和这批样本。真实热损失在门槛哪一侧仍未知。

## 1　有限格恒等式和充分条件

在[普通两片联合律](../../../../scalar/mixed_paired_spatial_affinity.md) \(J=\psi^2\)、\(\psi=T^3/\sqrt{Z(6)}\) 下，记远片 \(X\) 的边缘为 \(\rho\)，近片 \(Y\) 的条件密度为 \(p_X\)。把
\[
 f(X,Y)=\sqrt{p_X(Y)}
\]
视为 \(L^2(\rho\otimes dY)\) 中的单位向量。以下投影都在 \(X\) 上作用，\(P_0\) 为对 \(\rho\) 求平均，\(\Pi\) 为 \(G\) 平均。乘上 \(\sqrt{d\rho/dX}\) 把 \(f\) 送到 \(\psi\) 并保持平移分解。由核对称，
\[
 q=\|(I-\Pi)f\|^2,\quad
 v=\|(I-P_0)f\|^2,\quad
 r=1-\|\psi\|_{\rm op}^2\le v .
\]
末式用单位试向量 \(\sqrt{d\rho/dX}\) 代入 \(\psi\) 的算子范数。\(q\) 与原稿在 \(Y\) 上读到的量相同。

取对称非负密度 \(K(X,X')\)，相对于 \(\rho(dX')\) 每行之和为 1，并用同一字母表示积分算子。只需
\[
                  K-P_0\ \preceq\ \alpha(I-\Pi).                 \tag{1}
\]
这里的序是自伴算子的二次型序。令 \(X,X'\) 最初独立同律 \(\rho\)，则
\[
\begin{aligned}
 r-\alpha q&\le v-\alpha q\\
 &\le \langle f,(I-K)f\rangle
     =E_{\rho^2} K(X,X') H^2(p_X,p_{X'})\\
 &\le C_K:=\sum_i E_{(X,\eta)\sim J,\, X'\sim\rho}
             K(X,X')h_i(X,X',\eta).                             \tag{2}
\end{aligned}
\]
这里 \(H^2=1-\int\sqrt{p_Xp_{X'}}\)，\(\eta=Y_{<i}\)，\(h_i\) 是给定同一前缀后第 \(i\) 块的条件 Hellinger 平方。最后一步把每一前缀密度 \(a=p_X(\eta),b=p_{X'}(\eta)\) 的几何权 \(\sqrt{ab}\) 上控成 \((a+b)/2\)，再用远片交换对称。此处必须有 \(K\ge0\)。先读生成树再均匀抽一条弦，弦数 \(N_b=3457\)。一旦 \(C_K\le c\)，原三角形
\[
 (1-c)x+6(1-\alpha-c)y\le c,\qquad
 x=\frac{r-q}{1-r},\quad y=\frac{q}{6(1-r)}
\]
直接成立。单弦预算是 \(c/N_b=9.1350882268\times10^{-6}\)。

## 2　原场上可以精确配出的核

在 \(X\) 上取与第 \(j\) 轴垂直的空间基面半迹场，沿该轴的第一离散 Fourier 系数记作 \(F_j\)。取 \(\sigma_j=\operatorname{sgn}\Re F_j\)。这三个量规范不变。沿第 \(j\) 轴平移六格只翻第 \(j\) 个符号，且该移动属于 \(G\)。零点可忽略，因为实部是非恒零实解析函数，有限格 Wilson 边缘对 Haar 绝对连续。非恒零也可由一条平行于基面的非单位边放在第 \(j\) 坐标零处看出。于是三符号联合均匀，七个非平凡乘积 \(\chi_S=\prod_{j\in S}\sigma_j\) 正交归一且 \(\Pi\chi_S=0\)。

令 \(\ell\) 为两张远片符号不同的轴数，\(K=\kappa_\ell\)。所有满足下式的核都能用于 (2)
\[
\begin{gathered}
 \kappa\ge0,\qquad \pi\cdot\kappa=1,\qquad \pi=(1,3,3,1)/8,\\
 \begin{pmatrix}\lambda_1\\\lambda_2\\\lambda_3\end{pmatrix}
 =\frac18\begin{pmatrix}1&1&-1&-1\\1&-1&-1&1\\1&-3&3&-1\end{pmatrix}
 \begin{pmatrix}\kappa_0\\\kappa_1\\\kappa_2\\\kappa_3\end{pmatrix}
 \le \alpha\mathbf1.                                             \tag{3}
\end{gathered}
\]
对每个 \(|S|=j\)，\(\chi_S\) 的本征值为 \(\lambda_j\)。常数及七个乘积之外算子为零。这给出 (1)，也说明没有必要对 \(\lambda_j\) 的绝对值设上限。

在整张近片上，最能压低式 (2) 中间项的是所有 \(\lambda_j=\alpha\) 的取法
\[
 K_{\rm match}=1-\alpha+8\alpha\,1_{\ell=0},\qquad
 E K_{\rm match}H^2=v-\alpha q_\sigma,\quad
 q_\sigma=\sum_{S\ne\varnothing}\|E_\rho[\chi_S f]\|_{L^2(dY)}^2\le q .      \tag{4}
\]
只要有一个符号乘积的振幅投影非零，整片损失便严格下降。前缀算术上界还要另核。写
\[
 D(X,X')=\tfrac12\sum_i\int(\sqrt a-\sqrt b)^2 h_i\,d\eta\ge0,\qquad C=C_1,
\]
就有
\[
 C_{\rm match}-C=-\alpha q_\sigma+
                \alpha E[(8\,1_{\ell=0}-1)D]
                \le \alpha[7(C-v)-q_\sigma].                       \tag{5}
\]
因此 \(q_\sigma>7(C-v)\) 是保证前缀总账也改善的一条充分条件。旧源没有前缀几何似然，未给这条条件填数。

**新抽样的做法。** 先抽两条独立普通圆，再独立抽目标相对符号 \(\delta\in\{\pm1\}^3\)，每个向量概率 \(\kappa_{\#\{-1\}}/8\)。把第二条圆的整个场沿适当坐标平移六格，使 \(\sigma_j(X)\sigma_j(X')=\delta_j\)。这八个半周期平移在每条第二圆的轨道上恰好遍历八个符号向量，故新联合律严格是 \(K\) 乘原双圆律。之后才抽弦和生成条件库。这样可省去旧样本重加权造成的振幅波动。已有交叉条件库一般不能随第二圆单独平移，故下面只给旧根加权。对式 (4)，独立抽样时 \(E K_{\rm match}^2=1+7\alpha^2\)，在条件噪声同方差时这是重加权使该噪声方差放大的倍数。

另一个合法核是 \(\prod_j(1+\alpha\sigma_j\sigma'_j)\)。也可用相位 \(\xi_j=F_j/|F_j|\) 取 \(\prod_j(1+2\alpha\Re(\xi_j\overline{\xi'_j}))\)。后一核要求 \(\alpha\le1/2\)。相位单项式 \(\xi^k\)，\(k_j\in\{-1,0,1\}\)，对应 \(G=(\mathbb Z/6)^3\) 上互异的特征标，故正交归一，非常数项系数都是 \(\alpha^{|\operatorname{supp}k|}\)。下节对整类 (3) 的排除不覆盖相位核。

## 3　同一 24 根的复算和整类反向核查

使用[第 265 阶段两张逐根表](../../../../scalar/mixed_paired_spatial_resumed_checkpoint.md)、[旧 1 新 2 的分工](../../../../scalar/mixed_paired_spatial_resumed_design.md)、[四分子精确余项](../../../../scalar/mixed_paired_spatial_resumed_remainder_design.md)和[原始四片锚](../../../../scalar/mixed_paired_fixed_anchor_probe.md)。每个根只用两条圆 \(t=1\) 的两张 \(X\) 构造核。对同一根的两个 \(t=4\) 前缀，先各取有符号的二次上量和余项上量，再等权平均。记总值为 \(T_r\)。在条件平衡、异库独立和精确求积前提下，\(E KT_r\) 上控了每弦目标。这里没有用样本平均 \(K\) 作分母，也没有将负观测截为零。

表中单位为每弦 \(10^{-6}\)。细网格上误差单位为 24 个外根，最后一列按同一读法换到粗网格。工作上端为样本均值加 \(t_{0.95,23}\) 倍样本标准误。

| 配对核 | 细网格均值 | 标准误 | 细网格工作上端 | 粗网格工作上端 |
|---|---:|---:|---:|---:|
| 常数 1 | 42.40750 | 71.22200 | 164.47287 | 164.47252 |
| 完全匹配混合 (4) | 155.50605 | 161.84175 | 432.88203 | 432.87984 |
| 三符号乘积核 | 116.34137 | 117.88609 | 318.38299 | 318.38136 |
| 三相位乘积核 | 102.06249 | 75.47992 | 231.42537 | 231.42435 |
| 事后挑出的 \(\kappa^*\) | −21.75021 | 27.52146 | 25.41804 | 25.41818 |

不加权时二次和精确余项各自的标准误为 \(70.58429,1.63245\)。按 \(\ell=0,1,2,3\) 划分，根数为 \(2,5,12,5\)。完全匹配类只有两个根，包含原来最大的正观测。表中最后一行是探索性优化，不能作预设置信上端。

### 用一个共同方向排除所有对称三符号权

令 \(n=24\)，以上表单位取 \(T\)。只保留 (3) 的非负、归一与 \(\lambda_2\) 限制，写
\[
 A=\kappa_0+\kappa_3,\qquad B=\kappa_1+\kappa_2,\qquad A+3B=8,\qquad
 1.342=2(1-\alpha)\le B\le8/3.                                    \tag{6}
\]
取可行点 \(\kappa^*=(0,1.0853871,0.2566129,3.974)\)，置
\[
 u_r=\kappa^*_{\ell_r}T_r,\quad
 a_r=\frac1n+\frac{1.713}{\sqrt{n(n-1)}}\,
             \frac{u_r-\bar u}{\|u-\bar u\mathbf1\|_2},
 \quad d_j=\sum_{\ell_r=j}a_rT_r .
\]
由 Cauchy 和 \(1.713<t_{0.95,23}\)，任意 \(\kappa\) 的工作上端至少为
\[
 \sum_j d_j\kappa_j\ \ge\
 \min_{B\in\{1.342,8/3\}}
 \left[(8-3B)\min(d_0,d_3)+B\min(d_1,d_2)\right].                  \tag{7}
\]
细网格 \(d=(51.11278,31.73930,31.73226,-4.32770)\)，式 (7) 给 \(25.38642\)，粗网格给 \(25.38623\)。这与可行点所给的 \(25.41804,25.41818\) 夹住了各自的最优工作上端。优化和同一数据复用不影响这个关于给定数表的代数结论。

### 只依赖符号距离的加性控制也有标准误下限

容许任意 \(b_\ell-\pi\cdot b\) 加在 \(\kappa_\ell T_r\) 上。组内离差不变。记
\(S_j=\sum_{\ell_r=j}(T_r-\bar T_j)^2\)，\(h_{ij}=(1/S_i+1/S_j)^{-1}\)。由分组平方和与 Cauchy，
\[
 {\rm SE}^2\ge
 \frac{\sum_j S_j\kappa_j^2}{n(n-1)}
 \ge\frac{h_{03}(8-3B)^2+h_{12}B^2}{n(n-1)}.                      \tag{8}
\]
两网格的最小点都在 \(B=1.342\)，分别给 \({\rm SE}\ge23.95586,23.95640\)。这只限制样本标准误。若事后挑控制系数，还能改变样本均值，不能把 (8) 单独当作上端排除。

也可以直接按已知概率重组四个组均值 \(\bar T_j\)。把组内均值的常规标准误记作 \(s_j=\sqrt{S_j/[n_j(n_j-1)]}\)。即使仅用
\(\sum\pi_j\kappa_j\bar T_j+1.713\|\pi\kappa s\|_2\) 作比较量，取单位方向
\(z\propto \pi\tilde\kappa s\)，\(\tilde\kappa=(0,0.552873,0.789127,3.974)\)，将 (7) 的 \(d_j\) 换成 \(\pi_j(\bar T_j+1.713s_j z_j)\)，两网格都得下界 \(48.51\) 以上。这里乘积按坐标取。小组只有两个根，未赋予此比较量置信覆盖率。

## 4　为什么只换有限库交乘方式没有普适的消噪保证

以下是两点空间上可检验的反例，保留旧四库内部独立、新四库内部配对、异库独立的结构。它检验仅靠这些独立性可以推出什么，不对真实 Wilson 链的最小方差定数作断言。

取均匀 \(y=\pm1\)，真实密度 \(p=1+\theta y,\ q'=1-\theta y\)。每个独立符号 \(X_a\) 的均值为 \(\theta/\tau_a\)。旧四库各有两个独立符号，各给一侧密度 \(1+\tau X_a y\) 和 \(1-\tau X_b y\)。新四库各有一个共同符号，两侧分别为 \(1\pm(\tau/2)X_a y\)。其中 \(0<\tau<1,\ |\theta|<\tau/2\)，共八个尺度为 \(\tau\) 的独立符号和四个尺度为 \(\tau/2\) 的独立符号。边缘密度无偏。

任何与未知 \(\theta\) 无关的统计量 \(F\)，若在零处贴合 \(E_0 F=0\) 并在零的两侧都满足
\(E_\theta F\ge1-\sqrt{1-\theta^2}\)，则
\[
 E_0\!\left[F\sum_{a<b}\frac{X_aX_b}{\tau_a\tau_b}\right]\ge\tfrac12,
 \qquad
 \operatorname{Var}_0 F\ge
 \frac1{4\sum_{a<b}(\tau_a\tau_b)^{-2}}=\frac{\tau^4}{1008}.        \tag{9}
\]
展开相对零点的似然 \(\prod_a(1+\theta X_a/\tau_a)\) 即得第一式。零点下不同二次单项式正交，Cauchy 给第二式。分母中的系数是 \(4(28+128+96)\)。

若只估首项 \(\theta^2/2\)，且把真实分母 \(s=(p+q')/2=1\) 免费给出，则合并成八个差幅后，旧、新单库零点方差分别是 \(\tau^2/2,\tau^2/4\)。用旧 1 新 2 乘积权做异库二次交乘，方差恰为 \(\tau^4/[4(24+128+96)]=\tau^4/992\)，与 (9) 的比为 \(63/62\)。它只估首项，未支付完整余项。故在此模型里，即使开放旧四库内的额外交乘，单靠有限库重排也无法带来数量级改善。已知精确分母的计算没有计入实际六库分母的波动。新的条件抽样、原场恒等式或额外信息均超出这个反例的限制。

## 5　复算入口

从项目根运行下方命令，仅需 Python、NumPy、SciPy。它读取本页末段并执行，不改数据。两张逐根表、锚片散列索引和 24 个原始双精度文件都会核验。浮点结果用于归档诊断，未作严格区间认证。外根平衡、内流预热、角求积与有限样本覆盖问题沿用原档。

    python3 -B -c 'from pathlib import Path; p=Path("math_tools/handoffs/2026-12-03/corner-team/net-explore.md"); exec(compile(p.read_text().rsplit("~~~python\n",1)[1].split("~~~",1)[0],str(p),"exec"))'

~~~python
from pathlib import Path
import json, hashlib
import numpy as np
from scipy.stats import t
root = Path('scalar')
base = root/'mixed_paired_fixed_anchor_probe_data'
def checked(f, h):
 assert hashlib.sha256(f.read_bytes()).hexdigest()==h
 return json.loads(f.read_text())
dig = checked(base/'data_sha256.json',
              'd66cd9880fb361a2d3b6c08eddb7086348a0d319274059cd0e594a0f817f2cfc')
def load(tag):
 hashes={'discrimination':'46da4f1aaebd0d86439ee92a252ad914d4804ff560bc667bc27338f23fdde8d0',
         'remainder':'a2ea9752c54d26c9f0a9cbe5dc3d5c553ecbce88a7fbe0531831859f23c955b3'}
 return checked(root/f'mixed_paired_spatial_resumed_{tag}.json',hashes[tag])['roots']
d, e = load('discrimination'), load('remainder')
def mul(a,b):
 sc=(a*b*[1,-1,-1,-1]).sum(-1,keepdims=True)
 return np.concatenate((sc,a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)
alpha=.329
ell, circ, cols = [],[],[]
for r,(dr,er) in enumerate(zip(d,e)):
 assert dr['rank']==er['rank'] and dr['root']==er['root']==r
 f=base/f'root{r:02d}.f64'
 assert hashlib.sha256(f.read_bytes()).hexdigest()==dig[f.name]
 u=np.fromfile(f,dtype='<f8').reshape(2,2,12,12,12,3,4)[:,0]
 signs, cosines = [],[]
 for i in range(3):
  j,k=(i+1)%3,(i+2)%3
  a,b=u[...,j,:],u[...,k,:]
  face=(mul(a,np.roll(b,-1,3-j))*mul(b,np.roll(a,-1,3-k))).sum(-1)
  F=np.fft.fftn(face,axes=(1,2,3)); ix=[slice(None),0,0,0]; ix[3-i]=1
  v=F[tuple(ix)]
  assert np.min(np.abs(v.real))>1e-9
  signs.append(np.prod(np.sign(v.real)))
  cosines.append(np.real(v[0]*v[1].conjugate())/np.prod(abs(v)))
 ell.append(signs.count(-1))
 circ.append(np.prod(1+2*alpha*np.array(cosines)))
 def pair(grid):
  p=dr[grid]['full']['coupled_weight_2']
  q=er[grid]['full']['coupled_weight_2']
  return [np.mean(p['linear']), np.mean(q['residual_upper'])]
 cols.append([pair('fine'),pair('coarse')])
ell, circ, cols = np.array(ell),np.array(circ),np.array(cols)*1e6
N=len(ell); assert N==24
crit=t.ppf(.95,N-1)
def stat(x):
 m=x.mean(); s=x.std(ddof=1)/np.sqrt(N)
 return np.array([m,s,m+crit*s])
sign=(1+alpha)**(3-ell)*(1-alpha)**ell
Y=cols.sum(-1)
H=Y[:,0]
pi=np.array([1,3,3,1])/8
R=np.array([[1,1,-1,-1],[1,-1,-1,1],[1,-3,3,-1]])/8
cand=np.array([0.,1.0853871,.2566129,3.974])
assert cand.min()>=0 and abs(pi@cand-1)<1e-14 and (R@cand).max()<=alpha+1e-14
assert crit>1.713 and np.all(np.bincount(ell)==[2,5,12,5])
for name,k in [('base',np.ones(N)),('match',1-alpha+8*alpha*(ell==0)),
               ('cube',sign),('phase',circ),('chosen',cand[ell])]:
 print(name,'L,R,total,coarse',*[stat(k*x) for x in (cols[:,0,0],cols[:,0,1],H,Y[:,1])])
print('budget',.03158e6/3457)
def bound(d):
 return min((8-3*B)*min(d[0],d[3])+B*min(d[1],d[2]) for B in [2*(1-alpha),8/3])
for y in Y.T:
 x=cand[ell]*y
 a=1/N+1.713*(x-x.mean())/(np.sqrt(N*(N-1))*np.linalg.norm(x-x.mean()))
 D=np.bincount(ell,a*y)
 n=np.bincount(ell)
 m=np.bincount(ell,y)/n
 S=np.bincount(ell,(y-m[ell])**2)
 h03,h12=1/(1/S[0]+1/S[3]),1/(1/S[1]+1/S[2])
 B=max(2*(1-alpha),24*h03/(9*h03+h12))
 assert B<=8/3
 se=np.sqrt((h03*(8-3*B)**2+h12*B**2)/(N*(N-1)))
 s=np.sqrt(S/(n*(n-1)))
 z=pi*np.array([0.,.552873,.789127,3.974])*s
 z/=np.linalg.norm(z)
 post=bound(pi*(m+1.713*s*z))
 print('d, lower, feasible, SE lower, grouped lower',D,bound(D),stat(x)[2],se,post)
 assert 25.38<bound(D)<stat(x)[2]<25.42 and se>23.95 and post>48.51
# Two-point example, tau scaled out of the variance.
X=1-2*((np.arange(4096)[:,None]>>np.arange(12))&1)
U=X*np.array([1.]*8+[2.]*4)
S2=((U.sum(1))**2-(U**2).sum(1))/2
amp=np.column_stack([X[:,:8].reshape(-1,4,2).mean(-1),X[:,8:]/2])
V=amp*np.array([2.]*4+[4.]*4)
U8=((V.sum(1))**2-(V**2).sum(1))/(4*248)
assert np.mean(S2**2)==252 and abs(U8.var()-1/992)<1e-16
assert abs(np.mean(U8*S2)-.5)<1e-15
print('two-point check',np.mean(S2**2),U8.var(),1008*U8.var())
~~~
