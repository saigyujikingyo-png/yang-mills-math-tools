# 从逐轴增长到指定真空，只需在哪一处控制热激发

[原增长稿](../adaptive-seed/GROWTH.md)的三次换轴、整数换时和无穷尾均通过复核。有限盒向指定相的传递有以下三种可用入口，所需条件不同。

* 对**按格距和盒长一致有界**的局域带词，原圆二点配对直接够用。只需它们在目标相生成稠密子空间，或在一个参考时距逼近原稠密词。
* 若只有逐格有界，仍可只用同一词的二点配对。取一次固定物理长度的时间延长，在同一个参考时距核对两个圆的中心化读数差。式 (7) 给出该检验与原圆热激发行消失的双向界。
* 对[指定构造的原局域词](../../../../scalar/local_word_density.md)，直接用一次固定分离的加长词反射配对即可。按原字母计这仍是四组插入，但由原分离词层级给出，无需额外假设另有一族一致有界且稠密的原格插入。

以下结论以真实运行的各裸端点通过同一个物理长度有界的种子为前提。本稿没有证明该动力学输入。

## 1. 逐轴审计和一个可保留的加强

固定裸耦合和格距 a，每次用普通周期全迹，含末端 Gauss 投影。记 \(n=\lfloor(25L+22)/44\rfloor,\ s=L/n,\ b=(L+1)/L\)。对概率列 w 若 \(\sum w_i^s=F_s(r_*)>2^{1-s}\)，记 \(A=\max_i w_i,\ A_*=1/(1+r_*)\)。则 \(A^{s-1}\ge\sum w_i^s\) 先给 \(A>1/2\)，再由 \(A^s+(1-A)^s\ge\sum w_i^s\) 得 \(A\ge A_*\)。

令 \(h^{s-1}=(\sum w_i^s-A^s)/(1-A)\)。以归一尾概率作 Jensen，\(\sum w_i^t\) 在 \(t>s\) 时下界为 \(A^t+(1-A)h^{t-1}\)，在 \(1<t<s\) 时为同一表达式的上界。固定原 s 阶和，对此表达式按 A 求导再除以 \(h^{t-1}\)，所得函数在 \(z=A/h=1\) 为零，对 z 的导数为
\[
 (t-1)z^{s-2}(tz^{t-s}-s).
\]
故在 \(z\ge1\) 上分别为正向和反向单调，两个极值都在 \(A=A_*\) 取得。无尾的列另取等号。由此核对了[原二态极值](../../../../scalar/mixed_paired_renyi_aspect.md)所需的两个方向。

三次增长时待增轴的旧长度始终是 L，其余已增轴作为两盒共用的横截面。短盒、长盒改以待增轴为时间的转移分别为 D、E。交换原时间与待增轴给 \(\operatorname{Tr}E^n=\operatorname{Tr}D^L\)。令 w、z 为 \(E^n,D^L\) 各自归一的谱，则
\[
 Q_{\rm new}=\frac{\sum_i w_i^{sb}}{(\sum_i z_i^b)^s}
 \ge F_{sb}(r_*).
\]
三轴增长后在同一新空间盒上，改回原时间的普通转移。令 \(d=n_{L+1}/n\)，有 \(1\le d\le s\)，\(s'=(L+1)/n_{L+1}=sb/d\)。取该盒同一实际 s 阶和的等效赔率 \(r_*\)，得到
\[
 Q_{s'}\ge \frac{F_{sb}(r_*)}{F_d(r_*)^{s'}}=F_{s'}(r_*^d).
\]
分母必须代入上界，且两项须使用同一 \(r_*\)。若 \(n_{L+1}=n\) 则分母恰为 1。这里只对真整数尺寸交换轴。

原稿无穷尾中 \(g_s(x)=-\log F_s(e^{-x})\) 对阶 s 凹，\(-\partial_xg_s\) 在指定区间递减，所以
\[
 g_{sb}(x)-g_s(x)\le(s/L)\partial_sg_s(x)
 \le(K/L)(-\partial_xg_s(x))\le g_s(x-K/L)-g_s(x).
\]
每轴用 \(K/L\) 均在 \(x_*\) 以上，三次后 \(y_{L+1}/(L+1)\ge y_L/L-c/L^2\)。累加时注意首项 \(N^{-2}\) 与积分尾 \(N^{-1}\) 都需保留。原[复核程序](../adaptive-seed/check.py)已重跑，3756 个轴区间、两档无穷尾均通过。

**留下短圆控制。** 以后写 \(T\) 为当前空间盒除以首特征值的转移，\(\lambda_0=1,\ Z_j=\operatorname{Tr}T^j,\ u_j=Z_j-1\)。令 \(g_L=y_L/L=x_L/n\)。原 s 阶和下端还直接给
\[
 u_n=\sum_{i>0}\lambda_i^n\le e^{-g_L n},\qquad
 \lambda_i\le e^{-g_L}\ (i>0),\qquad
 u_j\le e^{-g_L j}\quad(j\ge n).                                   \tag{2}
\]
最后一步只抽出 \(\lambda_i^{j-n}\)。对有界词正是这段长弧控制省去了四词。

## 2. 同一原圆上的中心化二点不等式

取占 w 步的任意复带核 B，按首特征值的 w 次幂同样归一。无插入时带核为 \(T^w\)。令
\[
 b_L=Z_L^{-1}\operatorname{Tr}T^{L-w}B,\quad B_L=B-b_LT^w,\qquad
 \Gamma_L(t)=Z_L^{-1}\operatorname{Tr}(T^{L-t-w} B_L T^{t-w}B_L^*),
 \quad w<t<L-w .
\]
这是普通反射配对减 \(|b_L|^2\)。用能量基把它按外侧热端 i 分成
\[
\begin{split}
 V_L(t)&=Z_L^{-1}\sum_{j>0}\lambda_j^{t-w}|B_{0j}|^2,\qquad
 d_L=Z_L^{-1}|(B_L)_{00}|^2,\\
 R_L(t)&=Z_L^{-1}\sum_{i>0,j}\lambda_i^{L-t-w}\lambda_j^{t-w}|(B_L)_{ij}|^2,\qquad
 \Gamma_L(t)=V_L(t)+d_L+R_L(t).
\end{split}                                                        \tag{3}
\]
三部分均非负。由 \(\operatorname{Tr}T^{L-w}B_L=0\) 对激发对角项作 Cauchy，得 \(d_L\le u_L R_L(t)\)。当 \(t'>t,\ q=e^{-g_L(t'-t)}\)，只需在真空的非对角部分抽出 q，便有
\[
 \boxed{\ \Gamma_L(t')\le q\,\Gamma_L(t)+[1+(1-q)u_L]R_L(t')
                    \le q\,\Gamma_L(t)+Z_LR_L(t').\ }              \tag{4}
\]
这保留了混合表的中心化信息。无需预先指定有限格中心等于某一纯相的一点函数。

**一致有界的原格词。** 若配置上的带词绝对值至多 M，积分正核给 \(|B(x,y)|\le M T^w(x,y)\)，故 \(\|B\|\le M,\ |b_L|\le M\)。后者也可直接取周期概率平均。更一般地，有算子范数界且 \(|b_L|\) 有界也够用。若 \(L-t'-w\ge n\)，则
\[
 Z_LR_L(t')\le\|B_L\|^2 u_{L-t'-w}
 \le4M^2 e^{-g_L(L-t'-w)} .                                        \tag{5}
\]
所用的是每行的平方和至多 \(\|B_L\|^2\)。在固定物理带宽和时距、随后物理周期 \(P=aL\to\infty\) 时，长弧条件自动满足。甚至只要求右端在原限序趋零。给定 P 先细化时，单有 \(M=O(a^{-d})\) 并不能保证这一点。

## 3. 一个固定参考时距就够

取 \(t_0\) 的物理极限大于带宽。对任何固定物理时距 \(t'>t_0\) 再选稍晚的固定时距 s。由 (3) 的逐行非负项，Hölder 直接给
\[
 R_L(t')\le R_L(t_0)^{1-\theta}\Gamma_L(s)^\theta,\qquad
 \theta=\frac{t'-t_0}{s-t_0}\in(0,1).                               \tag{6}
\]
只要该词的普通二点配对在各固定时距具有有限极限，证明 \(R_L(t_0)\to0\) 即可。这里和下文的趋零均指先固定 P 去截止，再沿选定体积子列令 P 增大，必要时用两次上极限。

**同一词的两次普通二点读数。** 保持空间、裸耦合、格距、B 和 \(t_0\) 完全不变，把时间圆从 L 延长到 \(L+j\)，两圆分别减自身均值。则
\[
\boxed{\ (1-e^{-g_Lj})R_L(t_0)
 \le \Gamma_L(t_0)-\frac{Z_{L+j}}{Z_L}\Gamma_{L+j}(t_0)
 \le Z_LR_L(t_0).\ }                                               \tag{7}
\]
下端用长圆自身中心使配对最小，先把长圆中心改用 \(b_L\) 作上估。相减后剩下 (3) 激发行额外乘 \(1-\lambda_i^j\)。上端只需注意长圆乘配分比后至少保留同一个 \(V_L(t_0)\)。取 \(aj\to h>0\) 固定，若 \(g_L/a\ge m_*>0\)，则左侧系数远离零。又 \(1/Z_L\le Z_{L+j}/Z_L\le1\)，\(Z_L\to1\)。在 \(\Gamma_L(t_0)\) 有界时，该配分比可在极限中省去，因为长圆配对由 (7) 自动有界。因此两圆的中心化二点差趋零，与该时距的整个激发行消失等价。这里不需要另证长圆等于某个指定连续相。该条件对消去整行是必要且充分的，对存在质量隙本身仅为充分。

**只在一个时距作近似。** 对目标带词 B，设存在同宽的逐族一致有界带词 \(A_k\)，满足
\[
 \lim_{k\to\infty}\limsup_{P\to\infty}\limsup_{a\to0}
       \Gamma_L^{\,B-A_k}(t_0)=0 .                                 \tag{8}
\]
可用无插入转移补齐宽度。由 (3) 的加权平方范数三角不等式，
\(\sqrt{R_L^B(t_0)}\le\sqrt{\Gamma_L^{B-A_k}(t_0)}+\sqrt{R_L^{A_k}(t_0)}\)。
固定 k 时第二项由 (5) 消失，再令 k 增大。无需让每个代理在各相有极限，也无需用这些代理重新证明逐相稠密。式 (8) 是原圆上的一次反射范数闭包要求。原词逐格可截断不自动给出 (8) 的极限次序。

**原构造已有的入口。** 令 \(W=B_L T^{t_0-w}B_L^*\)，宽 \(t_0+w\)。把它视为一个更长的词。当 \(4t_0\le L\)，令 \(D=T^{(t_0-w)/2}WT^{(t_0-w)/2}\)，则
\[
 R_L(t_0)^2
 \le\frac{u_L}{Z_L}\,
 \frac{\operatorname{Tr}(T^{L-4t_0}D^2)}{Z_L}
 =\frac{u_L}{Z_L}\,
 \frac{\operatorname{Tr}(T^{L-3t_0-w}W T^{t_0-w}W^*)}{Z_L}.          \tag{9}
\]
前一步是原稿的对角 Cauchy，后一步只用迹循环。最后一项是 W 在中心距 \(2t_0\) 的**未中心化**反射二点配对。将其展开仍是四个 B 带，接缝距 \(t_0-w\) 为固定正物理距离。原词分离点层级含这些固定的复合词，中心化系数也只用固定一点读数。因此对[原热圆的分离词控制](../../../../scalar/thermal_purity_transfer.md)与[原场匹配](../../../../scalar/wall_fields.md)，只需用一次 (9)，再由 (6) 推到各固定晚时距。若已知的只是单个 B 的二点收敛，绝不能把 W 的二点有界当成同一信息。

## 4. 指定相和稠密性

设沿[原限序与真实裸端点](../../../../scalar/mixed_paired_schedule.md)有 \(g_L/a\) 的共同正下极限 \(m_*\)。例如对所有充分大的选定 P，各自充分细时都有真实同耦合种子 \(aL_0\le R_*\)，且 \(L_0 g_L\ge\gamma>0\) 覆盖目标物理盒，则可取 \(m_*=\gamma/R_*\)。固定物理时距后先作两次极限，由 (4) 得混合表
\[
 \Gamma(\tau')\le e^{-m_*(\tau'-\tau)}\Gamma(\tau),\qquad \tau'>\tau>\tau_0 .
\]
可以先用稍小的共同指数，最后上逼。此后才让物理时距增大。

令 \(\nu\) 为相测度，\(b_\xi\) 为该词在相 \(\xi\) 中的一点读数，\(b=\int b_\xi\,d\nu\)。反射正性给
\[
 \Gamma(\tau)=\int \Gamma_\xi^{\rm conn}(\tau)\,d\nu(\xi)
                 +\int|b_\xi-b|^2d\nu(\xi).
\]
两项均非负。指数衰减先迫使第二项为零，所以对所测词，各支撑相的一点读数都等于混合值，这一步用到读数连续。对正谱取 \(z=e^{-\ell E}\)，固定正参考时距吸收进谱权。若混合谱在 \(0<E<m_*\) 有权，就有某个 \(m'<m_*\) 以下的正质量，沿 \(\tau+n\ell\) 违反上面的指数界。把支撑于该开窗的非负连续函数写成 z 的多项式一致逼近，积分是逐相连续读数的极限。其相平均为零，由[满支撑和相连续性](../../../../scalar/phase_support.md)得指定相也为零，包括单点测度为零的支撑相。

最后用[原始分级标签在任一固定正时开盒的逐相稠密性](../../../../scalar/local_word_density.md)。若只对一小类一致有界裸环有 (5)，尚须它们在指定相的正能投影张成稠密子空间，或对原稠密词给出 (8)。固定探针的全部时间平移未必生成整个物理空间。若对完整的原分离词族用 (9)，则稠密性沿用原族，无须另加有界裸环的稠密假设。时间差词也可消去零能，但那样单独不能推出各相一点函数相同。

## 5. 为什么单个逐格有界词的二点极限还不够

取三态单点空间，坐标为 \(e_0,e_1,e_2\)，写 \(e_\pm=(e_1\pm e_2)/\sqrt2\)。在基 \(e_0,e_+,e_-\) 下取
\[
 H_P=\begin{pmatrix}0&-\epsilon&0\\-\epsilon&2&0\\0&0&5/2\end{pmatrix},
 \qquad \epsilon=e^{-4P},\qquad
 T=\exp[-a(H_P-E_0 I)],\quad E_0=1-\sqrt{1+\epsilon^2}.
\]
在原坐标中，H 的三个非对角元为 \(-\epsilon/\sqrt2,-\epsilon/\sqrt2,-1/4\)，故 T 对任一 \(a>0\) 逐项严格正，同时正定。真空单重，两个激发能均大于 2。于是 \(u_j\le2e^{-2aj}\)，在长弧上可用共同物理指数 1。取单点乘法词
\[
 B_P=e^P\operatorname{diag}(0,1,-1)
\]
（原坐标）。它的热均值为零。激发对之间的振幅约 \(e^P\)，真空到奇态的振幅为 \(O(e^P\epsilon)\)。固定 \(P=aL\) 先去截止，再令 P 增大，任意固定正时距 \(\tau=at\) 的二点配对满足
\[
 \Gamma_L(t)\longrightarrow e^{-\tau/2}.
\]
这是两激发态的能差 \(1/2\)。循环反向项为 \(O(e^{-(P-\tau)/2})\)。在同一带词上作一次物理延长 1，式 (7) 的差趋于 \((1-e^{-2})e^{-\tau/2}\)。将振幅改成 \(\min(e^P,a^{-1})\) 保持两个极限不变，还满足与 P 无关的多项式截止上界。此例针对正转移和二点资料本身，未声称是 Wilson 作用。它证明仅有逐格有界、热迹趋真空和单词二点有限，仍缺少压住激发行的条件。

### 最小复算

先在仓库根目录运行原增长复核，再用以下有限矩阵核对 (4)、(7) 及三态极限。

~~~bash
python3 -B math_tools/handoffs/2026-12-03/adaptive-seed/check.py
python3 -B - <<'PY'
import numpy as np
from math import exp,sqrt,atan,sin,cos
from itertools import product
# Gap 2, observed limiting exponent 1/2. Keep the insertion fixed on both circles.
for R in (8,16,32,64):
    e=exp(-4*R)
    a=.5*atan(e)
    E0=-(e*e)/(1+sqrt(1+e*e))
    E=(0.,2-2*E0,2.5-E0)
    def gram(P,t):
        Z=sum(exp(-P*x) for x in E)
        Y=0.
        for k,u in enumerate((sin(a),cos(a))):
            Y+=u*u*(exp(2*R-(P-t)*E[k]-t*E[2])+exp(2*R-(P-t)*E[2]-t*E[k]))
        return Z,Y/Z
    z,c=gram(R,1)
    q,d=gram(R+1,1)
    print(R,c,gram(R,2)[1]/c,c-q*d/z)
assert abs(c-exp(-.5))<1e-11
assert abs(c-q*d/z-(1-exp(-2))*exp(-.5))<1e-11
# Finite complex band, arbitrary non-symmetric entries.
r=np.random.default_rng(31)
l=np.array([1.,.82,.57,.29,.15])
B=r.normal(size=(5,5))+1j*r.normal(size=(5,5))
w=2
def terms(L,t):
    Z=(l**L).sum()
    b=(l**(L-w))@B.diagonal()/Z
    Y=B-b*np.diag(l**w)
    a=(l**(L-t-w))[:,None]*(l**(t-w))[None,:]*abs(Y)**2/Z
    return Z,a.sum(),a[1:].sum(),a[0,1:].sum()
for L,h,t in product([18,27,36],[1,3,6],[3,4,5]):
    z,c,r0,v=terms(L,t)
    q,d,_,_=terms(L+h,t)
    assert (1-l[1]**h)*r0-1e-14<=c-q*d/z<=z*r0+1e-14
    _,c1,r1,_=terms(L,t+h)
    assert c1<=l[1]**h*c+z*r1+1e-14
print('centered inequalities passed')
PY
~~~
