# 不同归一的整表热计数

## 1　可直接检查的有限格条件

仍为普通物理 \(R^4\) 圆，格距 \(a=R/N,\ 4\mid N\)。原转移按最大本征值归一，\(L(t)=\log\operatorname{Tr} T^{t/a}\)，二阶热熵 \(S_2(t)=2L(t)-L(2t)\)，\(L(t)\le S_2(t)\le2L(t)\)。取实路径列向量 \(V\in\mathbb R^M\)，全部读数在时刻 \(0\) 至固定物理宽度 \(w\) 之间，允许读整张空间片和真实时间链接。令
\[
   (Q_s)_{ij}=E[(\Theta V_i)\tau_s V_j],\qquad
   E e^{c\cdot V}\le e^{|c|^2/2}\quad(c\in\mathbb R^M).
\]
\(\Theta\) 为原时间反射，\(\tau_s\) 向前平移，取实际格上时距。后式见 [SHIFT (6)–(7)](SHIFT.md)，不要求列为平移关系。要求 \(V\) 为规范标量。中心化、普通二矩 \(\preceq I\) 都由后式自动成立。给定初始两张对跖片的条件均值 Gram 就是 \(Q_0\)。取固定 \(d,g,\epsilon>0\)，\(d\) 也可取趋于固定正数的格点近似。记
\[
        m_\epsilon=\#\{\lambda(Q_d-e^{-gd} Q_0)\ge\epsilon\}.       \tag{8}
\]
这是绝对阈值计数。用很小本征值作分母得到的比例不算入。以下给一个常数 \(c>0\)，在物理 \(R\) 充分大、格距充分小、\(t_0\le t\le R/4\) 时，
\[
 \boxed{\quad
    L(t)+1 \ \ge\
        c\, t e^{-gt}\min(m_\epsilon,\lfloor c\,t/a\rfloor).
       \quad}                                                      \tag{9}
\]
常数只取决于固定的 \(w,d,g,\epsilon\)。其导出不依赖于每列在空间何处，也不需所有分母完全相同。若有 \(m\) 个坐标各自满足 \((Q_d)_{ii}\ge e^{-gd}(Q_0)_{ii}+\epsilon\)，则右方也可用 \(m\) 代替 \(m_\epsilon\)，只要选出的子表保留上述联合指数矩。

## 2　两真端片与归一谱

取相应的 \(m\) 个正交实系数方向。指数矩保留。以下以这些方向为新列，逐列的 \(Q_s\) 值写成 \(Q_s(i)\)。把原词置于 \([0,w]\)，反射词置于 \([-w,0]\)，必要时向上取整宽度。令 \(T\) 的本征值为 \(\lambda_l\)。插入带核及其伴随的迹展开给
\(Q_s(i)=\sum_{l,h} a_{lh}\lambda_l^{s/a}\lambda_h^{N-2w/a-s/a}\)，系数为同一插入核的模方除以整圆配分，均非负。空段一增一减，故 Hölder 给对数凸性。零本征空间用真实非负幂，零次为单位。固定格上先取有界路径词，二范数逼近到一般情形按原配对及 Cauchy 取极限。

为说明单调性的细节，设初始 \(V_i\) 支持于 \([0,w]\)。令 \(\tau_{d}V_i\) 仍在正半圆内，则
\(Q_d(i)\le\sqrt{Q_0(i)Q_{2d}(i)}\)。对 \(Q_{2d}\) 的两墙在原坐标中是 \((-d,R/2-d)\)，第二片向内移动了 \(d\)。因此 **仅靠移墙收缩不能直接给 \(Q_{2d}\le Q_0\)**。本稿的证明不需要该单调性。无条件所用的是
\(Q_d(i)\le\sqrt{Q_0(i)}\)，因为 \(E V_i^2\le1\)。从而 \(Q_0(i)\ge\epsilon^2\)。取 \(0<g_0<g\) 足够接近 \(g\)，使 \(e^{-g_0 d}<e^{-gd}+\epsilon\)。由 \(Q_0(i)\le1\)，有
\[
                Q_A(i)\ge\epsilon^2 e^{-g_0 A}
                    \quad(A\ge d,\ A+2w<R/2).
\]
这只用 \(Q_0,Q_d\) 的严格差及对数凸性。

取大且固定的 \(A=pa\)，\(n=N/4-p\)。两端片为 \((-u,N/2+v)\) 格，\(0\le u\le p,\ 0\le v\le n\)。记 \(\Pi_{uv}\) 为给定这两片的条件期望。由移墙收缩和末端补弧中的 \(\tau_{-A}\Theta V_i\) 得
\[
          D_{i,uv}=\|\Pi_{uv} V_i\|^2\in[q,1],
           \qquad q=\epsilon^4e^{-2g_0 A}.                     \tag{10}
\]
确实，末端两源条件独立，故 \(Q_A(i)\le\|\Pi_{p,n}V_i\|\|V_i\|\)，而 \(\|V_i\|\le1\)。取整时可用最不利的相邻长度固定 \(q>0\)。时间反射时要用整个有向源，特别是切口电流换号。

## 3　只裁剪寄存器的角度

在任一端点位置取 \(f_i=\Pi V_i/\sqrt{D_i}\)。令 \(Y_i=f_i+\tau Z_i\) 为加独立标准高斯噪声的信号，噪声尺度 \(\tau\) 固定。由联合指数矩和相对熵变分式，
\[
 E\,|E[V\mid Y]|^2\le 2I(\Omega;Y)\le m/\tau^2 .
\]
第一步对给定观测取 \(c=E[V|Y]\)，第二步用零均值噪声律作参照。可以先把原波投到端片，因为 \(Y\) 只读端片与独立噪声。因此
\[
        m^{-1}\sum_i E\,\operatorname{Var}(f_i\mid Y_{<i})
                    \ge 1-1/(q\tau^2).
\]
为避免无界波破坏余弦正性，先定 \(B>0\)，令 \(u_i=[f_i]_{-B}^B\)，再用 \(Y_i=u_i+\tau Z_i\)。对这个新 \(Y\) 重作以上论证仍成立，因 \(E u_i^2\le1\)。由 Jensen 和联合指数矩，\(\Pr(|f_i|>x)\le2e^{-q x^2/2}\)，从而
\[
 \|u_i-f_i\|^2\le4 e^{-qB^2/2}/q,\qquad
 \sqrt{\nu}\ \ge\ \sqrt{1-1/(q\tau^2)}-2e^{-q B^2/4}/\sqrt q,
 \quad
 \nu=m^{-1}\sum_i E\,\operatorname{Var}(u_i\mid Y_{<i}).          \tag{11}
\]
取 \(\tau\) 足够大使根有定义。后一式用直和空间中条件余量的三角不等式。没有对原 \(Q_0,Q_d\) 作裁剪。

## 4　有限秩与两层求和

用[两端寄存器证明 (5)–(11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)的向量，在两端真联合密度的平方根上乘
\(\bigotimes_i(\cos(\gamma u_i),\sin(\gamma u_i))\)，其中 \(\gamma^2=e^{-gt}\)。这里列的 \(D_i\) 可以各不相同。每次只移一个端点，在真实三截面下
\[
 E|u_i-u_i'|^2\le E|f_i-f_i'|^2
       =2(1-\sqrt{D_i'/D_i})\le\log(D_i/D_i').
\]
各自相加到 \(\log(1/q)\)。未裁剪的波用来付这个上端，因截断为一阶 Lipschitz。背景对数费用在 \(N/2\) 到 \(3N/4\) 上，利用 \(L_{N-d}=-L_d\) 的同一核关系仍至多 \(L(t)\)。两方向都先对较长的 \(v\) 段求和，见[移墙归一核对](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/PREDICTION.md)。

令 \(0<\zeta<1,\ \Lambda=t/[a(1-\zeta)],\ z_*=\gamma^2(B^2+\tau^2)\)，以及
\(\mathcal I=e^{-2\gamma^2\tau^2}\operatorname{sinc}^2(2\gamma B)\log[(1-z_*)/z_*]\)。
要求 \(z_*<1/2,\ 2\gamma B<\pi/2\)。用 (11) 的共同下端 \(\eta\le\nu\)，得
\[
 m\gamma^2\left[\mathcal I\eta-\frac{\Lambda}2\sec^2(2\gamma B)
      (1/p+1/n)\log(1/q)\right]
 \le(2+2\Lambda/n)L(t)+\log(1+2^m e^{-\Lambda\zeta}).             \tag{12}
\]
原熵下端依靠噪后寄存器的强次可加性。它只用 \(u_i\) 有界及 (11) 中的平均条件方差，无需截断后仍有单位平方。上端把 \(I-T\) 的高能部分按寄存器秩 \(2^m\) 计，未用无穷维单位算子作有限迹。

先取 \(\eta<1\) 足够接近一、\(\zeta>0\) 足够小、固定 \(A\) 足够大，再按 (11) 取足够大的固定 \(\tau,B\)，使
\[
                g\eta>(g_0+2\log(1/\epsilon)/A)/(1-\zeta).
\]
在 \(R,t_0\) 充分大后，(12) 方括号至少为某个正常数乘 \(t\)，因为 \(\mathcal I/t\to g\)。系数 \(2+2\Lambda/n\) 有固定上端。只使用至多
\(\lfloor\zeta\,t/(a\log 2)\rfloor\) 个方向时，秩尾至多 \(\log2\)。故取同一足够小的 \(c\) 即有 (9)。热熵若沿原二重提取不大于 \(R^{\delta+o(1)}\)，\(t\sim C\log R\)，则同一提取下 (8) 中方向数至多 \(R^{\delta+Cg+o(1)}\)，因为每个固定的 \(R\) 可先把 \(t/a\) 取得任意大。这个计数对同一不等式允许的全部有限表同时成立。
