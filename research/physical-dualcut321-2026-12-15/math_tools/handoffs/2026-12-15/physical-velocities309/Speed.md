# 实角信号的速度门槛

沿 [V1](Strip.md)，\(A=1/d\in[1,2],\ P=2\pi k/T\)。允许特征函数带实能量频率 \(u\)，即
\[
     \Phi(s,u)=E_\nu e^{isP+iu\mu},\qquad
     |\Phi(Ta/p,u)|\le e^{-\sigma T}
      \quad(2\le p\le AT,\ (a,p)=1,\ |u|\le u_0).
\]
只在有限整数截断上延拓。以下从同一实位移附近的全部最简节点取得一个显式速度门槛。没有证明真实信号必然存在。

## 1　有理中心附近的结论

固定 \(B>2,\ \lambda>0\)。令 \(H_0\le H\le T\)，\(H_0\) 充分大。假设
\[
        \nu\{|P|\ge V T\}\le e^{-\lambda H},
          \qquad 0<V<\frac{2\pi}{9d^2}.                          \tag{V28}
\]
则有 \(c,c'>0\)，使得对全部最简 \(j/q\)（含 \(0/1\)）、\(|u|\le u_0\)
\[
 \boxed{\quad
   q\log(2q)\le c H,\quad d-c'H/T\le s\le B
     \quad\Longrightarrow\quad
          |\Phi(Tj/q+s,u)|\le e^{-c'H}.
       \quad}                                                    \tag{V29}
\]
缩小 \(c'\) 可同时用于端点和指数。常数允许依赖到 V28 上端的余量。实位移 \(s\) 可改为 \(-s\)，由对称的节点集或反演两变量。

在 \(q=1\) 上还有更高的局部门槛。固定 \(d<B_1<2d\)，若只要求 V29 在 \([d-c'H/T,B_1]\) 上成立，V28 可改用
\[
                          V<\pi/B_1^2 .                         \tag{V30}
\]
因此只看 \(s=d+o(H/T)\)，可取任意 \(V<\pi A^2\)。用整数写，V28 允许 \(|k|\ge vT^2\) 的门槛常数取任意 \(v<A^2/9\)，V30 的最左端则允许任意 \(v<A^2/2\)。V28 的常数来自最小节点密度，未主张这是全套物理约束可达的最优常数。

## 2　逐分子数最简缝

固定 \(q,j\)。将节点 \(T(a/p-j/q)\) 记为 \(s'\)。只取落在 \([s-R,s+R]\subset[d,B+1]\) 的正 \(s'\)，此处 \(0<R<d/10\)。置
\[
      n=aq-jp,\qquad
      1\le n\le J=\lfloor q(s-R)/d\rfloor,\qquad
              p=\frac{nT}{q s'} .
\]
则 \(p\le AT\)，且当 \(q\le cH\) 时可保证 \(p>1\)。在任意子段 \([\alpha,\beta]\) 中，对固定 \(n\)，先限某个 \(b\mid n\) 同时整除 \(a,p\)。除以 \(b\) 后，\(p/b\) 在模 \(q\) 的一个余类中，区间长度为 \(nT(1/\alpha-1/\beta)/(bq)\)。因此按除数反演，互素解的个数为
\[
           \frac{T\varphi(n)}{q^2}\int_\alpha^\beta \frac{dt}{t^2}
                    + O(\tau(n)).
\]
\(\varphi,\tau\) 分别是 Euler 函数和正因子数，\(\varphi(1)=1\)。不同互素对给不同实节点，最小间距至少 \(1/(A^2 T)\)。误差相加为 \(O_B(q\log(2q))\)，由 \(\sum_{n\le J}\tau(n)\le J(1+\log J)\)。

所有 \(J\ge1\) 满足
\[
                  \sum_{n\le J}\varphi(n)\ge 2(J+1)^2/9.         \tag{V31}
\]
\(J\le15\) 直接枚举，\(J=2\) 取等。较大时，在 \(J\times J\) 的有序正整数对中剔除有共同素因子的对，剔除比例至多
\[
     \sum_{p\ {\rm prime}}1/p^2
       \le 1/4+1/9+1/25+1/49+\int_3^\infty(2t+1)^{-2}dt<1/2 .
\]
互素对计数为 \(2\sum_{n\le J}\varphi(n)-1\)。因 \(J^2/4+1/2\ge2(J+1)^2/9\) 于 \(J\ge16\)，即得 V31。

所以对中心半径 \(0<r\le R\) 的节点计数有下端
\[
       N(r)\ge 2rT\,\rho - C_B q\log(2q),\qquad
       \rho=\frac{2}{9d^2}\left(\frac{s-R}{s+R}\right)^2.         \tag{V32}
\]
当 \(q=1\) 时只用 \(n=1\) 即可将 \(\rho\) 换为 \(1/(s+R)^2\)。这一步解释了 \(B_1\) 版本。

## 3　先扣掉节点误差，再在圆盘中数零点

固定 \(\varrho>V/\pi\)，略低于 V28 或 V30 允许的密度上端，即低于 \(2/(9d^2)\) 或 \(1/B_1^2\)。取 \(R_{\max}>0\) 小，使 V32 的 \(\rho\ge\varrho\)。令
\[
        F(z)=E_\nu[{\bf1}_{|P|<VT}e^{i(Tj/q+z)P+iu\mu}].
\]
沿实轴模至多一，在平面上至多 \(e^{VT|\Im z|}\)，各所选节点模至多 \(2e^{-\min(\sigma,\lambda) H}\)。在半径 \(R\) 盘中用这些节点作 Lagrange 插值，记多项式为 \(G\)。按间距和阶乘，
\[
       \|G\|_{\overline B(s,R)}
          \le 2 e^{-\min(\sigma,\lambda)H}
                      \frac{(4 A^2TR)^{N-1}}{(N-1)!}
          \le 2e^{-\min(\sigma,\lambda)H+4 A^2TR},
\]
其中 \(N=N(R)\)，节点排序后按相邻间隔取分母。取固定 \(\eta>0\) 足够小，\(R\le\eta H/T,\ R\le R_{\max}\) 时，\(\|G\|\le e^{-c_0 H}\)。以下还要求 \(TR\ge C_0\)，\(q\log(2q)\le c_1 TR\)，可通过先取 \(c_1\) 小、再取 \(C_0\) 大使 \(N\ge1\)。

若 \((F-G)(s)=0\) 则已有结论。否则对 \(F-G\) 用 Jensen 公式，圆周上零点用内逼近。每个所取节点都是其零点，故任意 \(0<\varepsilon<1\) 有
\[
 \begin{split}
  \log|(F-G)(s)|
   &\le \log2+\frac{2}{\pi}VTR-\int_{\varepsilon R}^R N(r)\frac{dr}{r}\\
   &\le\log2-2[(1-\varepsilon)\varrho-V/\pi]TR
                   +C_B q\log(2q)\log(1/\varepsilon).
 \end{split}
\]
先取 \(\varepsilon\) 使方括号为正，再减小 \(c_1\)，增大 \(C_0\)，得
\[
           |F(s)|\le e^{-c_2 TR}.                               \tag{V33}
\]
此处 \(2/\pi\) 是圆周上 \(|\sin|\) 的均值。若直接用圆周上确界，速度门槛会损失这一因子。

## 4　越过分母上端

取 \(R_*=\eta H/T\)，使 \(\eta\le R_{\max}\) 且在 V30 情形 \(\eta<(B_1-d)/2\)。V33 在 \(s\in[d+R_*,B]\) 可直接用 \(R=R_*\)。要传到 \(d\)，先在 \(s=d+t,\ 0<t\le R_*\) 用 \(R=t/2\)，下端的 \(TR\) 和分母条件仅需在 \(t\ge4r\) 满足，\(r=\xi R_*\) 其中 \(0<\xi<1/8\) 稍后固定。于是
\[
              \log |F(d+t)|\le-c_3 Tt\qquad(4r\le t\le R_*).
\]
在上半平面对模至多一的 \(e^{iVT z}F(z)\) 用 Poisson 上端，下半平面用相反符号。可直接对 \(\log|e^{\pm iVTz}F|\) 和上述负边值的 Poisson 积分作次调和比较，大半圆上的积分趋零，两端点由外侧连续截止逼近。于是对任意 \(|x-d|\le r,\ |z-x|=r\)，
\[
 \log|F(z)|\le
  T|\Im z|\left[V-\frac{4 c_3}{9\pi}
                            \log\!\frac{R_*}{4r}\right].
\]
因为 \(|z-d-t|\le t+2r\le3t/2\)。先取 \(\xi\) 足够小令括号至多 \(-1\)，再把 V29 的 \(c\) 取到小于 \(c_1\xi\eta/2\)，并增大 \(H_0\)。圆周平均给 \(\log |F(x)|\le-2Tr/\pi\)。中间 \(r\le t\le R_*\) 全部用 \(R=t/2\)。补回 V28 的尾，得到 V29，局部版同理。这里的越界宽度可很小，未给对 \(V\) 接近端点的一致正下端。

## 5　物理读法

* 对 [S21](../physical-axialband307/Angular.md)、[S23](../physical-axialband307/Windows.md) 或 [V17](Windows.md) 的筛选律 \(\nu\)，物理位移 \(s\) 必须按 \(s=T\theta\) 读。V28 失败时，乘回筛选质量，再按 S23 或 V26 支付硬窗外的费用，给实际双横零固定负带内 \(|k|\ge vT^2\) 的概率下端。这里取 \(\lambda\) 小于泄漏指数。V28 成立时，V29 同时给一段实角和所有小分母附近的位移读数，不用先假定真实复平移。
* 若在 V29 区域独立得到同一筛选律的 \(|\Phi|\ge e^{-o(H)}\)，则对任一固定合格 \(v\)，有 \(\nu(|k|\ge vT^2)\ge e^{-o(H)}\)。证明按任意固定 \(\lambda>0\) 反证。为使区域不随 \(\lambda\) 缩走，可用 \(q\log(2q)=o(H),\ d-o(H/T)\le s\le B\)。局部 V30 取 \(q=1,\ s=d+o(H/T)\)。若另有同一实际带内 \(E=A_n(T)-\mu\ge |P|\)，且 \(\sup E/T<2\pi v\) 留固定余量，则矛盾。仅有实角非负不给所需的模下端。
* 若 V28 成立且 \(H\ge C\log T\)，由 V29 对 \(Q\log(2Q)\le cH\) 的全部 \(j/Q\) 同时反演，条件特征函数在 \([d-c'H/T,B]\) 一致为 \(O(Qe^{-c'H})\)。在其中一个固定子段等距取 \(N\asymp H\) 个点，按 S16 的实插值即得逐余类的 \(cTH\) 门槛和 \(e^{-\lambda' H}/Q\) 下端，其中 \(\lambda'>0\) 可先任取。这里的分母上限比 S20 少了对数，交换得到的是大得多的可用速度门槛和靠近 \(d\) 的读数。

## 6　临界偏置在固定比例深负带上的二分

在 [V17](Windows.md) 第一种场合先固定足够小的 \(\eta>0\) 和 \(H=\alpha T\)，\(0<\alpha\le c_m\eta\) 固定。取 \(h=H,w=H/16\)，用 V26 的同一 \(\nu\)。固定任意 \(v<A^2/2\) 且 \(v>0\)，选 \(d<B_1<2d\) 使 \(2\pi v<\pi/B_1^2\)。置
\[
           \gamma_*=\frac{\pi d}{2\log H}.
\]
存在常数 \(c,\beta>0\)，使以下两项至少一项成立，常数可依赖 \(v,\alpha,\eta,m\)。

1. 同一实际带内有
\[
    p_x\{\mu\in I(z,H),\,l=0,\,|k|\ge vT^2\}
                 \ge c m_z e^{-\lambda H}.                       \tag{V34}
\]
   其中 \(\lambda>0\) 可预先任取足够小的固定值。按 V17 的撤权给 \(p_1\ge e^{-C_m T}\) 和 \(\#\ge X^{1+B_n} e^{c_mT}\)，同一事件两者兼得。
2. 在**同一倾斜律的实际带**上有
\[
  \boxed{\quad
    \log E_{p_x}[\cosh(\gamma_*P_H)\mid\mu\in I(z,H),\ l=0]
                         \ge c H^\beta/\log H .
       \quad}                                                    \tag{V35}
\]
   若 \(v<A^2/9\)，这一项可同时给全部 \(Q\le T/H\) 和每个余类的条件律。

确实若 V28 的尾上端失败，因 \(\lambda\) 先取小于 V26 泄漏指数，按 V26 得 V34。否则 V30 或 V29 给一只固定实段 \([d-\Delta,d]\) 的一致指数上端，其中 \(0<\Delta<d/2\) 可缩小。第二种门槛下用全部 \(j/Q\) 同时反演，因 \(Q\le1/\alpha\) 固定有界，除以余类质量后仍有 \(e^{-cH}\) 上端。对所用条件律按 [V4](Strip.md) 截去 \(|P|\ge H\)。若其偏置对数至少 \(\gamma_*H/4\) 已足够，否则截尾费用至多 \(2e^{-3\gamma_*H/4}\)。在 \([d-\Delta,d-\Delta+\gamma_*/4]\) 等距取 \(N=\lfloor c_0\gamma_* H\rfloor\) 个实节点，复盘插值及原点评估给
\[
        \log M\ge c\gamma_* H e^{-\pi(d-\Delta)/(2\gamma_*)}
                          = c' H^{\Delta/d}/\log H .
\]
再用 V26，带外费用按 \(\exp(\gamma_*H-\kappa' H/16)\) 支付。这样得到 V35。该分岔把 \(A^2/2\) 的速度常数与原 \(d\) 下的临界偏置联系起来。

**使用限制。** 若同史实际带内有 \(E\ge |P|\)，且
\[
          \frac{A_n(T)-z+H}{T}<2\pi v<\pi A^2
\]
留固定余量，则 V34 不能成立，强制 V35。左侧可用 \(q_0+(a_n-q_0)/T^2-z/T+H/T\) 上控，依 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md)。没有证明该速度界或数值余量。即使两项成立，V35 的右端仍为 \(o(T)\)，与固定正斜率的二次小偏置压强相容。V20 在此要付 \(2(1-x)H\) 的对数损失，故 V35 不能直接改称原 \(p_1\) 的同一下端。

## 7　原峰本身的固定负带

原峰另有一个**未条件化**的版本。用 [S6](../physical-axialband307/Project.md)、S8 的固定筛选
\[
  \mathcal B_0=\{-2D_0 T\le\mu\le-d_0 T/2,\ l=0\},\qquad
  d\nu=\frac{{\bf1}_{l=0}F_T(\mu/T)\,dp_1}
                   {E_{p_1}[{\bf1}_{l=0}F_T(\mu/T)]}.
\]
分母至少 \(c_m/T\)。取 \(H=T,\ \gamma_*=\pi/(2A\log T)\)，仍固定任意 \(0<v<A^2/2\)。预先给任意 \(0<\lambda<d_0/4\)。下列两项至少一项成立，\(c,\beta>0\) 可依赖 \(m,v,\lambda\)。
\[
 \begin{split}
   &p_1(\mathcal B_0,\ |k|\ge vT^2)\ge cT^{-1}e^{-\lambda T},
         \qquad \#\{\mathcal B_0,\ |k|\ge vT^2\}\ge X e^{cT},
       \quad\text{或}\\
   &\log E_{p_1}[{\bf1}_{\mathcal B_0}
           \cosh(\gamma_* \min(|P|,T))]\ge cT^\beta/\log T.       \tag{V36}
 \end{split}
\]
在第一项直接乘回分母，每根热权至多 \(e^{-d_0T/2}/Z(T,1)\)。第二项复用 §6 的 V30 与插值，不再需要 V26，乘回分母只损 \(O(\log T)\) 的对数。这里带的位置只用 S6，不能在第一项把计重改为深负带的 \(X^{1+B_n} e^{cT}\)。若有独立的物理速度界并满足 §6 的能量余量，可把固定筛选缩在满足余量的核心内，但须在这只新核心重证不小于 \(T^{-O(1)}\) 的双横零质量。
