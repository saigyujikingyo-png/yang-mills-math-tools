# 固定层压强的指数极限与首簇抵消

2026-12-31。沿 [#329 Pressure](../physical-propagate329/Pressure.md)、[Mass](../physical-propagate329/Mass.md) 的同一张普通实表。应用于四维各向同性基本表示 \(SU(2)\) Wilson 时，保留普通 S1 全尾、原历史、完整 Gauss 迹、通量、指定支撑相、真实时间键及平移、整数重数、正核和实际四体积乘同一密度的减法。先固定每批有限几何、相容分母和步数，沿原提取加细扩盒得到实表，**固定该层后**才送长度到无穷。以下主证明只用实热迹。

## 1　结论

固定旁观边 \(1,1\)，\(b=P_{\rm unit}(\infty,\infty,1,1)>0\)。记
\[
 F(t,s)=e^{-bts}Z(t,s)=\sum_i e^{-t d_i(s)}=F(s,t),\qquad
 B(s)=-d_1(s),\qquad d_1(s)\le d_2(s)\le\cdots .
\]
这里使用未扣平台的全部热迹。取 Mass (34) 的首簇份数 \(J\)。若 \(B\) 有零点，沿用该页的精确支，长端 \(B=0\)。以下 \(B>0\)，取 (35) 的 \(M=\lim_{s\to\infty}d_{J+1}(s)>0\)。写
\[
 a_s=-\sum_{i\le J}d_i(s),\qquad v_s=\tfrac12\sum_{i\le J}d_i(s)^2,\qquad
 Q_t(s)=\sum_{i>J}e^{-s d_i(t)}.
\]
则有真极限
\[
 \boxed{\quad
 \mu=\lim_{s\to\infty}\frac{-\log B(s)}s
     =\lim_{s\to\infty}\frac{-\log v_s}{2s}\in[M/2,M].
 \quad}                                                          \tag{1}
\]
更细地有以下结论。

* 若 \(\mu<M\)，则 \(J\ge2\)，\(e^{2\mu s}v_s\) 有有限非负极限，故 \(B(s)\le C e^{-\mu s}\)。且
\[
 \frac{|a_s|}{B(s)}\le e^{-(M-\mu-o(1))s},\qquad
 \frac1{J-1}-o(1)\le\frac{d_J(s)}{B(s)}\le J-1+o(1).             \tag{2}
\]
  当 \(J=2\) 时 \(e^{\mu s} B(s)\to\sqrt{\lim e^{2\mu s}v_s}\)。允许此极限为零。
* 若 \(\mu>M/2\)，则充分大时 \(a_s>0\)，\(s^{-C}e^{-Ms}\le a_s\le C e^{-Ms}\)，且 \(e^{Ms}a_s\) 有有限非负极限。若 \(\mu=M\)，还有 \(B(s)\le C s^4 e^{-Ms}\)。
* 空间 \(t=e^{rs}\) 的余迹对任意固定 \(0<r<\mu\) 满足
\[
 \boxed{\quad \lim_{s\to\infty}-\frac1s\log Q_{e^{rs}}(s)
        =\min\{M-r,\ 2\mu-2r\}.\quad}                              \tag{3}
\]
  第 5 节由此在 \(\mu<M\) 时给出能量 \(2\mu\) 附近的平方级计数。在 \(\mu>M/2\) 时还给出 \(M\) 附近的一次幂计数。
* [固定平移](Shift.md) 进一步给出每个固定 \(H>0\) 上一致的 \(d_i(s+h)=e^{-\mu h}d_i(s)+o(B(s))\)（\(i\le J,\ |h|\le H\)），并给出
\[
         \frac{b-A'_\pm(s)}{B(s)}\longrightarrow\mu,\qquad
         \frac{s(b-A'_\pm(s))}{B(s)\log(1/B(s))}\longrightarrow1.
\]
  [同页 §3](Shift.md) 将 (2) 右端改进为 \(1+o(1)\)，并给出所有正偶数 \(k\) 的计数结论。包含 \(\mu=M\) 端点，每个 \(k\mu\) 的某个趋零邻域中都有 \(t^{k+o(1)}\) 份。特别地，以 \(N_t(E)=\#\{i>J:d_i(t)\le E\}\) 计，
\[
   2\mu=\inf\left\{E>0:\liminf_{t\to\infty}
              \frac{\log(1+N_t(E))}{\log t}\ge2\right\}.
\]

[四维热表](Model.md) 对每个 \(J\ge2\) 和每个 \(\mu\in[M/2,M]\) 给出严格例子，保留所有周期格的换基、整重数、平移正定性和 POWER 数值比较。因此仅凭这些热谱性质不能把 (1) 收紧到两端点。例子没有构造原 Wilson 史。

这里 \(J\) 是同一固定表上 \(s\to\infty\) 的份数。它与 [第 327 轮 Pressure](../physical-secondlog327/Pressure.md) 在不同层上取 \(s=1/\delta\) 所得的 \(J,J_0\) 分开。本页的起效长度及常数允许依赖表，未把 (1) 或 (3) 用于逐层移动的原峰，未排除全零堆积或证明四维指定相正隙。

## 2　两向余迹和有号首簇

由 [Pressure (4)](../physical-propagate329/Pressure.md)（同层平台固定）、Mass (34)–(35)，有 \(F(s,s)\le C\)、\(g(s)=d_{J+1}(s)\to M>0\)，且
\[
 s^{-C}e^{-Ms}\le B(s)\le s^C e^{-Ms/2},\qquad
 s^{-C}e^{-Ms}\le |a_s|+v_s\le s^C e^{-Ms}.                         \tag{4}
\]
记 \(D_s=\max_{i\le J}|d_i(s)|\)，\(A_s(t)=\sum_{i\le J}(e^{-t d_i(s)}-1)\)。当 \(t\ge2s\) 时
\[
 Q_t(s)=A_s(t)-A_t(s)+Q_s(t)=A_s(t)+O(e^{-c t}).
\]
这里 \(sD_t\le s\sqrt{2v_t}\)，且 \(Q_s(t)\le F(s,s)e^{-(t-s)g(s)}\)。若另有 \(t D_s\le1\)，则
\[
 Q_t(s)=t a_s+t^2 v_s+O(t^3 D_s v_s)+O(e^{-ct}).                   \tag{5}
\]
泰勒余项以三次绝对和 \(\le2D_s v_s\) 支付。

取固定足够大的 \(K\ge2\) 使 \(cK>M+1\)，令 \(t=Ks\)。因 \(Q_t(s)\ge e^{-s g(t)}\)，有 \(A_s(Ks)>0\)。这给
\[
 \sum_{i\le J}(1-e^{-Ks d_i(s)})_+\le J(e^{KsB(s)}-1),
 \qquad B(s)\le D_s\le C_J B(s),\qquad a_s\ge-C s v_s .           \tag{6}
\]
中式用 \(sD_s\to0\)，末式用 \(A_s(Ks)\) 的展开。于是 \(v_s\asymp B(s)^2\)，(1) 的两个比值相差 \(O(1/s)\)。即使 \(a_s\) 为负，(6) 仍成立。

## 3　移动热时和相邻区间的凸性

**实变量引理。** 设实函数 \(u(y)=O(y)\)，在每个充分大的整数 \(n\) 的 \([n-1,n+1]\) 上与某凸函数 \(f_n\) 一致相差 \(O(e^{-c n})\)。则存在有限 \(l\) 使
\[
 u(y)/y\to l,\qquad u(y)-ly\to L\in[-\infty,\infty).
                                                                    \tag{7}
\]
事实上 \(u(n+1)-2u(n)+u(n-1)\ge-Ce^{-cn}\)，故加 \(C'e^{-cn}\) 后为凸序列。因序列至多线性增长，其一阶差分递增至有限 \(l\)。扣 \(ln\) 后序列非增。这给整数点两结论。对 \(0\le h\le1\)，\(u(n+h)-u(n)\) 在 \(h[u(n)-u(n-1)]\) 与 \(h[u(n+1)-u(n)]\) 之间，允许两侧 \(O(e^{-cn})\) 误差，由 \(f_n\) 的割线即得。故 (7) 对实轴也成立。

**先判下极限。** 置 \(\rho=\liminf_{s\to\infty}(-\log v_s)/(2s)\)。由 (4)、(6)，\(M/2\le\rho\le M\)。若 \(\rho=M\)，相同两式已给 (1)。设 \(\rho<M\)。选
\[
           2\rho-M<r<\rho,\qquad 2\rho<L_0<M+r .
\]
对大整数 \(n\) 固定 **同一个** 空间 \(t=e^{rn}\)，让热时 \(y\in[n-1,n+1]\) 移动。由下极限的定义和 \(D_y\le\sqrt{2v_y}\) 得 \(tD_y\le e^{-\eta n}\)，而 \(|a_y|/t\le e^{-(L_0+\eta)n}\)，其中 \(\eta>0\) 可预先缩小。由 (5)，
\[
 t^{-2}Q_t(y)+e^{-L_0y}
     =(v_y+e^{-L_0 y})(1+O(e^{-\eta n})).                           \tag{8}
\]
加的实指数仅为控制误差，其率严格大于 \(2\rho\)。左边为正权实指数和，由 Hölder 不等式其对数凸。故 \(u(y)=\log(v_y+e^{-L_0 y})\) 满足 (7)。由下极限，\(\limsup u(y)/y=-2\rho\)，因此 \(l=-2\rho\)。这时 \(e^{-L_0 y}\) 比 \(e^{u(y)}\) 指数小，删去后仍有
\[
        \log v_y=-2\rho y+o(y),\qquad
        e^{2\rho y}v_y\to e^L\in[0,\infty).
\]
这证明 (1) 和平方和的断言，未假定一次项同号。\(\mu<M\) 时由 (4) 得 \(a_s=o(B(s))\) 及 (2) 第一式。其余 \(J-1\) 份之和为 \(B(s)-a_s\)，每份至少 \(-B(s)\)，故 (2) 成立。两份时 \(d_2=B-a_s\)，直接得所列极限。

**分离一次项。** 若 \(2\mu>M\)，则 (4)、(6) 强制 \(a_s\ge s^{-C'}e^{-Ms}>0\)。取 \(0<r<2\mu-M\)，仍令 \(t=e^{rn}\)，\(y\in[n-1,n+1]\)。由 (1)、(5)，
\[
             Q_t(y)/t=a_y(1+O(e^{-\eta n})).
\]
对 \(\log a_y\) 用 (7) 即得 \(e^{My}a_y\) 的有限非负极限。该步与 [#329 Real §3](../physical-propagate329/Real.md) 对端点归一量的单侧估计相容。这里也覆盖中间率。

## 4　当两个压强率相等时的多项式上端

现在 \(\mu=M\)，令 \(V(s)=e^{2Ms}v_s>0\)，已知 \(\log V(s)=o(s)\)，\(0<a_s\le C e^{-Ms}\)。固定充分大 \(s_0\)。对 \(0<\epsilon\le1\) 取
\[
     V(s)s^{-8}e^{-\epsilon s}\quad(s\ge s_0)
\]
的最大点 \(x\)。由 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 的有序根连续性和无穷端趋零，最大点存在。只须处理 \(x\ge s_0+1\) 和 \(H=V(x)\) 充分大的情况。对 \(j=0,\pm1\)，写
\[
       P_j=(1+j/x)^8 e^{\epsilon j},\qquad V(x+j)\le H P_j .
\]
\(P_j\) 上下均有正的固定界。取 \(t=e^{Mx}H^{-3/4}\)。因 \(\log H=o(x)\)，\(t\ge2(x+1)\)，且 \(tD_{x+j}\le C H^{-1/4}\)。在 (5) 中乘 \(e^{2M(x+j)}/t^2\)，一次项至多 \(CH^{3/4}\)，三次余项亦然。故
\[
       U_j=e^{2M(x+j)}Q_t(x+j)/t^2=V(x+j)+O(H^{3/4}).
\]
由对数凸性 \(U_0^2\le U_{-1}U_1\)，得
\[
 1-O(H^{-1/4})\le P_{-1}P_1+O(H^{-1/4})
                     =(1-x^{-2})^8+O(H^{-1/4}).
\]
故 \(H\le Cx^8\)。最大值有与 \(\epsilon\) 无关的上界，送 \(\epsilon\downarrow0\) 得 \(V(s)\le Cs^8\)，从而 \(B(s)\le Cs^4e^{-Ms}\)。幂次未作最优化。

## 5　从余迹读出第二个能量

令 \(t=e^{rs}\)，\(0<r<\mu\)。则 \(tD_s\to0\)，(5) 的两处误差合计为 \(o(t^2v_s)\)。若 \(2\mu=M\)，则 \(t|a_s|=o(t^2v_s)\)。若 \(2\mu>M\)，一次项最终为正且率已知。即得 (3)。换成 \(s=c\log t\)，对 \(c>1/\mu\) 有
\[
 \lim_{t\to\infty}\frac{\log Q_t(c\log t)}{\log t}
           =p(c)=\max\{1-cM,\ 2-2c\mu\}.                         \tag{9}
\]
这是在同一张表上沿两条不同长度的极限。

若直线 \(k-cE\) 在某个开段上等于 \(p(c)\)，取该段内 \(c-h,c,c+h\)，\(h>0\)。对任意固定 \(\delta>0\)，在 \(Q_t(c\log t)\) 中 \(d_i(t)\ge E+\delta\) 的贡献至多 \(t^{-h(E+\delta)}Q_t((c-h)\log t)\)。对 \(d_i(t)\le E-\delta\) 改用 \(t^{h(E-\delta)}Q_t((c+h)\log t)\)。两者均至多 \(t^{p(c)-h\delta+o(1)}\)。于是
\[
 t^{k-c\delta+o(1)}\le
  \#\{i>J: |d_i(t)-E|<\delta\}\le t^{k+c\delta+o(1)}.             \tag{10}
\]
也可依次取 \(\delta=1/n\)，待两侧误差足够小后再换下一项，得到某个 \(\delta(t)\downarrow0\) 使份数为 \(t^{k+o(1)}\)。

若 \(\mu<M\)，\((k,E)=(2,2\mu)\) 在 \(c>1/\mu\) 中有严格占优的开段，故 (10) 给出平方级计数。若 \(\mu>M/2\)，\((k,E)=(1,M)\) 也有严格占优的开段。特别地，若已知某 \(M<E_0\le2M\) 满足 \(\#\{i>J:d_i(t)\le E_0\}=O(t^{2-\eta})\)，\(\eta>0\)，则 \(\mu\ge E_0/2\)。反过来，\(M/2<\mu\le M\) 时对 \(M\le E_0<2\mu\)，用 (9) 在 \(c\downarrow1/(2\mu-M)\) 的上侧得
\[
 \limsup_{t\to\infty}\frac{\log(1+\#\{i>J:d_i(t)\le E_0\})}{\log t}
    \le 1+\frac{E_0-M}{2\mu-M}<2 .
\]
在 \(\mu=M\) 时 (9) 的开段只能读出一次幂。此时 \(2M\) 附近的平方级份数由 [Shift (26)–(28)](Shift.md) 补齐。

## 6　复算

从本目录运行 `python3 -IB finitecheck.py`。整数和有理数检验凸性、两个分段率、远点消项、Schur 补、Newton 系数、符号换基、偶数投影及倍乘单射。浮点部分对十六种符号分别比较联合空间时间缝的两套求和，再核对长轴主项和余迹展开。有限复算不能替代无穷积分、正半群构造、极限论证和原场输入。
