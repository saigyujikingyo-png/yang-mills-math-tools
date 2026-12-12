# 中轴的对数与共同起读的最优形状阶

空间周期按 \(L\ge M\ge l\ge4\) 排列，本页 \(M\) 仅指中边。写 \(V=LMl\)，
\[
        X=L/M,\qquad \mathcal T=\sqrt{Ml(1+\log X)}.
\]
保持 \(h=\beta^{-1/2}\)、固定紧连通非阿贝尔简单型群及固定忠实表示。几何估计不需要限制长宽比。取非平凡实际中心，实际中心平凡时无本页的必要例。

**共同时间。** 存在只依群与度量的 \(0<c<C<\infty\)，在 \(L=h^{-o(1)}\) 上，对所有整数 \(nh\ge C\mathcal T\) 及全部中心表，
\[
       p_n(\eta)=\nu(n,\eta)(1+O(h^\infty)).                         \tag{R13}
\]
同一结论在 \(n\) 至多为任意固定 \(h^{-1}\) 幂时给非单位标号的 \(n r_\eta\)。但在中轴取非平凡中心特征，另外两轴取平凡特征，则在全部 \(2\le n\le c\mathcal T/h\) 上其正加权读数与 \(n\delta_\chi\) 的比趋于无穷。故此处共同时间阶无法缩小。中轴零能行程的时长 \(T_{*,M}\) 还有更精确的形状系数
\[
           T_{*,M}=
           \sqrt{\frac{Ml}{C_{\rm ad}}}
                \left(4\sqrt{\pi\log X}+O(1)\right)
                    \qquad(X\to\infty).                             \tag{R14}
\]
\(C_{\rm ad}\) 取 [PULSES (A10)](../spatial-action81/PULSES.md) 的度量。此系数属于中轴的行程，并未宣称就是所有标号充分门槛的前导系数。

## 1　原格单角势

取一个长度 \(m\in[4,L]\) 的轴，横向周期为 \(L,b\)。先仅保留 \(b\) 方向的零频，把这份非负和记为 \(\Phi_m^0\)。若 \(b\le m\) 则以下估计亦适用于全 \(\Phi_m\)。设 \(x=L/m\)。对 \(0<\theta\le1\) 有绝对常数，统一地
\[
 \begin{split}
 \frac{m^2}L \Phi_m^0(\theta)
        &=\frac{\theta^2}{2\pi}\log\min(x,1/\theta)
                                 +O(\theta^2+\theta/x),\\
 \frac{m^2}L \Phi_m^0(\theta)
        &\asymp \theta^2[1+\log\min(x,1/\theta)]+\theta/x .
 \end{split}                                                        \tag{R15}
\]
在 \(1\le\theta\le\pi\) 缩放后上下均为常数阶。

用 [SHAPE (1224)](../small-shape76/SHAPE.md)。令 \(\ell(p)=4\sin^2(p/2)\)，
\(f_\theta(v)=\log(1+\sin^2(\theta/2)/\sinh^2(v/2))\)。则
\[
 \Phi_m^0(\theta)=
    \sum_{p\in(2\pi/L)\mathbb Z\,\bmod 2\pi}
       \int_{-\pi}^{\pi} f_\theta(m\omega(\ell(p)+\ell(t)))\frac{dt}{2\pi}.
\]
在 \((u,v)=(mp,mt)\) 中，\(|u|,|v|\le\pi m\)。被积函数关于 \(|u|\) 单调不增。把网距 \(2\pi/x\) 的求和换成积分，缩放 \(m^2/L\) 后误差不超过常数乘
\[
       \frac1x\int_{-\pi m}^{\pi m}
              f_\theta(m\omega(\ell(v/m)))\,dv\le C\theta/x.
\]
用 \(m\omega\ge c|v|\) 后在零点积分 \(\log(1+C\theta^2/v^2)\) 即可。该零频本身给下端 \(c\theta/x\)，只积分 \(0< v<\theta\)。若 \(b\le m\)，非零 \(b\) 动量第 \(j\) 项有 \(m\omega\ge c(|u|+|v|+|j|)\)，故全部此类项按同一缩放至多 \(C\theta^2\)。

双实积分带系数 \((2\pi)^{-2}\)。单位圆外的费用为 \(O(\theta^2)\)。写 \(r^2=u^2+v^2\)，单位圆内用
\[
       m\omega(\ell(u/m)+\ell(v/m))=r(1+O(r^2/m^2)).
\]
将对数换成 \(\log(1+\theta^2/r^2)\) 的误差逐点至多 \(C\theta^2\)，因为相对误差 \(O(\theta^2+r^2)\) 乘 \(\theta^2/(\theta^2+r^2)\)。在 \(r<\theta\) 积分为 \(O(\theta^2)\)，在 \(\theta<r<1\) 取线性主项，余项积分仍为 \(O(\theta^2)\)。故得 \(\theta^2\log(1/\theta)/(2\pi)\)。当 \(\theta<1/x\) 时
\(\theta^2\log(1/(x\theta))=O(\theta/x)\)。此外直接取 \(|u|\le1,\ 1\le v\le2\) 得下端 \(c\theta^2\)，网点个数至少 \(c x\)。先用这两个粗下端吸收第一式误差，再取对数主项，证明 (R15)。大角由单调性及同一积分上端得到。

把 \(m=M,b=l\) 代回。按 (A10)
\[
   T_{*,M}
   =\sqrt{Ml/C_{\rm ad}}\int_0^{2\pi}
                    \frac{d\theta}{\sqrt{2(M^2/L)\Phi_M(\theta)}} .
\]
小于 \(1/X\) 的区间积分是 \(O(1)\)，由线性下端可知。在 \([1/X,1]\) 换 \(s=\log(1/\theta)\)，被积密度为
\(\sqrt{\pi/(1+s)}+O((1+s)^{-3/2})\)，误差可积。合计两端即得 (R14)，而对全部长宽比 \(T_{*,M}\asymp\mathcal T\)。在该轴上固定任一非平凡中心特征，按 (A11) 即有 (R13) 后所述反向例。

## 2　所有方向在中档壳上的时间

环面坐标记为 \(x_i\)。令 \(W=D\) 在环面上按根展开，
\(\rho=\max_i\operatorname{dist}(x_i,Z(G))/L_i\)。
由 [GEODESIC (K4)–(K5)](../small-bridge80/GEODESIC.md)，
\[
 W\ge c\rho\prod_i\max(1,L_i\rho).
\]
到最近中心的直线长至多 \(\sqrt{3V}\rho\)，沿线势至多 \(C W\)。
还可在中档增加一个因子。对固定足够大 \(C_0\)、足够小 \(c_0>0\)，有
\[
      C_0/L\le \rho\le c_0/M
       \quad\Longrightarrow\quad
   W\ge c L\rho^2(1+\log(1/(M\rho))).                               \tag{R16}
\]
事实上长轴已不能实现最大值。取达到最大值的轴 \(m=M\) 或 \(l\)，因轴角与中心距离很小，至少一根的绝对角 \(\theta\) 满足 \(c m\rho\le\theta\le C m\rho\le1\)。保留该轴投影的单根贡献，\(W\ge\Phi_m^0(\theta)\)，由逐轴最大值比较或 (K2) 即知。取 \(C_0\) 使 \(\theta\ge m/L\) 后，由 (R15) 得 (R16)。特别 \(m=l\) 时只需保留 \(M\) 轴零频。

设一条共环面扭转路有 \(\mathcal A\le S+\epsilon\)，\(\epsilon\ge0\)。令 \(a(v)\) 为 \(W\le v\) 时 \(\rho\) 的最大值。对任意 \(v>0\)，将 \(v/2<W\le v\) 依最近中心分组，以 [THRESHOLD §1](THRESHOLD.md) 的方法从首到末换段。即使分组不闭也可取极限。在两段各用 \(\sqrt V a(v)/\sqrt v\) 的时间时，新段作用至多 \(C\sqrt{Vv}a(v)\)，故
\[
  |\{v/2<W\le v\}|
          \le C\sqrt V\,a(v)/\sqrt v+C\epsilon/v .
\]
任意二进 \(v\) 的第一项之和至多 \(C\mathcal T\)，证明分三种 \(a(v)\)。

* 若 \(a(v)\le C_0/L\)，用 \(a(v)\le C\min(v,1/L)\)，和至多 \(C\sqrt{Ml}\)。
* 若 \(a(v)\ge c_0/M\)，用 \(v\ge c LM a(v)^3\)，\(v\ge c L/M^2\)，和至多 \(C\sqrt{Ml}\)。
* 在其余档，令 \(G(r)=Lr^2(1+\log(1/(Mr)))\)，\(0<r\le1/M\)。令 \(r_v\) 是 \(G\) 在此域的反函数于 \(C v\) 的值，超出上限就取 \(1/M\)。由 (R16)，\(a(v)\le r_v\)，且 \(r_v\ge C_0/L\)。在已截上限的一端，和至多 \(C\sqrt{Ml}\)。余下 \(1\le d\log G/d\log r\le2\)，故每个二进 \(r_v\) 档至多三个 \(v\)，按 \(j=\lfloor\log_2(1/(Mr_v))\rfloor\) 对应的时间至多 \(C\sqrt{Ml/(1+j)}\)，求和至 \(O(1+\log X)\) 档给 \(C\mathcal T\)。

因此对任何 \(b>0\)
\[
           |\{W>b\}|\le C\mathcal T+C\epsilon/b .                    \tag{R17}
\]
令 \(\epsilon=0\)，\(b\downarrow0\)，得共环面不触井路的时长上端 \(C\mathcal T\)。长度极小的触井路也仅在非零势上花这些时间。由 [全标号分支比较 (1614)](../small-shape82/THEOREM.md)，其余分支的作用在共环面最小作用外至少另付 \(nh/P_L\)。这就给出 \(T_+\le C\mathcal T\)，因为大于该时长时共环面最小作用恰为 \(S\)。

## 3　真实路径与长度不等的盒子

由 (R7)，只需证明
\(C_1\mathcal T\le nh\le P_L\) 的部分。要在 \(L=h^{-o(1)}\) 量词下使用 (R17)，不能直接用固定维数的路径紧性。

在给定标号的路径上，除 \(O(h^\infty)\) 的例外，有一条同端点条件的共环面商路 \(\gamma\)，满足
\[
   \mathcal A(\gamma)\le S+ h^{1/10},\qquad
       \max_j \operatorname{dist}_{E/G^V}(X_j,\gamma(jh))
                   \le P_* h^{1/16}.                               \tag{R18}
\]
这是 [ACTION (A4)–(A9)](../spatial-action81/ACTION.md) 的带约束版本。保留其每一份时间网和小格表，用 (A9) **在求和前**去掉网点插值作用大于 \(S+h^{1/10}\) 的表，因真分母由 (U17) 给出，\(O_*(h^{1/8})=o(h^{1/10})\)。非共环面按 (1614) 也排除。由 (A5)，每段时长 \(O_*(h^{1/8})\) 内全表振幅至多 \(P_* h^{1/16}\)。插值自身也有此界，因为总动能有多项式上端。网点允许的误差及真平坦近似误差更小。这证明 (R18)。此处只需外在规商距离，\(d_z\) 的变动至多 \(L\) 乘该距离。

取 \(b=h^{1/40}\)。由 (R17)，\(W>b\) 的时间至多 \(C\mathcal T+o(1)\)。若 \(\gamma\) 在某时刻有 \(W\le b\)，则由 (K4) 和最近中心构造，该点在 \(d_z\le P_L b\)。取包含该时刻的格步，由 (R18) 和动能界，步首原片有 \(d_z\le\delta=h^{1/50}\)。低势时刻可能集中在许多不连通的小段内，所以下面直接估其总时长。


对任一无访问的真子窗，给每个 \(z\) 取 \(d_z\le\delta\) 在该窗内的首末两次读数。若距离少于 (R5) 的最短时长，相关格步乘 \(h\) 总共至多 \(P_L\sqrt\delta+h\)。否则在两端间的 \(R>\delta\) 次数用 (R5) 收费。取 (R6) 证明第二条时的同一上端，该证明只用两个端点在管内，允许段内离管。对 \(R\le\delta\) 的次数全窗用 (R6)，因无访问、\(m\le m_*\) 而 \(R>r_0\)。两项相加再乘 \(h\)，此窗 \(d_z\le\delta\) 的总格时至多
\[
       P_L(\sqrt\delta+h^{1/20} nh+h^{3/5}nh/\delta)
                      +P_*(h^{3/20}+\sqrt h/\delta)=o(1).
\]
对各井求和，得到任一无访问窗的总时长至多 \(C\mathcal T+o(1)\)，且例外在每个标号下均为 \(O(h^\infty)\)。

取 \(b_0=\lceil C'\mathcal T/h\rceil\)，其中 \(C'>C+1\)。在 \(2b_0\le n\le P_L/h\) 对所有这些 \(n\) 用 (R8)，在上端取 (R7) 已成立的一个足够大时间定标。其余时长用 (R7)，即得 (R13)。这里没有对不等长边的无穷族使用依赖固定盒的开集余量。

由 (R11) 及在 \(\eta\) 权外的真中心迹之和，亦可同时读任意非负标记，特别是各中心特征的 \(\delta_\chi\)。这是有限空间弱裸耦合起读的问题。若 \(G\) 的中心平凡，不能由该判据推出局域谱下端。即使有非平凡中心，这些窄盒的 \(aL\) 也不保持物理长度。

