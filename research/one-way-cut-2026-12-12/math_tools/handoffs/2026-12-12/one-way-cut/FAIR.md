# 公平先验的锐线与小亲和度

先核对主控 [SINGLE (34)–(41)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12/math_tools/handoffs/2026-12-12/conditional-layer63/SINGLE.md) 的两种单向实验。本页和 [PAIRS](PAIRS.md) 的取样成本分开。P,Q 是两种原端片密度，\(u=\int\sqrt{PQ}>0,\ S=\sqrt{PQ}/u\)。在两短圆交换中，S 是长圆四等分点。在异长对径片比较中，S 是中圆带不等长两臂的两张片。报告后的 S 由该真实布局产生。

## 一　只用公平二次损失

对于比较 P,S 与 Q,S，分别令
\[
 h_P(t)=\int\frac{PS}{P+tS},\qquad
 d_P=\frac12\int\frac{(P-S)^2}{P+S}=1-2h_P(1).
\]
记报告的两个 d 均值为 \(\bar D\)，原 d 均值为 \(d_0\)。在原短圆交换里，两条初始曲线按交换端片 2 与 4 完全相同，直接取第一条报告的单个 D 即可。设公平后验比较给
\[
 d_0\le d=\zeta+(1-\zeta)\bar D .
\]
上游 (23) 只需公平号上的 (21)，取 \(\zeta=q^n\)。采用本侧有限重生 (7) 时可换为 \(\zeta=\tanh^2(\epsilon/2)\)，两实验统一用较大的尾。

在 S 下令 \(X=\tfrac12\log(P/Q)\)，则 \(P/S=u e^X,\ Q/S=u e^{-X}\)，\(E_S\cosh X=1/u\)。于是
\[
 \frac{h_P(1)+h_Q(1)}2=
 E_S\frac{u^2+u\cosh X}{u^2+2u\cosh X+1}
 \le\frac{u^2+1}{u^2+3}.
\]
对 \(\cosh X\) 为递增凹函数。故
\[
 \boxed{\qquad
      u\ge \sqrt{\frac{(1-3d)_+}{1+d}},\qquad
      \bar D<\frac{(1-p_*^2)/(3+p_*^2)-\zeta}{1-\zeta}
          \ \Longrightarrow\ u>p_* .\qquad}                        \tag{15}
\]
原 P,Q 为交换概率的二点分布时 \(|X|\) 恒定，精确无损报告取等。这说明对一般两律仅由公平数能保证的下界已锐，不表示任何给定的 Wilson 四端布局都取等。若 \(p_*=0.94636\)，零尾阈值为 \(65251719/2434748281\)，约 \(0.0268001910\)。

原 (36) 令 \(\theta=(P-S)/(P+S)\)，在 \((P+S)/2\) 下有 \(E\theta=0,\ E\theta^2=D\)。展开 \(E[(1+\theta)(\theta-D)^2]\ge0\) 得 \(E\theta^3\ge-D(1-D)\)。按 \(1-\theta^2\) 加权，\(E_w\theta\le D\)，故 \(0<t\le1\) 时
\(h(t)\ge1/[t+(1+D)/(1-D)]\)。再按 D 的凸性取平均，取 \(t=u\) 得原 (37)。它用到非公平先验的比较。零尾时 (15) 至少同样强。有限尾时两式可取大。

## 二　固定尾上端的最优插值

若同一报告在所有先验上适用，写
\[
 a=(1+\bar D)/(1-\bar D),\ K=1-\zeta,\ B=a-K,\ L=2K-a .
\]
若 \(L>0\)，任取 \(L\le t\le1\)，有
\[
                  u^2\ge f(t)=\frac{t(L-\zeta t)}{B+t}.            \tag{16}
\]
当 \(t\ge u\)，将上节的有理函数换成
\((u^2+ut\cosh X)/(u^2+2ut\cosh X+t^2)\)，它仍为凹函数，故 \(K/(a+t)\le(u^2+t)/(u^2+2t+t^2)\)。解出 (16)。当 \(t<u\)，利用 \(f(t)\le t^2\)，该式等价于 \(L\le t(a-1+t+2\zeta)\)，在 \(t=L\) 取等。若 \(\zeta>0\)，最优 t 为
\(\sqrt{B^2+BL/\zeta}-B\) 截到 \([L,1]\)，因为导数符号为 \(BL-\zeta(2Bt+t^2)\)。零尾取 \(t=1\)。两端 \(t=L,1\) 分别恢复 (37) 与 (15) 的非平凡部分。

如果可直接读两条报告曲线，上游 (35) 给共同根检验
\[
            K[h_{P,Y}(r)+h_{Q,Y}(r)]=1 .
\]
根 r 是 u 的下界。当 \(\zeta<1/2\) 且每对报告互相绝对连续，左侧在 \((0,\infty)\) 由 \(2K\) 严格下降到零，故小亲和度仍有正下端。原曲线满足 \(h_P(t)+h_Q(u^2/t)=1\)。已知两条不同的报告曲线时，还可优化 t 再反解第二条。不同 t 的报告核不能暗换。

## 三　不含裸体积的对数预算

设 \(y=-\log u,\ z=\operatorname{arcosh} e^y\)，d 在本节另指报告后两项 \(D_{\rm KL}(S_i\Vert P_i)\) 的均值。设同一报告给全先验风险比较，公共系数为 \(K>1/2\)。对任意 \(0<p<1\)，上游 (24) 及 Jensen 给
\[
        p(y-d)\le -\log K+\log\cosh(pz).
\]
确实，两份报告的 \(\int S_i^{1-p}P_i^p\) 均值至少为 \(e^{-pd}\)。两项原量的均值等于 \(u^p E_S\cosh(pX)\le u^p\cosh(pz)\)，最后一步因 \(\cosh(p\operatorname{arcosh} x)\) 在 \(x\ge1\) 凹。令 \(\gamma\in[0,1)\) 满足
\[
 [(1+\gamma)\log(1+\gamma)+(1-\gamma)\log(1-\gamma)]/2=-\log K .
\]
若 \(y>d\)，取 \(p=\operatorname{atanh}((y-d)/z)/z\)。因 \(\log\cosh z<z\tanh z\) 对正 z 成立，该 p 小于一，取共轭得 \(y\le d+\gamma z\)。又 \(z^2\le y^2+2y\)，可对 \(y=\log\cosh z\) 求导，用 \(z\le\sinh z\) 得到。解二次式给
\[
       \boxed{\quad y\le
       \frac{d+\gamma^2+\gamma\sqrt{d^2+2d+\gamma^2}}
            {1-\gamma^2}.\quad}                                    \tag{17}
\]
\(y\le d\) 时直接成立。交换圆可只用一条报告的 KL，因为两条原量相同。这里无 \(\beta V\) 的绝对余项。若用上游 (38) 的末层控制，则两短圆对一长圆只动两条末步，半磁权相消，付 \(4\beta M\zeta/(1-\zeta)\)。异长两臂应按同一末层合并，两个 KL 之和只多 \(8\beta M\zeta/(1-\zeta)\)，其中 M 是单片空间边数。有限重生还可直接用 (7)，不需做先验积分。

这些上端只化简了检验。报告互信息或 KL 若随裸格加密而增长，不能直接送入物理低温条件。
