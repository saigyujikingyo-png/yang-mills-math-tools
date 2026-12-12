# 一批长路径的联合条件律和低能方向

本节独立于导数上端。把[第 49 轮的 \(SU(2)\) 直绕线](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/946190d622748abfec4055559618339f0e83fca9/research/winding-channel-2026-12-04/math_tools/handoffs/2026-12-04/winding-channel/WILSON.md)推广到紧连通矩阵群及一般路径。相邻路径可以共面，也可有公共段。代价按各路径独占的活动边计。只研究裸链接的有序乘积。经粗化后重新构造的环须另行分析。

## 1. 一根边的全部表示

在 \(\dim G=n\) 的紧连通 Lie 群上固定双不变度量，设 \(\Delta_G\) 为非正 Laplace 算子。原作用用幺正表示 \(\rho\) 的实归一化迹。用归一 Hilbert–Schmidt 范数记
\[
 J=\sup_{g\in G}\|\Delta_G\rho(g)\|,\qquad B=6J .
\]
表示非平凡，\(B>0\)。真实四维普通 Wilson 各周期至少四，\(\beta>0\)。给定其他全部链接，一根边的密度正比于 \(e^{\ell(g)}\)，\(\ell\) 是六个钉的实迹和乘 \(\beta\)。由左、右乘和求逆保度量，
\[
 E_\ell|\nabla\ell|^2= -E_\ell\Delta_G\ell\le B\beta .
\]
取非平凡不可约幺正表示 \(\pi\) 的 Casimir 值 \(\lambda>0\)。对任意单位向量 \(v\)，\(f(g)=\pi(g)v\) 或 \(\pi(g^{-1})v\)。有 \(\Delta_G f=-\lambda f\) 和 \(\sum_a\|\partial_a f\|^2=\lambda\)，后者由常模长的 Laplace 公式得到。令 \(\mathcal L=\Delta_G+\nabla\ell\cdot\nabla\)，用实内积有
\[
 \lambda=\mathrm{Re}\ E_\ell\langle f-E_\ell f,-\mathcal L f\rangle,\qquad
 E_\ell\|\mathcal L f\|^2
    =\lambda^2+E_\ell\|\nabla\ell\cdot\nabla f\|^2
    \le\lambda^2+\lambda B\beta .
\]
等号中的交叉为零，因为每个导数都与 \(f\) 实正交。由 Cauchy，
\[
 \boxed{\quad
       \|E_\ell \pi(g^{\pm1})\|_{\rm op}
                  \le (1+\lambda/(B\beta))^{-1/2}.\quad}         \tag{17}
\]
常数对外场完全一致，无需选取小钉或平坦背景。若原表示不可约且用其诱导的群度量，则 \(J=n\)。在 \(SU(2)\) 的单位四元数度量下 \(J=3\)，(17) 通常弱于原 Bessel 直接估计，但能同时对所有连通群求和。非连通群的零 Casimir 角色不在此证明内。

## 2. 路径之间的共面按颜色收费

有 \(m\) 条固定原格路径，原链接有序乘积为 \(Y_i\)。路径 \(i\) 选择 \(s_i\) 条不同的无向边，各只在本路径出现一次，且不在其余任何路径中。允许其他边重复、相交和共享。令 \(\mathscr E\) 为全部未选链接。给选中的边染色，同色边两两不共任何作用面。可取色数 \(h=19\)，因为每条边的六张面各有另外三条边。全偶格可按方向及起点奇偶取 8 色，仅空间边取 6 色。用到的颜色必须和周期绕回相容。

给定各路径表示 \(\pi_i\) 及 \(\lambda_i\)（平凡表示取零），在每个被选的 \(i\) 边上记权 \(\log(1+\lambda_i/(B\beta))\)。取总权最大的一色，先额外条件于其他颜色。此时本色各边独立，每条路径的有序乘积是在固定的幺正矩阵间插入单边表示。即使路径共用其余固定段也成立。由 (17) 及范数凸性，去掉额外条件后
\[
 \left\|E[\otimes_i\pi_i(Y_i)\mid\mathscr E]\right\|_{\rm op}
        \le\prod_i (1+\lambda_i/(B\beta))^{-s_i/(2h)}.            \tag{18}
\]
这一步允许按 Fourier 指标选颜色，因为最后约束的是同一联合律的每个 Fourier 系数。绝不能把几个取到不同颜色的条件实验拼成独立乘积。

令
\[
  H_\beta(s)=\sum_{\pi\ne1}(\dim\pi)^2
                  (1+\lambda_\pi/(B\beta))^{-s/(2h)} .
\]
当各和有限时，由绝对收敛的 Peter–Weyl 反演，给定 \(\mathscr E\) 的联合密度相对于 \(m\) 份概率 Haar 满足
\[
    \left\|{d\mathcal L(Y\mid\mathscr E)\over dH^m}-1\right\|_\infty
             \le \varepsilon_*:=\prod_i(1+H_\beta(s_i))-1 .       \tag{19}
\]
每个指标的反演迹先付表示维数，再付迹的维数。这里参考 Haar 律保留整组标签，在其上可以任意非线性地读取。使用[紧 Lie 群上的 Laplace 计数](https://arxiv.org/abs/2210.00311)或[紧群迹类判据](https://arxiv.org/abs/1303.3914)，对 \(p>n/2\) 有 \(C_{p,G}=\sum_{\pi\ne1}(\dim\pi)^2(1+\lambda_\pi/B)^{-p}<\infty\)。记最小正 Casimir 值为 \(\lambda_*\)。对 \(\beta\ge1,\ s/(2h\beta)\ge p\)，Bernoulli 不等式给
\[
 H_\beta(s)\le C_{p,G}(1+\lambda_*/B)^{p-s/(2h\beta)} .            \tag{20}
\]
若 \(\log(1+m)=o(\min_i s_i/\beta)\)、\(\min_i s_i/\beta\to\infty\)，就有 \(\varepsilon_*\to0\)。例如 \(s_i\ge c/a\)、\(\beta=O(\log(1/a))\) 时，在任一固定物理盒上允许路径条数为格数的任意固定幂。若换 \(\beta<1\)，可把上端单调放宽至 \(\beta=1\)。

## 3. 真正扣旧后的非线性预测

取任何旧信息 \(\mathscr A\subset\mathscr E\)，\(P_\mathscr A\) 指其正交条件期望，设 \(P_+=P_{\mathscr A\vee\sigma(Y)}\)。对于 \(f\in L^2(\mathscr E)\) 及 \(\varepsilon_*<1\)，
\[
             \|(P_+-P_\mathscr A) f\|^2
           \le {\varepsilon_*^2\over 1-\varepsilon_*}
                         \|f-P_\mathscr A f\|^2 .                 \tag{21}
\]
确实，设 \(p_\omega(y)\) 为 (19) 的密度，\(p_\mathscr A(y)=E[p_\omega(y)\mid\mathscr A]\ge1-\varepsilon_*\)。令 \(f^\circ=f-P_\mathscr A f\)。给旧信息后，新增平方是
\(\int |E[f^\circ(p_\omega(y)-1)\mid\mathscr A]|^2/p_\mathscr A(y)\,dH^m(y)\) 的平均。用 (19) 和 Cauchy 即得。对任意 \(f\)，右方开根后还可加 \(\|f-P_\mathscr E f\|\)，将主项换成 \(P_\mathscr E f\) 的旧残差。旧信息不能偷读活动边。

若活动边只在第零片，\(f_0\) 是同盒时间真空中的单位波，令 \(f_1\) 为同一波在下一片的读取，\(P\) 为真空 Markov 转移。由 (21)，
\[
 \|(P_+-P_\mathscr A) f_0\|
           \le {\varepsilon_*\over\sqrt{1-\varepsilon_*}}
                  +\sqrt{2\langle f,(1-P)f\rangle}.              \tag{22}
\]
物理能量谱一致紧时，后一项趋零。若目标本身就是远处的源，且所有被选边都避开其读取域，(21) 可直接用。普通热圆可保留实际相邻时间差平方，不能换用未经匹配的真空谱。若在扣旧后改按残差自身归一，须另付该分母。所有这些上端都不限制改变活动支架、介入新粗场或让新词与旧信息共享必要边的方案。

另有一个不需联合反演的排除。任何正半弧内、离反射墙至少一格的简单空间长环，去掉原表示的平凡分量后，其与反射侧任一有界词的配对，绝对值至多为该词上确界乘
\((1+\lambda_*/(B\beta))^{-\ell/(2h)}\)，\(\ell\) 是环长。只在这一条环上用 (18) 即可。因此总绝对系数至多为 \(A_0\) 的此类裸环线性组合，最短环长 \(\ell_0\)，其反射平方至多
\[
           A_0^2(1+\lambda_*/(B\beta))^{-\ell_0/(2h)}.            \tag{23}
\]
可允许互相交叠且数目极大。这里每个环都须与它所配的反射词不共享活动边，同侧诸环无此要求。时差会自动消掉平凡表示。因而在固定物理体积先细化时，仅靠裸长环、总绝对系数有界，不能完成 [PREDICTION (15)](PREDICTION.md) 中对非零反射波的逼近。
